/** @file padic.c
 *
 *  This file contains the p-adic runtime integration.
 *  The implementation follows the same integration points as float.c:
 *  - a dedicated internal function `padic_` used for p-adic coefficients,
 *  - statement support (`ToPadic`) in compiler/executor,
 *  - normalization/sorting helper routines for coefficient arithmetic,
 *  - print support with `Format padicprint`.
 *
 *  The numerical backend is FLINT's padic module.
 */
/* #[ License : */
/*
 *   Copyright (C) 1984-2026 J.A.M. Vermaseren
 *   When using this file you are requested to refer to the publication
 *   J.A.M.Vermaseren "New features of FORM" math-ph/0010025
 *   This is considered a matter of courtesy as the development was paid
 *   for by FOM the Dutch physics granting agency and we would like to
 *   be able to track its scientific use to convince FOM of its value
 *   for the community.
 *
 *   This file is part of FORM.
 *
 *   FORM is free software: you can redistribute it and/or modify it under the
 *   terms of the GNU General Public License as published by the Free Software
 *   Foundation, either version 3 of the License, or (at your option) any later
 *   version.
 *
 *   FORM is distributed in the hope that it will be useful, but WITHOUT ANY
 *   WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 *   FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
 *   details.
 *
 *   You should have received a copy of the GNU General Public License along
 *   with FORM.  If not, see <http://www.gnu.org/licenses/>.
 */
/* #] License : */
/*
  	#[ Includes : padic.c
*/
#include "form3.h"
#include <stdio.h>
#include <string.h>

/*
 * gmp.h provides the mpn functions used by PadicMulReduced. FLINT declares
 * its own GMP-dependent functions only when gmp.h precedes its headers.
 */
#include <gmp.h>
#if defined(WINDOWS)
// flint.h defines WORD(xx), which conflicts with the one defined in form3.h.
// see also flintinterface.h
#undef WORD
#endif

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/mpn_extras.h>
#include <flint/ulong_extras.h>

#if defined(WINDOWS)
// Redefine WORD here to match form3.h.
#undef WORD
#define WORD FORM_WORD
#endif

/* Match the polynomial interface's layout. Reduced-state facts must not be
   transferred to a build with narrower FLINT exponents. */
STATIC_ASSERT(BITSINWORD == 32);
STATIC_ASSERT(sizeof(slong) == sizeof(int64_t));
STATIC_ASSERT(sizeof(ulong) == sizeof(uint64_t));
STATIC_ASSERT(FLINT_BITS == 64);

/*
	FORM keeps a single active p-adic context per run:
	- prime p
	- independently enabled absolute/relative caps and retain/discard mode
	The context is configured by #StartPadic / #EndPadic.

	The internal `padic_` function stores p explicitly.
	Its prime must match the active prime before the coefficient
	is used in p-adic arithmetic.
*/
#define PadicActive            AC.activePadic
#define PadicPrecision         AC.activePadicPrecision
#define ActivePadicContext     AC.activePadicContext
typedef struct PADIC_SETTINGS_ {
	fmpz_t prime;          /* The active prime */
	LONG absolute, relative;
	int has_absolute, has_relative, discard;
	WORD wordprime;        /* Prime if it fits a short argument, else 0 */
	WORD nprimewords;      /* Length of primewords */
	WORD *primewords;      /* Packed long prime (after this struct) or NULL */
} PADIC_SETTINGS;
#define PadicSettings ((PADIC_SETTINGS *)(ActivePadicContext))
#define PadicPrime (PadicSettings->prime)

/* Only the p-adic consumer interprets the first payload limb as control. */
#define PADICLIMBHEAD (LIMBHEAD+1)
#define PADIC_NEGATIVE 1
#define PADIC_UNKNOWN 0
#define PADIC_NORMALIZED 2
#define PADIC_REDUCED 4
#define PADIC_STATE_MASK (PADIC_NORMALIZED|PADIC_REDUCED)

/* The unit is an integer, signed only when the value is exact; a FORM
   rational enters arithmetic as an integer numerator and one division by its
   denominator (FORM rational extensions). Keeping the power of p separate
   avoids enormous powers for large valuations. */
typedef struct PADIC_VALUE_ {
	fmpz_t unit;
	slong v, N;
	int exact;
	int reduction; /* Facts about these fields, never about current result caps. */
} PADIC_VALUE;

/* Field access preserves lvalues and constness and evaluates x once. Writers
   maintain reduction facts explicitly; N remains unused for exact values. */
#define PadicUnit(x) ((x)->unit)
#define PadicVal(x)  ((x)->v)
#define PadicPrec(x) ((x)->N)
#define PadicExact(x) ((x)->exact)
#define PadicReduction(x) ((x)->reduction)

enum { PADIC_RANGE = -1, PADIC_SIZE = -2, PADIC_DIVZERO = -3,
	PADIC_UNCERTAIN = -4 };

/*
	Thread-local aux storage. The pointer is stored in AT.padic_aux_.
*/
typedef struct PADIC_AUX_ {
	/*
		All p-adic operations are done through this per-thread scratch space.
		This avoids repeated init/clear churn while sorting/normalizing and keeps
		GMP/FLINT temporaries thread-local.
	*/
	PADIC_VALUE p1, p2, p3;
	fmpz_t ratnum, ratden;  /* A FORM rational's numerator and denominator */
	fmpz_t prime, modulus;
	slong modulus_exponent;
	PADIC_VALUE *products; /* Normalize's running product per AT.NormDepth */
	LONG nproducts;        /* Number of allocated products */
	WORD sortposition[2];  /* Coefficient offsets in Compare1's two terms */
	mp_limb_t *mullimbs;   /* PadicMulReduced: modulus, inverse, operands, result */
	slong mulexponent;     /* Exponent of the modulus in mullimbs, or -1 */
	slong nmullimbs;       /* Limbs of that modulus */
	slong mulcapacity;     /* Allocated limbs in mullimbs */
	ulong mulnorm;         /* Left shift that normalizes the modulus */
	ulong mulinv;          /* Inverse of a one-limb modulus, else of its top limbs */
	slong scaleexponent;   /* Width of scaleinv, or -1 (PadicMulSmallRat, PadicDivWord) */
	ulong scaled, scaleinv; /* One-word divisor d and 1/(p^width mod d) mod d */
	slong divexponent;     /* PadicDivReduced: width of divinv, or -1 */
	fmpz_t divunit, divinv; /* |divisor unit| of several limbs, its inverse mod p^width */
} PADIC_AUX;

/*
	AT.padic_aux_ is allocated by StartPadicSystem() for all threads.
	When p-adics are not active this pointer is 0.
*/
#define PadicAux ((PADIC_AUX *)(AT.padic_aux_))
#define paux1 (&PadicAux->p1)
#define paux2 (&PadicAux->p2)
#define paux3 (&PadicAux->p3)
#define pauxprime (PadicAux->prime)
#define pauxnum (PadicAux->ratnum)
#define pauxden (PadicAux->ratden)

static WORD GetPadicInteger(fmpz_t in, WORD *out);
static void SetPadicInteger(fmpz_t out, UWORD *in, WORD count);
static int TestNativePadicShape(const WORD *fun);
static void PadicError(int error) NORETURN;
static inline void PadicReduce(PHEAD PADIC_VALUE *out, int caps);
static const fmpz *CachedPadicModulus(PHEAD slong exponent);
static void PadicAdd(PHEAD PADIC_VALUE *out, const PADIC_VALUE *in1, const PADIC_VALUE *in2);
static void PadicMulSi(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x, slong c);
static int AddPadic(PHEAD WORD *outfun, WORD *in1, WORD *in2);
static int AddRatToPadic(PHEAD WORD *outfun, WORD *infun, UWORD *formrat, WORD nrat);
static inline void PadicReduceGeneral(PHEAD PADIC_VALUE *out, int caps);
static int PadicResult(WORD *out, PADIC_VALUE *value);
static void UnpackCheckedPadic(PADIC_VALUE *out, WORD *fun);
static PADIC_VALUE *PadicProduct(PHEAD0);

/*
  	#] Includes :
  	#[ Value interface :
 		#[ PadicIsExact :

	Exact values have no finite precision bound; their N field is unused.
*/
static inline int PadicIsExact(const PADIC_VALUE *value)
{
	return(PadicExact(value));
}
/*
 		#] PadicIsExact :
 		#[ PadicIsReduced :

	Reads the stored reduction fact; does not prove it or apply current caps.
*/
static inline int PadicIsReduced(const PADIC_VALUE *value)
{
	return(PadicReduction(value) == PADIC_REDUCED);
}
/*
 		#] PadicIsReduced :
 		#[ PadicIsNormalized :

	Full reduction also establishes normalization.
*/
static inline int PadicIsNormalized(const PADIC_VALUE *value)
{
	return(PadicReduction(value) != PADIC_UNKNOWN);
}
/*
 		#] PadicIsNormalized :
 		#[ PadicUnitIsZero :

	Tests the unit only, covering both exact zero and finite zero balls.
*/
static inline int PadicUnitIsZero(const PADIC_VALUE *value)
{
	return(fmpz_is_zero(PadicUnit(value)));
}
/*
 		#] PadicUnitIsZero :
 		#[ PadicIsExactZero :

	Exact zero removes uncertainty, including in products with finite values.
*/
static inline int PadicIsExactZero(const PADIC_VALUE *value)
{
	return(PadicIsExact(value) && PadicUnitIsZero(value));
}
/*
 		#] PadicIsExactZero :
 		#[ PadicIsZeroBall :

	A finite zero unit denotes O(p^N), retaining its precision bound.
*/
static inline int PadicIsZeroBall(const PADIC_VALUE *value)
{
	return(!PadicIsExact(value) && PadicUnitIsZero(value));
}
/*
 		#] PadicIsZeroBall :
 		#[ PadicCopy :

	Copies the unit, valuation, finite bound and exactness flag from in to out.
	Both records must be initialized. The integer is copied into out's own
	FLINT storage; no mutable unit storage is shared between the records.
*/
static void PadicCopy(PADIC_VALUE *out, const PADIC_VALUE *in)
{
	fmpz_set(PadicUnit(out),PadicUnit(in));
	PadicVal(out) = PadicVal(in);
	PadicPrec(out) = PadicPrec(in);
	PadicExact(out) = PadicIsExact(in);
	PadicReduction(out) = PadicReduction(in);
}
/*
 		#] PadicCopy :
 		#[ PadicGetVal :

	Returns the valuation v of value; it cannot be assigned through this
	accessor. For a finite zero ball v equals N, for exact zero it is 0.
	Code outside the Value interface and Value arithmetic folds reads the
	fields of a PADIC_VALUE only through these accessors (FR-API-2).
*/
static inline slong PadicGetVal(const PADIC_VALUE *value)
{
	return(PadicVal(value));
}
/*
 		#] PadicGetVal :
 		#[ PadicGetPrec :

	Returns the absolute precision bound N of a finite value. The field is
	unused for an exact value; unpacking an exact value sets it to 0.
*/
static inline slong PadicGetPrec(const PADIC_VALUE *value)
{
	return(PadicPrec(value));
}
/*
 		#] PadicGetPrec :
 		#[ PadicGetUnit :

	Returns the integer unit of value as a borrowed, read-only FLINT integer.
	The pointer refers to value's own storage: it must not be kept across a
	call that writes value, and it must not be given to a function that
	writes its argument.
*/
static inline const fmpz *PadicGetUnit(const PADIC_VALUE *value)
{
	return(PadicUnit(value));
}
/*
 		#] PadicGetUnit :
 		#[ PadicInit :

	Initializes the FLINT storage of value and sets it to an exact zero
	whose reduction state is unknown, so a reused record never inherits
	knowledge. Every initialized value must be released with PadicClear.
	A record may be moved bytewise between initialization and clearing,
	because its FLINT integers move with their storage.
*/
static inline void PadicInit(PADIC_VALUE *value)
{
	fmpz_init(PadicUnit(value));
	PadicVal(value) = PadicPrec(value) = 0;
	PadicExact(value) = 1;
	PadicReduction(value) = PADIC_UNKNOWN;
}
/*
 		#] PadicInit :
 		#[ PadicClear :

	Releases the FLINT storage of a value initialized by PadicInit.
	The caller owns the record itself.
*/
static inline void PadicClear(PADIC_VALUE *value)
{
	fmpz_clear(PadicUnit(value));
}
/*
 		#] PadicClear :
 		#[ PadicZero :

	Sets out to the exact zero, which is fully reduced. The finite zero
	ball O(p^N) is a different value and is made only by reduction.
*/
static inline void PadicZero(PADIC_VALUE *out)
{
	fmpz_zero(PadicUnit(out));
	PadicExact(out) = 1;
	PadicVal(out) = PadicPrec(out) = 0;
	PadicReduction(out) = PADIC_REDUCED;
}
/*
 		#] PadicZero :
 		#[ PadicOne :

	Sets out to the exact one, which is fully reduced.
*/
static inline void PadicOne(PADIC_VALUE *out)
{
	fmpz_one(PadicUnit(out));
	PadicVal(out) = PadicPrec(out) = 0;
	PadicExact(out) = 1;
	PadicReduction(out) = PADIC_REDUCED;
}
/*
 		#] PadicOne :
 		#[ PadicSetStoredFields :

	Sets the valuation, precision bound and exactness that a padic_ function
	stores. N is unused for an exact value; callers pass 0. The reduction
	state becomes unknown, because ordinary numbers and text assert no facts;
	PadicStateFromControl imports the facts of a packed unit afterwards.
	The unit is set separately (PadicSetUnitSi, PadicSetUnitWords).
*/
static inline void PadicSetStoredFields(PADIC_VALUE *out, slong v, slong N, int exact)
{
	PadicExact(out) = exact;
	PadicReduction(out) = PADIC_UNKNOWN;
	PadicVal(out) = v;
	PadicPrec(out) = N;
}
/*
 		#] PadicSetStoredFields :
 		#[ PadicSetReducedUnit :

	Makes out the finite value unit*p^v + O(p^N) and marks it fully reduced.
	The caller has proven the reduction: 0 < unit < p^(N-v) and p does not
	divide unit. The integer is taken by swapping, without copying its digits:
	afterwards unit holds out's previous integer, which the caller treats as
	scratch. unit must not be storage of out.
*/
static inline void PadicSetReducedUnit(PADIC_VALUE *out, fmpz_t unit, slong v, slong N)
{
	fmpz_swap(PadicUnit(out),unit);
	PadicVal(out) = v;
	PadicPrec(out) = N;
	PadicExact(out) = 0;
	PadicReduction(out) = PADIC_REDUCED;
}
/*
 		#] PadicSetReducedUnit :
 		#[ PadicSetExactUnit :

	Makes out the exact value unit*p^v and marks it fully reduced, as
	PadicReduceGeneral marks an exact integer unit. The caller has removed
	every factor p from a nonzero unit, which may be negative; a zero unit
	needs v = 0 (the exact zero). N is unused and set to 0. As in
	PadicSetReducedUnit the integer is taken by swapping: afterwards unit
	holds out's previous integer, which the caller treats as scratch. unit
	must not be storage of out.
*/
static inline void PadicSetExactUnit(PADIC_VALUE *out, fmpz_t unit, slong v)
{
	fmpz_swap(PadicUnit(out),unit);
	PadicVal(out) = v;
	PadicPrec(out) = 0;
	PadicExact(out) = 1;
	PadicReduction(out) = PADIC_REDUCED;
}
/*
 		#] PadicSetExactUnit :
 		#[ PadicSetUnitSi :

	Sets the unit of out to the signed integer u. The other fields and the
	reduction state are left to the caller.
*/
static inline void PadicSetUnitSi(PADIC_VALUE *out, slong u)
{
	fmpz_set_si(PadicUnit(out),u);
}
/*
 		#] PadicSetUnitSi :
 		#[ PadicSetUnitWords :

	Sets the unit of out to the FORM integer of |count| words at in, whose
	sign is that of count (SetPadicInteger). The other fields and the
	reduction state are left to the caller.
*/
static inline void PadicSetUnitWords(PADIC_VALUE *out, UWORD *in, WORD count)
{
	SetPadicInteger(PadicUnit(out),in,count);
}
/*
 		#] PadicSetUnitWords :
 		#[ PadicGetUnitWords :

	Writes the nonzero integer unit of in as FORM words to out and returns
	their signed count (GetPadicInteger). Like the shared conversion, it may
	replace a negative unit by its magnitude, so in is only packed or read
	for its magnitude afterwards. The caller provides the space.
*/
static inline WORD PadicGetUnitWords(PADIC_VALUE *in, WORD *out)
{
	return(GetPadicInteger(PadicUnit(in),out));
}
/*
 		#] PadicGetUnitWords :
 		#[ PadicStateFromControl :

	Imports the reduction state from the control limb of a packed unit.
	The sign bit is not part of the state.
*/
static inline void PadicStateFromControl(PADIC_VALUE *out, WORD control)
{
	PadicReduction(out) = control & PADIC_STATE_MASK;
}
/*
 		#] PadicStateFromControl :
 		#[ PadicStateToControl :

	Returns the control-limb bits that record the reduction state of in.
	The packer adds the sign bit of the unit.
*/
static inline WORD PadicStateToControl(const PADIC_VALUE *in)
{
	return((WORD)PadicReduction(in));
}
/*
 		#] PadicStateToControl :
  	#] Value interface :
  	#[ Value arithmetic :
 		#[ FLINT mapping :

	Mapping to FLINT 3.6.0 padic_radix. The Value interface fold
	and this fold are the part that a future arbitrary-prime FLINT module
	replaces; all other code reaches a PADIC_VALUE only through the interface.
	Rules for every value function, unless the entry below says otherwise:
	- it returns void and stops the run through PadicError with FORM's
	  diagnostics, where FLINT returns GR_SUCCESS, GR_DOMAIN or GR_UNABLE;
	- PHEAD comes first where the operation uses the active context or the
	  worker's scratch (it stands in for FLINT's ctx argument), then the
	  result, then the operands;
	- a public padic_radix_<op> pairs with Padic<Op>. A FORM function whose
	  meaning differs from FLINT's function of that name has a FORM name.
	Values differ throughout: FORM marks an exact value by its exact flag
	where FLINT sets N = PADIC_RADIX_EXACT; a zero ball has v = N in FORM
	and v = 0 in FLINT; FORM's zero-ball bounds are its own, FLINT's follow
	rules Z1-Z3; exact units are signed in both (FLINT with
	PADIC_RADIX_SIGNED); FORM checks exponents against the full slong range,
	FLINT stores finite N up to PADIC_RADIX_ERR_MAX; FORM keeps the reduction
	state of a value, where every FLINT value is canonical; truth_t results
	of FLINT predicates are plain booleans in FORM.

	FORM                    padic_radix               Difference
	PADIC_VALUE             padic_radix_struct        unit is an fmpz, not a
	                                                  radix_integer; exact
	                                                  flag; reduction state
	PADIC_SETTINGS          padic_radix_ctx_struct    multiword prime; caps
	                                                  with has_ flags, not
	                                                  infinity; discard mode;
	                                                  global, not a gr_ctx_t
	PADIC_AUX (PHEAD)       none                      per-worker scratch and
	                                                  caches; FLINT allocates
	                                                  temporaries per call
	PadicUnit, PadicVal,    PADIC_RADIX_UNIT, _VAL,   raw field macros, used
	PadicPrec, PadicExact,  _N; N == EXACT;           only in these two folds
	PadicReduction          none
	PadicIsExact            padic_radix_is_exact      boolean, not truth_t
	PadicIsReduced,         none                      FORM imports unreduced
	PadicIsNormalized                                 stored values
	PadicUnitIsZero,        padic_radix_is_zero       boolean; FORM tells the
	PadicIsExactZero,                                 exact zero from a zero
	PadicIsZeroBall                                   ball
	PadicCopy               padic_radix_set           FORM never changes the
	                                                  precision; FLINT's set
	                                                  rounds to the context
	                                                  precision (FORM name)
	PadicGetVal             PADIC_RADIX_VAL           read only
	PadicGetPrec            PADIC_RADIX_N,            read only; unused (0
	                        padic_radix_get_error     when unpacked) for exact
	                                                  values, FLINT returns
	                                                  PADIC_RADIX_EXACT
	PadicGetUnit            none                      FORM-only: borrowed
	                                                  integer unit;
	                                                  padic_radix_get_fmpz
	                                                  returns the whole value
	PadicInit, PadicClear   padic_radix_init, _clear  no PHEAD: no context or
	                                                  scratch is used; init
	                                                  gives exact zero with
	                                                  unknown state
	PadicZero, PadicOne     padic_radix_zero, _one    no PHEAD; exact values
	                                                  as in FLINT, marked
	                                                  reduced
	(not added)             padic_radix_exact_set_si  no call site
	(not added)             zero-ball constructor     no call site outside
	                                                  the core
	PadicSetStoredFields    none                      FORM-only: fields of a
	                                                  padic_ function
	PadicSetReducedUnit     none                      FORM-only: a value from
	                                                  a proven reduced unit
	PadicSetExactUnit       padic_radix_set_fmpz,     FORM-only: exact u*p^v
	                        exact_set_fmpz            from u and v; FLINT
	                                                  takes the integer
	PadicSetUnitSi,         none                      FORM-only: integer unit
	PadicSetUnitWords                                 set from FORM's packed
	                                                  integers
	PadicGetUnitWords       none                      FORM-only: integer unit
	                                                  get as FORM words
	PadicStateFromControl,  none                      FORM-only: reduction
	PadicStateToControl                               state and the packed
	                                                  control limb
	PadicError              GR_DOMAIN, GR_UNABLE      terminates the run
	PadicReduce(...,1)      _padic_radix_finalize     internal FLINT function
	                                                  imposes no name
	PadicReduce(...,0)      none                      stored precision and
	                                                  exactness are kept
	PadicAdd                padic_radix_add           as in the rules above
	PadicNeg                padic_radix_neg           as in the rules above;
	                                                  the caps apply to the
	                                                  negation as to a new
	                                                  result
	(not used)              padic_radix_sub           no call site
	PadicMul                padic_radix_mul           as in the rules above
	PadicMulSi              padic_radix_mul_si        as in the rules above;
	                        (FLINT main only)         not in FLINT 3.6.0;
	                                                  _ui and _fmpz have no
	                                                  call site
	PadicDiv                padic_radix_div           as in the rules above
	PadicInv                padic_radix_inv           as in the rules above;
	                                                  InvPadic, the packed
	                                                  entry point, calls it
	PadicMulUncapped        none                      FORM-only: product with
	                                                  an exact value without
	                                                  caps; the caller divides
	                                                  or reduces it
	FormRatToFmpz,          none                      FORM-only extensions
	PadicSetFormRat                                   (rational extensions
	                                                  fold): a FORM rational
	                                                  as exact a*p^v and d;
	                                                  FLINT lacks rationals
	PadicMulSmallRat        none                      FORM-only extension
	                                                  (rational extensions
	                                                  fold): FLINT has
	                                                  integer scalars only
	                                                  (PadicMulSi)
	PrintPadic              padic_radix_write         FORM owns its series
	                                                  format: FormatPadicSeries
	                                                  writes the series of the
	                                                  former padic.h
	                                                  padic_get_str

 		#] FLINT mapping :
 		#[ PadicError :

	Reports a fatal p-adic arithmetic error and terminates the run.
	error identifies an exponent range, coefficient size or divisor failure.
	The calling helper has already checked the condition; successful operations
	do not call this function. Message locking keeps worker diagnostics together.
*/
static void PadicError(int error)
{
	MLOCK(ErrorMessageLock);
	if ( error == PADIC_UNCERTAIN ) {
		MesPrint("Insufficient precision for a possibly zero p-adic divisor.");
	}
	else if ( error == PADIC_DIVZERO ) {
		MesPrint("Division by zero in p-adic arithmetic.");
	}
	else if ( error == PADIC_SIZE ) {
		MesPrint("P-adic coefficient exceeds MaxTermSize.");
	}
	else {
		MesPrint("P-adic exponent or precision out of range.");
	}
	MUNLOCK(ErrorMessageLock);
	Terminate(-1);
}
/*
 		#] PadicError :
 		#[ PadicAddExponent :

	Adds signed exponents a and b without allowing signed overflow.
	Bounds are checked even when a later precision cap could lower the result.
	Writes a+b to *out; overflow emits the range diagnostic and terminates.
*/
static void PadicAddExponent(slong *out, slong a, slong b)
{
	const slong hi = INT64_MAX;
	const slong lo = -hi-1;
	if ( (b > 0 && a > hi-b) || (b < 0 && a < lo-b) ) {
		PadicError(PADIC_RANGE);
	}
	*out = a+b;
}
/*
 		#] PadicAddExponent :
 		#[ PadicSubExponent :

	Subtracts signed exponent b from a without negating b first.
	This also handles the smallest signed exponent, whose negation cannot fit.
	Writes a-b to *out; overflow emits the range diagnostic and terminates.
*/
static void PadicSubExponent(slong *out, slong a, slong b)
{
	const slong hi = INT64_MAX;
	const slong lo = -hi-1;
	if ( (b < 0 && a > hi+b) || (b > 0 && a < lo+b) ) {
		PadicError(PADIC_RANGE);
	}
	*out = a-b;
}
/*
 		#] PadicSubExponent :
 		#[ PadicPowerFits :

	Checks a lower bound on the bits needed for p^exponent against the
	storage budget words, measured in FORM words. The active prime supplies
	the bits-per-digit bound. This is
	an early rejection before allocating a power, not a new precision limit;
	passing it does not guarantee that the final packed padic_ function fits.

	Return value:
	- 1 if the size bound permits computing the power,
	- 0 if the storage budget is nonpositive or the bound already exceeds it.
*/
static int PadicPowerFits(ulong exponent, LONG words)
{
	ulong bits = fmpz_bits(PadicPrime)-1;
	return(words > 0 && exponent <= (ulong)words*BITSINWORD/bits);
}
/*
 		#] PadicPowerFits :
 		#[ CachedPadicModulus :

	Obtains p^exponent from the calling worker's single-entry modulus cache.
	Callers compute precision widths or valuation gaps with checked arithmetic.
	A different exponent replaces the cached power, after checking its size
	against existing term storage.

	Return value:
	- a borrowed pointer to the cached integer on success,
	- NULL for a nonpositive exponent or an exceeded temporary storage bound.
	The caller must not clear the integer or keep the pointer across a cache
	request for a different exponent.
*/
static const fmpz *CachedPadicModulus(PHEAD slong exponent)
{
	if ( exponent <= 0
	 || !PadicPowerFits((ulong)exponent,AM.MaxTer/(LONG)sizeof(WORD)) ) {
		return(NULL);
	}
	if ( PadicAux->modulus_exponent != exponent ) {
		fmpz_pow_ui(PadicAux->modulus,PadicPrime,(ulong)exponent);
		PadicAux->modulus_exponent = exponent;
	}
	return(PadicAux->modulus);
}
/*
 		#] CachedPadicModulus :
 		#[ PadicCanonicalise :

	Factors powers of the active prime out of out->unit into its valuation.
	The value is represented as p^v*unit with an integer unit; a nonzero
	normalized unit is not divisible by p. The denominator of a FORM
	rational never reaches a value: the FORM rational extensions move its
	factors p into the valuation themselves (PadicSetFormRat).
	Exact zero gets v=0; a finite zero ball gets v=N, its valuation lower bound.
	This step does not apply caps or reduce a finite residue modulo p^(N-v).

	An unrepresentable valuation emits the range diagnostic and terminates.
*/
static void PadicCanonicalise(PADIC_VALUE *out)
{
	slong a;
	if ( PadicIsNormalized(out) ) {
		return;
	}
	if ( PadicUnitIsZero(out) ) {
		PadicVal(out) = PadicIsExact(out) ? 0 : PadicPrec(out);
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	// Each factor p of the unit raises v by one.
	a = fmpz_remove(PadicUnit(out),PadicUnit(out),PadicPrime);
	if ( a ) {
		PadicAddExponent(&PadicVal(out),PadicVal(out),a);
	}
	PadicReduction(out) = PADIC_NORMALIZED;
}
/*
 		#] PadicCanonicalise :
 		#[ PadicApplyCaps :

	Limits the precision of a newly computed value using the active caps.
	An absolute cap limits N directly; a relative cap limits it to v+R for a
	nonzero value. A zero ball has only a valuation lower bound, so its relative
	cap supplies no further restriction. Disabled caps are ignored.

	The caller must first decide whether an exact result fits. This helper
	changes the bound and exactness flag, but does not reduce the unit.

	If v+R cannot be represented, the range diagnostic is emitted and the
	run terminates.
*/
static void PadicApplyCaps(PADIC_VALUE *out)
{
	slong bound, oldN = PadicPrec(out);
	int oldexact = PadicIsExact(out);
	if ( PadicSettings->has_absolute ) {
		if ( PadicIsExact(out) || PadicPrec(out) > PadicSettings->absolute ) {
			PadicPrec(out) = PadicSettings->absolute;
		}
		PadicExact(out) = 0;
	}
	if ( PadicSettings->has_relative && !PadicUnitIsZero(out) ) {
		PadicAddExponent(&bound,PadicVal(out),PadicSettings->relative);
		if ( PadicIsExact(out) || PadicPrec(out) > bound ) {
			PadicPrec(out) = bound;
		}
		PadicExact(out) = 0;
	}
	/* A proof for the old modulus/exact class does not cover changed fields. */
	if ( (oldN != PadicPrec(out) || oldexact != PadicIsExact(out))
	 && PadicIsReduced(out) ) {
		PadicReduction(out) = PadicUnitIsZero(out) ? PADIC_UNKNOWN : PADIC_NORMALIZED;
	}
}
/*
 		#] PadicApplyCaps :
 		#[ PadicReduceGeneral :

	Applies fit/cap rules to normalized out and reduces a finite unit modulo p^(N-v).
	With caps nonzero, this is a new conversion or arithmetic result: an exact
	unit stays exact if its base-p digit count d satisfies v+d <= A and
	d <= R for the configured caps. Other exact results become finite.
	With caps zero, an existing padic_ function keeps its stored precision.
	A quotient that is not an integer never comes here: PadicDiv reduces it
	itself, with the one-word division of PadicDivWord or an inverse.

	PadicReduce must first normalize out so cancellation can raise v before
	the fit/cap checks. Vanishing finite residues become zero balls with v=N;
	the caller decides whether to retain or discard them.

	An unrepresentable exponent or an excessive modulus emits the range or
	size diagnostic and terminates the run. A successful return leaves out
	ready for further arithmetic or packing.
*/
static inline void PadicReduceGeneral(PHEAD PADIC_VALUE *out, int caps)
{
	slong digits, width, top;
	const fmpz *modulus;
	if ( PadicIsExactZero(out) ) {
		PadicReduction(out) = PADIC_REDUCED; 
		return;
	}
	if ( caps && PadicIsExact(out) ) {
		// The sign consumes no digits in the exact-fit test.
		fmpz_abs(pauxprime,PadicUnit(out));
		digits = fmpz_flog(pauxprime,PadicPrime)+1;
		// A relative-only context does not need the potentially huge v+d sum.
		top = 0;
		if ( PadicSettings->has_absolute ) {
			PadicAddExponent(&top,PadicVal(out),digits);
		}
		if ( (!PadicSettings->has_absolute || top <= PadicSettings->absolute)
		 && (!PadicSettings->has_relative || digits <= PadicSettings->relative) ) {
			PadicReduction(out) = PADIC_REDUCED; 
			return;
		}
	}
	if ( caps ) {
		PadicApplyCaps(out);
	}
	if ( PadicIsExact(out) ) {
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	if ( PadicUnitIsZero(out) || PadicVal(out) >= PadicPrec(out) ) {
		fmpz_zero(PadicUnit(out));
		PadicVal(out) = PadicPrec(out);
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	PadicSubExponent(&width,PadicPrec(out),PadicVal(out));
	/* No modulus allocation is needed for an already bounded positive unit. */
	if ( fmpz_sgn(PadicUnit(out)) > 0
	 && (ulong)width >= fmpz_bits(PadicUnit(out)) ) {
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	modulus = CachedPadicModulus(BHEAD width);
	if ( !modulus ) {
		PadicError(PADIC_SIZE);
	}
	fmpz_mod(PadicUnit(out),PadicUnit(out),modulus);
	/* The normalized unit is coprime to p. Taking the residue preserves
	   this, so only a zero result needs its v set. */
	if ( PadicUnitIsZero(out) ) {
		PadicVal(out) = PadicPrec(out);
	}
	PadicReduction(out) = PADIC_REDUCED;
}
/*
 		#] PadicReduceGeneral :
 		#[ PadicPositiveIntegerUnit :

	Returns 1 when value's integer unit is positive, the condition for the
	cheap reduction proofs. Exactness and the prime are checked by callers.
*/
static inline int PadicPositiveIntegerUnit(const PADIC_VALUE *value)
{
	const fmpz *unit = PadicUnit(value);
#if defined(COEFF_IS_MPZ) && !defined(WINDOWS)
	/* FLINT stores small values directly; only large units need a sign query. */
	return((COEFF_IS_MPZ(*unit) ? fmpz_sgn(unit) : *unit) > 0);
#else
	return(fmpz_sgn(unit) > 0);
#endif
}
/*
 		#] PadicPositiveIntegerUnit :
 		#[ PadicUnitInRange :

	Proves 0 < unit < p^width without constructing p^width. The caller supplies
	a positive integer unit, a WORD-sized prime and a positive checked width.
	An inconclusive bound returns zero; it does not change the unit.
*/
static inline int PadicUnitInRange(const fmpz *unit, ulong p, ulong k)
{
	ulong bits, pbits, base, delta, lower, shift, top;
	int inrange;
	bits = fmpz_bits(unit);
	pbits = FLINT_BIT_COUNT(p)-1;
	/* Compare the unit's bit length with the bound p^k >= 2^(k*pbits). */
	inrange = k >= bits || k*pbits >= bits;
	if ( !inrange ) {
		/* Near 2^b, p^k >= (2^b-k*(2^b-p))*2^(b*(k-1)). */
		pbits = FLINT_BIT_COUNT(p-1);
		base = (ulong)1 << pbits;
		delta = base-p;
		if ( delta == 0 || k <= (base-1)/delta ) {
			lower = base-k*delta;
			shift = pbits*(k-1);
			top = shift+FLINT_BIT_COUNT(lower);
			if ( bits < top ) {
				inrange = 1;
			}
			else if ( bits == top ) {
				fmpz_t high;
				/* Equal bit lengths require comparing the leading bits. */
				fmpz_init(high);
				fmpz_tdiv_q_2exp(high,unit,shift);
				inrange = fmpz_cmp_ui(high,lower) < 0;
				fmpz_clear(high);
			}
		}
	}
	return(inrange);
}
/*
 		#] PadicUnitInRange :
 		#[ PadicReduceStored :

	Preserves stored precision and exactness. Known reduction returns before
	any numerical proof; other values use the existing cheap proofs/fallback.
*/
static inline void PadicReduceStored(PHEAD PADIC_VALUE *out)
{
	const fmpz *unit = PadicUnit(out);
	ulong p;
	if ( PadicIsReduced(out) ) {
		return;
	}
	if ( PadicIsExact(out) || PadicPrec(out) <= PadicVal(out)
	 || (ulong)PadicPrec(out)-(ulong)PadicVal(out) > (ulong)INT64_MAX ) {
		goto Reduce;
	}
	/* The cheap proofs need a WORD-sized prime (wordprime is 0 otherwise). */
	p = (ulong)PadicSettings->wordprime;
	if ( p && PadicPositiveIntegerUnit(out)
	 && PadicUnitInRange(unit,p,(ulong)PadicPrec(out)-(ulong)PadicVal(out))
	 && (PadicIsNormalized(out) || fmpz_fdiv_ui(unit,p) != 0) ) {
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
Reduce:
	if ( !PadicIsNormalized(out) ) {
		PadicCanonicalise(out);
	}
	PadicReduceGeneral(BHEAD out,0);
}
/*
 		#] PadicReduceStored :
 		#[ PadicReduceResult :

	Applies active result caps exactly once. The general new-result fallback
	owns exact-fit decisions and normalization when the cheap proof declines.
*/
static inline void PadicReduceResult(PHEAD PADIC_VALUE *out)
{
	const fmpz *unit = PadicUnit(out);
	ulong p;
	if ( PadicIsReduced(out) && !PadicIsExact(out) ) {
		PadicApplyCaps(out);
		PadicReduceStored(BHEAD out);
		return;
	}
	if ( PadicIsExact(out) ) {
		goto NewResult;
	}
	/* The cheap proofs need a WORD-sized prime (wordprime is 0 otherwise). */
	p = (ulong)PadicSettings->wordprime;
	if ( !p || !PadicPositiveIntegerUnit(out) ) {
		goto NewResult;
	}
	if ( !PadicIsNormalized(out) ) {
		ulong residue;
#if defined(COEFF_IS_MPZ) && !defined(WINDOWS)
		/* A small FLINT integer stores its positive value directly. */
		residue = !COEFF_IS_MPZ(*unit) ? (ulong)*unit % p : fmpz_fdiv_ui(unit,p);
#else
		residue = fmpz_fdiv_ui(unit,p);
#endif
		if ( residue == 0 ) {
			goto NewResult;
		}
		PadicReduction(out) = PADIC_NORMALIZED;
	}
	PadicApplyCaps(out);
	if ( PadicPrec(out) <= PadicVal(out) ) {
		fmpz_zero(PadicUnit(out));
		PadicVal(out) = PadicPrec(out);
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	if ( (ulong)PadicPrec(out)-(ulong)PadicVal(out) <= (ulong)INT64_MAX
	 && PadicUnitInRange(unit,p,(ulong)PadicPrec(out)-(ulong)PadicVal(out)) ) {
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	/* Normalization is known and the caps above have already been applied. */
	PadicReduceGeneral(BHEAD out,0);
	return;
NewResult:
	if ( !PadicIsNormalized(out) ) {
		PadicCanonicalise(out);
	}
	PadicReduceGeneral(BHEAD out,1);
}
/*
 		#] PadicReduceResult :
 		#[ PadicReduce :

	Reduces exact or finite scratch value out using the active prime. With caps
	zero, stored precision and exactness are preserved; otherwise the active
	fit/cap rules apply. The context must be active; stored inputs must have
	passed the prime check.

	Dispatches once between stored values and new results, so neither simple
	path carries a cap flag. Exact values, negative units, large primes and
	inconclusive bounds retain general reduction. A successful return leaves
	out ready for use; zero retention or removal remains the caller's decision.

	Exponent overflow or an exceeded temporary storage bound emits the
	corresponding diagnostic and terminates the run.
*/
static inline void PadicReduce(PHEAD PADIC_VALUE *out, int caps)
{
	if ( caps ) {
		PadicReduceResult(BHEAD out);
	}
	else {
		PadicReduceStored(BHEAD out);
	}
}
/*
 		#] PadicReduce :
 		#[ PadicAdd :

	Adds normalized exact or finite values x and y into scratch out, which may
	be x or y.
	The sum uses the smaller finite input bound; exact operands contribute no
	error bound. Valuations are aligned by shifting units, not whole values.
	An exact result is tested for fit only after the sum is reduced.

	Distant high terms can be omitted once they cannot affect the capped
	residue or an exact cancellation. For example, 342-343 must first reduce
	to exact -1 even when the original operands exceed the current cap.

	The sum writes out's unit while it still reads both operands' units, so an
	aliased operand is first moved aside: the record is copied by value, which
	moves its FLINT storage (an fmpz is one word), and out gets a fresh unit.
	No number is copied; the moved storage is released afterwards.

	Exponent or storage failures emit the corresponding diagnostic and terminate.
	A successful sum, including zero, is left for the caller's retention policy.
*/
static void PadicAdd(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x, const PADIC_VALUE *y)
{
	const PADIC_VALUE *low = x, *high = y;
	slong gap, limit, digits;
	const fmpz *power;
	if ( out == x || out == y ) {
		PADIC_VALUE in = *out;
		fmpz_init(PadicUnit(out));
		PadicAdd(BHEAD out,x == out ? &in : x,y == out ? &in : y);
		fmpz_clear(PadicUnit(&in));
		return;
	}
	if ( PadicIsExactZero(x) ) {
		PadicCopy(out,y); 
		PadicReduce(BHEAD out,1); 
		return;
	}
	if ( PadicIsExactZero(y) ) {
		PadicCopy(out,x); 
		PadicReduce(BHEAD out,1); 
		return;
	}
	if ( PadicVal(low) > PadicVal(high) ) { 
		low = y; 
		high = x; 
	}
	PadicVal(out) = PadicVal(low);
	PadicExact(out) = PadicIsExact(x) && PadicIsExact(y);
	PadicPrec(out) = PadicIsExact(x) ? PadicPrec(y)
		: (PadicIsExact(y) ? PadicPrec(x) : FLINT_MIN(PadicPrec(x),PadicPrec(y)));
	PadicReduction(out) = PADIC_UNKNOWN; /* Alignment/addition can cancel p digits. */
	PadicSubExponent(&gap,PadicVal(high),PadicVal(low));
	/* With unequal valuations the lower nonzero unit cannot cancel. Cap before
	   shifting a distant high unit, avoiding huge exact powers just to fail fit. */
	if ( !PadicIsExact(out) && gap && PadicVal(high) >= PadicPrec(out) ) {
		fmpz_set(PadicUnit(out),PadicUnit(low));
		PadicReduce(BHEAD out,1); 
		return;
	}
	if ( gap && !PadicUnitIsZero(low) ) {
		fmpz_set(PadicUnit(out),PadicUnit(low));
		PadicApplyCaps(out);
		if ( PadicPrec(out) <= PadicVal(low) ) { 
			PadicReduce(BHEAD out,0); 
			return; 
		}
		PadicSubExponent(&limit,PadicPrec(out),PadicVal(low));
		if ( !PadicIsExact(x) || !PadicIsExact(y) ) {
			if ( gap >= limit ) { 
				PadicReduce(BHEAD out,0); 
				return; 
			}
		}
		else {
			/* The bit count of the lower unit bounds its magnitude. If it could
			   nearly cancel the shifted unit, compute the exact sum before
			   testing fit (for example 342-343 is exact -1 at A2). The added
			   bit is a safety margin: a larger bound only computes more exact
			   sums and never changes the result. */
			digits = (slong)fmpz_bits(PadicUnit(low))+1;
			if ( gap > limit && gap > digits ) { 
				PadicReduce(BHEAD out,0); 
				return; 
			}
			PadicExact(out) = 1;
		}
	}
	fmpz_set(PadicUnit(out),PadicUnit(high));
	if ( gap && !PadicUnitIsZero(high) ) {
		power = CachedPadicModulus(BHEAD gap);
		if ( !power ) {
			PadicError(PADIC_SIZE);
		}
		fmpz_mul(PadicUnit(out),PadicUnit(out),power);
	}
	fmpz_add(PadicUnit(out),PadicUnit(out),PadicUnit(low));
	PadicReduce(BHEAD out,1);
}
/*
 		#] PadicAdd :
 		#[ PadicNeg :

	Negates the normalized value x into scratch value out, which may be x.
	The negation is a new result, the product of x with the exact -1: v and
	N are kept, and then the active caps apply as in PadicApplyCaps.

	A reduced finite x with a positive unit u takes the fast path. With N'
	the capped bound and M = p^(N'-v), the unit of -x is M-r, where r is the
	residue of u modulo M: r = u when the caps keep N, because a reduced
	unit is below p^(N-v), and r = u mod M when caps lowered since x was
	stored cut N. r is nonzero, because p does not divide u. For p = 7,
	v = 0, N = 2 and u = 10: M = 49, and -x = 39 + O(7^2).

	Only a nonzero reduced finite unit takes the form M-r. The exact zero, a
	zero ball and exact values, and caps that leave no digits, an
	unrepresentable width or a modulus beyond the size limit, take the
	general path of PadicMulSi with c = -1 instead, which raises any size
	or range diagnostic. The fast path checks v+R of the relative cap first,
	in the same order as the general path, and uses the borrowed modulus
	before any other power is requested.
*/
static void PadicNeg(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x)
{
	const fmpz *M;
	slong val = PadicVal(x), prec = PadicPrec(x), bound;
	if ( !PadicIsExact(x) && PadicIsReduced(x) && PadicPositiveIntegerUnit(x) ) {
		if ( PadicSettings->has_absolute && prec > PadicSettings->absolute ) {
			prec = PadicSettings->absolute;
		}
		if ( PadicSettings->has_relative ) {
			PadicAddExponent(&bound,val,PadicSettings->relative);
			if ( prec > bound ) {
				prec = bound;
			}
		}
		M = prec > val && (ulong)prec-(ulong)val <= (ulong)INT64_MAX
			? CachedPadicModulus(BHEAD prec-val) : NULL;
		if ( M ) {
			if ( fmpz_cmp(PadicUnit(x),M) >= 0 ) {
				fmpz_mod(PadicUnit(out),PadicUnit(x),M);
				fmpz_sub(PadicUnit(out),M,PadicUnit(out));
			}
			else {
				fmpz_sub(PadicUnit(out),M,PadicUnit(x));
			}
			PadicVal(out) = val;
			PadicPrec(out) = prec;
			PadicExact(out) = 0;
			PadicReduction(out) = PADIC_REDUCED;
			return;
		}
	}
	PadicMulSi(BHEAD out,x,-1);
}
/*
 		#] PadicNeg :
 		#[ PadicMulLimbs :

	Loads the positive integer u into the n limbs at out, shifted left by norm
	like the normalized modulus d. Returns 1 when u is below the modulus, so
	that out < d, and 0 otherwise (out is then scratch). A one-limb modulus
	is kept unshifted (norm 0).
*/
static int PadicMulLimbs(mp_limb_t *out, const fmpz *u, slong n,
	ulong norm, const mp_limb_t *d)
{
	if ( (slong)fmpz_size(u) > n ) {
		return(0);
	}
	fmpz_get_ui_array(out,n,u);
	/* A bit shifted out means u >= 2^(n*FLINT_BITS-norm) > modulus. */
	if ( norm && mpn_lshift(out,out,n,(unsigned int)norm) ) {
		return(0);
	}
	return(mpn_cmp(out,d,n) < 0);
}
/*
 		#] PadicMulLimbs :
 		#[ PadicMulModulus :

	Makes the worker's mullimbs hold M = p^width for PadicMulModular: a copy
	of M shifted left until its top bit is set (a one-limb M stays unshifted),
	the shift, and the precomputed inverses of FLINT's modular arithmetic.
	They are kept for the last width. A new width takes M from
	CachedPadicModulus, so no power is computed that fails its size check.

	Return value:
	- 1 when mullimbs holds M for width,
	- 0 if CachedPadicModulus refuses p^width; the caller then declines.
*/
static inline int PadicMulModulus(PHEAD slong width)
{
	PADIC_AUX *aux = PadicAux;
	mp_limb_t *d;
	slong n;
	/* Layout of mullimbs: d, dinv (n limbs each), a (n+1), b, r (n), q (2). */
	if ( aux->mulexponent != width ) {
		const fmpz *modulus = CachedPadicModulus(BHEAD width);
		if ( !modulus ) {
			return(0);
		}
		n = (slong)fmpz_size(modulus);
		aux->mulexponent = -1;
		if ( 5*n+3 > aux->mulcapacity ) {
			if ( aux->mullimbs ) {
				M_free(aux->mullimbs,"PADIC_AUX mullimbs");
			}
			aux->mullimbs = Malloc1((5*n+3)*sizeof(mp_limb_t),"PADIC_AUX mullimbs");
			aux->mulcapacity = 5*n+3;
		}
		d = aux->mullimbs;
		fmpz_get_ui_array(d,n,modulus);
		if ( n == 1 ) {
			aux->mulnorm = 0;
			aux->mulinv = n_preinvert_limb(d[0]);
		}
		else {
			aux->mulnorm = FLINT_BITS-FLINT_BIT_COUNT(d[n-1]);
			if ( aux->mulnorm ) {
				mpn_lshift(d,d,n,(unsigned int)aux->mulnorm);
			}
			flint_mpn_preinvn(d+n,d,n);
			aux->mulinv = flint_mpn_preinv1(d[n-1],d[n-2]);
		}
		aux->nmullimbs = n;
		aux->mulexponent = width;
	}
	return(1);
}
/*
 		#] PadicMulModulus :
 		#[ PadicMulModular :

	Writes the reduced finite value u1*u2*p^val + O(p^prec) to out, or its
	negative when negative is set. u1 and u2 are positive integers, neither
	divisible by p, and PadicMulModulus has loaded M = p^(prec-val) into the
	worker's mullimbs. The residue of u1*u2 modulo M is computed with the
	normalized copy of M and its precomputed inverses, as FLINT's modular
	arithmetic does:
	- a one-limb M: n_mulmod2_preinv;
	- an operand of one limb: one multiplication by that limb and a single
	  quotient-limb division step (flint_mpn_divrem_preinv1);
	- otherwise flint_mpn_mulmod_preinvn.
	The residue r is not divisible by p, so it is nonzero, and the residue
	of a negative product is M-r.

	Return value:
	- 1 with out written,
	- 0 if an operand of several limbs is not below M. Nothing is written
	  then, so u1 and u2 may belong to a value that out aliases.
*/
static inline int PadicMulModular(PHEAD PADIC_VALUE *out, const fmpz *u1,
	const fmpz *u2, int negative, slong val, slong prec)
{
	PADIC_AUX *aux = PadicAux;
	const fmpz *swap;
	mp_limb_t *d, *dinv, *a, *b, *r, *q;
	slong n = aux->nmullimbs;
	ulong norm = aux->mulnorm;
	d = aux->mullimbs;
	dinv = d+n;
	a = dinv+n;
	b = a+n+1;
	r = b+n;
	q = r+n;
	/* Put a one-limb operand, if any, in u2. */
	if ( fmpz_size(u1) <= 1 && fmpz_size(u2) > 1 ) {
		swap = u1;
		u1 = u2;
		u2 = swap;
	}
	if ( !PadicMulLimbs(a,u1,n,norm,d) ) {
		return(0);
	}
	/* Each branch leaves the residue in a, shifted left by norm like d. */
	if ( n == 1 ) {
		if ( !PadicMulLimbs(b,u2,n,norm,d) ) {
			return(0);
		}
		a[0] = n_mulmod2_preinv(a[0],b[0],d[0],aux->mulinv);
	}
	else if ( fmpz_size(u2) <= 1 ) {
		/* a < d and u2 < 2^FLINT_BITS: one quotient limb; remainder in a. */
		a[n] = mpn_mul_1(a,a,n,fmpz_get_ui(u2));
		flint_mpn_divrem_preinv1(q,a,n+1,d,n,aux->mulinv);
	}
	else {
		if ( !PadicMulLimbs(b,u2,n,norm,d) ) {
			return(0);
		}
		/* The result is written to r, apart from both inputs. */
		flint_mpn_mulmod_preinvn(r,a,b,n,d,dinv,norm);
		mpn_copyi(a,r,n);
	}
	/* The residue is nonzero, so that of a negative product is d minus it. */
	if ( negative ) {
		mpn_sub_n(a,d,a,n);
	}
	if ( norm ) {
		mpn_rshift(a,a,n,(unsigned int)norm);
	}
	fmpz_set_ui_array(PadicUnit(out),a,n);
	PadicVal(out) = val;
	PadicPrec(out) = prec;
	PadicExact(out) = 0;
	PadicReduction(out) = PADIC_REDUCED;
	return(1);
}
/*
 		#] PadicMulModular :
 		#[ PadicMulReduced :

	Fast path of PadicMul for two reduced values with nonzero units, at least
	one of them finite: the common product of stored coefficients. PadicMulSi
	uses it for a stored coefficient times an integer. A finite
	reduced unit is a positive integer below p^(N-v), an exact one a nonzero
	integer; neither is divisible by p. The product is therefore finite, its
	unit is again a p-adic unit and it cannot be a zero ball or gain valuation.
	val and prec are the caller's checked valuation and justified bound.

	The active caps are applied to prec exactly as PadicApplyCaps does for a
	finite nonzero value, including its v+R range check. With width =
	prec-val, PadicMulModulus loads M = p^width and PadicMulModular computes
	the residue of the product modulo M. The larger operands must be below M.
	A negative exact unit is multiplied by its magnitude, and the product is
	negated modulo M. This replaces the integer product, the reduction
	dispatch and fmpz_mod of the general path; the residue, bound, valuation
	and state equal the general result.

	A failing size check of the power declines, so the fast path computes no
	power that the general path would refuse. Declining also covers caps that
	leave no digits, unrepresentable widths and larger operands, and happens
	before out is written, so out may alias x or y.

	Return value:
	- 1 with the reduced product in out,
	- 0 if the general path must compute the product.
	A failed v+R range check terminates the run, as in PadicApplyCaps.
*/
static int PadicMulReduced(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y, slong val, slong prec)
{
	const fmpz *ux = PadicUnit(x), *uy = PadicUnit(y);
	slong width, bound;
	int negative = 0;
	/* Finite units must be positive; an exact one only nonzero (PadicMul
	   has removed exact zero). */
	if ( !PadicIsReduced(x) || !PadicIsReduced(y)
	 || (PadicIsExact(x) && PadicIsExact(y))
	 || (!PadicIsExact(x) && !PadicPositiveIntegerUnit(x))
	 || (!PadicIsExact(y) && !PadicPositiveIntegerUnit(y)) ) {
		return(0);
	}
	if ( PadicSettings->has_absolute && prec > PadicSettings->absolute ) {
		prec = PadicSettings->absolute;
	}
	if ( PadicSettings->has_relative ) {
		PadicAddExponent(&bound,val,PadicSettings->relative);
		if ( prec > bound ) {
			prec = bound;
		}
	}
	if ( prec <= val || (ulong)prec-(ulong)val > (ulong)INT64_MAX ) {
		return(0);
	}
	width = prec-val;
	if ( !PadicMulModulus(BHEAD width) ) {
		return(0);
	}
	/* Only an exact unit can be negative, and at most one operand is exact,
	   so the scratch integer holds at most one magnitude. */
	if ( fmpz_sgn(ux) < 0 ) {
		fmpz_neg(pauxprime,ux);
		ux = pauxprime;
		negative = 1;
	}
	else if ( fmpz_sgn(uy) < 0 ) {
		fmpz_neg(pauxprime,uy);
		uy = pauxprime;
		negative = 1;
	}
	return(PadicMulModular(BHEAD out,ux,uy,negative,val,prec));
}
/*
 		#] PadicMulReduced :
 		#[ PadicMul :

	Multiplies normalized values x and y into scratch value out, which may be
	x or y.
	The operands use integer units and separate powers of p. Their valuations
	add; finite operands justify the bound min(Nx+vy, Ny+vx).
	An exact operand contributes no finite error bound. Zero balls use their
	valuation lower bounds, while either exact-zero operand makes an exact zero.

	Every operand field is read before out is written, so aliasing is safe;
	fmpz_mul accepts aliased arguments. Exponent overflow is checked in the
	order valuation, then the bounds of x and y. Reduced units of which at
	least one is finite take the modular fast path PadicMulReduced instead.

	Active caps apply after the product and its justified bound are known.
	Exponent or storage failures terminate through PadicError; the caller packs
	the result and decides whether a finite zero ball is retained.
*/
static void PadicMul(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y)
{
	int xexact = PadicIsExact(x), yexact = PadicIsExact(y);
	int normalized = PadicIsNormalized(x) && PadicIsNormalized(y);
	slong val, prec = 0, other;
	if ( PadicIsExactZero(x) || PadicIsExactZero(y) ) {
		fmpz_zero(PadicUnit(out));
		PadicExact(out) = 1;
		PadicVal(out) = PadicPrec(out) = 0;
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	PadicAddExponent(&val,PadicVal(x),PadicVal(y));
	// Only finite operands contribute a bound on the unknown digits.
	if ( !xexact ) {
		PadicAddExponent(&prec,PadicPrec(x),PadicVal(y));
	}
	if ( !yexact ) {
		PadicAddExponent(&other,PadicPrec(y),PadicVal(x));
		if ( xexact || other < prec ) {
			prec = other;
		}
	}
	if ( !(xexact && yexact) && PadicMulReduced(BHEAD out,x,y,val,prec) ) {
		return;
	}
	fmpz_mul(PadicUnit(out),PadicUnit(x),PadicUnit(y));
	PadicVal(out) = val;
	PadicPrec(out) = prec;
	PadicExact(out) = xexact && yexact;
	PadicReduction(out) = normalized ? PADIC_NORMALIZED : PADIC_UNKNOWN;
	PadicReduce(BHEAD out,1);
}
/*
 		#] PadicMul :
 		#[ PadicMulSi :

	Multiplies the normalized value x by the signed integer c into scratch
	value out, which may be x. The product is a new result, the product of
	x with the exact value c that PadicMulUncapped and PadicReduce(...,1)
	form, without making c a FORM rational: c = p^k*m, where p does not
	divide m, shifts the valuation and a finite bound of x by k, and the
	unit becomes u*m with the sign of c. Then the active caps apply: an
	exact product stays exact only if it fits them, and a zero ball keeps
	v = N with its shifted bound, which only an absolute cap can lower.
	c = 0 or an exact-zero x gives the exact zero. For p = 7 and an
	absolute cap of 4 or more, c = -98 = -2*7^2 multiplies 3 + O(7^2) to
	1*7^2 + 6*7^3 + O(7^4), since -6 = 43 = 1 + 6*7 (mod 7^2).

	A reduced finite x with a positive unit takes the modular fast path of
	PadicMul (PadicMulReduced) with the exact factor sign(c)*m*p^k, which
	is a small FLINT integer for the one-word c of MulRatToPadic. The
	residue of u*m modulo the capped M = p^(N'-v') then costs one product
	with a single limb and one division step with the cached inverse of M
	(one modular multiplication when M is a single limb). When it declines,
	the product is formed and reduced as any new result. Both give the same
	residue, bound, valuation and state.

	A prime above one limb cannot divide |c|, which fits one. The valuation,
	then the finite bound, is checked as in PadicMulUncapped; the caps and
	the reduction then check v+R and the size of the modulus, as for any new
	result. Failures emit the range or size diagnostic and terminate.
*/
static void PadicMulSi(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x, slong c)
{
	PADIC_VALUE y;
	ulong m = c < 0 ? -(ulong)c : (ulong)c, p = (ulong)PadicSettings->wordprime;
	slong k = 0, val, prec = 0;
	int exact = PadicIsExact(x), normalized = PadicIsNormalized(x), done;
	if ( c == 0 || PadicIsExactZero(x) ) {
		PadicZero(out);
		return;
	}
	if ( !p && fmpz_abs_fits_ui(PadicPrime) ) {
		p = fmpz_get_ui(PadicPrime);
	}
	while ( p && m % p == 0 ) {
		m /= p;
		k++;
	}
	PadicAddExponent(&val,PadicVal(x),k);
	if ( !exact ) {
		PadicAddExponent(&prec,PadicPrec(x),k);
	}
	if ( !exact && PadicIsReduced(x) ) {
		PadicInit(&y);
		fmpz_set_ui(PadicUnit(&y),m);
		if ( c < 0 ) {
			fmpz_neg(PadicUnit(&y),PadicUnit(&y));
		}
		PadicVal(&y) = k;
		PadicReduction(&y) = PADIC_REDUCED;
		done = PadicMulReduced(BHEAD out,x,&y,val,prec);
		PadicClear(&y);
		if ( done ) {
			return;
		}
	}
	fmpz_mul_ui(PadicUnit(out),PadicUnit(x),m);
	if ( c < 0 ) {
		fmpz_neg(PadicUnit(out),PadicUnit(out));
	}
	PadicVal(out) = val;
	PadicPrec(out) = prec;
	PadicExact(out) = exact;
	/* A zero ball keeps v = N; a product of p-adic units stays normalized. */
	PadicReduction(out) = !PadicUnitIsZero(out) && normalized ? PADIC_NORMALIZED : PADIC_UNKNOWN;
	PadicReduce(BHEAD out,1);
}
/*
 		#] PadicMulSi :
 		#[ PadicDivWord :

	Sets out to u/d modulo M = p^width, for an integer u and a one-word
	d > 1 that p does not divide. c = -u/M mod d makes u+c*M divisible by d,
	and (u+c*M)/d is congruent to u/d modulo M. For p = 7, M = 49, d = 9 and
	u = 20: c = 4 and (20+4*49)/9 = 24, and 9*24 = 216 = 20 (mod 49).
	1/M mod d is kept in the worker's PADIC_AUX for the last width and d;
	PadicMulSmallRat uses the same quantity and shares it.

	For 0 <= u < M the result lies in [0,M), because c < d; for other u the
	caller still reduces it modulo M. out may be u.
*/
static void PadicDivWord(PHEAD fmpz_t out, const fmpz *u, ulong d,
	const fmpz *M, slong width)
{
	PADIC_AUX *aux = PadicAux;
	ulong r, c;
	if ( aux->scaleexponent != width || aux->scaled != d ) {
		aux->scaleinv = n_invmod(fmpz_fdiv_ui(M,d),d);
		aux->scaleexponent = width;
		aux->scaled = d;
	}
	r = fmpz_fdiv_ui(u,d);
	c = r ? d-n_mulmod2(r,aux->scaleinv,d) : 0;
	fmpz_set(out,u);
	fmpz_addmul_ui(out,M,c);
	fmpz_divexact_ui(out,out,d);
}
/*
 		#] PadicDivWord :
 		#[ PadicDivReduced :

	Fast path of PadicDiv for a nonzero numerator unit when at least one
	operand is finite. Both units are integers that p does not divide, so
	the quotient is finite with valuation val, and its unit is the residue
	of ux/uy modulo M = p^width, width = prec-val after the active caps. The
	caps are applied to prec exactly as PadicApplyCaps does for a finite
	nonzero value, including its v+R range check.

	The numerator is first brought into [0,M): a unit that is not below M
	is reduced with fmpz_mod, which also absorbs its sign; a negative unit
	below M is replaced by its magnitude. The sign of that unit and of the
	divisor is restored at the end: the residue r of a p-adic unit is
	nonzero, so the residue of the negative quotient is M-r. Then:
	- a one-word divisor d divides with PadicDivWord, without an inverse;
	- a larger divisor is inverted modulo M with fmpz_invmod, and
	  PadicMulModular multiplies the numerator by the inverse. The inverse
	  is kept in the worker's PADIC_AUX for the last divisor magnitude and
	  width, so a repeated divisor costs one modular product.
	The general path in PadicDiv gives the same residue, bound, valuation
	and state, whether it divides the units exactly or not.

	Declining covers a zero numerator unit, caps that leave no digits,
	unrepresentable widths and a failing size check of p^width, so no power
	is computed that the general path would refuse.

	Return value:
	- 1 with the reduced quotient in out,
	- 0 if the general path must compute the quotient.
	out must differ from x and y. A failed v+R range check terminates the
	run, as in PadicApplyCaps.
*/
static int PadicDivReduced(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y, slong val, slong prec)
{
	PADIC_AUX *aux = PadicAux;
	const fmpz *ux = PadicUnit(x), *uy = PadicUnit(y), *M;
	slong width, bound;
	ulong d;
	int negative = 0;
	if ( PadicUnitIsZero(x) ) {
		return(0);
	}
	if ( PadicSettings->has_absolute && prec > PadicSettings->absolute ) {
		prec = PadicSettings->absolute;
	}
	if ( PadicSettings->has_relative ) {
		PadicAddExponent(&bound,val,PadicSettings->relative);
		if ( prec > bound ) {
			prec = bound;
		}
	}
	if ( prec <= val || (ulong)prec-(ulong)val > (ulong)INT64_MAX ) {
		return(0);
	}
	width = prec-val;
	M = CachedPadicModulus(BHEAD width);
	if ( !M ) {
		return(0);
	}
	if ( fmpz_cmpabs(ux,M) >= 0 ) {
		fmpz_mod(pauxprime,ux,M);
		ux = pauxprime;
	}
	else if ( fmpz_sgn(ux) < 0 ) {
		fmpz_neg(pauxprime,ux);
		ux = pauxprime;
		negative = 1;
	}
	if ( fmpz_sgn(uy) < 0 ) {
		negative ^= 1;
	}
	if ( !fmpz_abs_fits_ui(uy) ) {
		if ( aux->divexponent != width || fmpz_cmpabs(aux->divunit,uy) != 0 ) {
			aux->divexponent = -1;
			fmpz_abs(aux->divunit,uy);
			if ( !fmpz_invmod(aux->divinv,aux->divunit,M) ) {
				return(0);
			}
			aux->divexponent = width;
		}
		/* Both factors are below M, so PadicMulModular does not decline. */
		if ( !PadicMulModulus(BHEAD width) ) {
			return(0);
		}
		return(PadicMulModular(BHEAD out,ux,aux->divinv,negative,val,prec));
	}
	/* fmpz_get_ui is defined for nonnegative values only; out is scratch. */
	if ( fmpz_sgn(uy) < 0 ) {
		fmpz_neg(PadicUnit(out),uy);
		d = fmpz_get_ui(PadicUnit(out));
	}
	else {
		d = fmpz_get_ui(uy);
	}
	if ( d == 1 ) {
		fmpz_set(PadicUnit(out),ux);
	}
	else {
		PadicDivWord(BHEAD PadicUnit(out),ux,d,M,width);
	}
	if ( negative ) {
		fmpz_sub(PadicUnit(out),M,PadicUnit(out));
	}
	PadicVal(out) = val;
	PadicPrec(out) = prec;
	PadicExact(out) = 0;
	PadicReduction(out) = PADIC_REDUCED;
	return(1);
}
/*
 		#] PadicDivReduced :
 		#[ PadicDiv :

	Divides normalized value x by y into scratch value out, which may be x or y.
	The operands use integer units and separate powers of p; p divides
	neither nonzero unit. Their valuations subtract; finite operands justify
	the bound min(Nx-vy, Ny+vx-2*vy). An exact operand contributes no finite
	error bound.

	The divisor is checked before handling an exact-zero numerator: an exact
	zero divisor is division by zero, while a finite zero ball has insufficient
	precision for division. Exponent overflow is checked in the same order as
	the bounds are formed below.

	With a finite operand, PadicDivReduced computes the residue of the
	quotient modulo the capped p^(N-v). Otherwise, or when it declines, the
	units are divided here:
	- a divisor unit that divides the numerator unit gives an integer
	  quotient, reduced like any new result: it stays exact if both operands
	  are exact and it fits the caps;
	- any other quotient has no integer unit, so it cannot stay exact. At
	  least one cap is always active, so the caps make it finite, and its
	  residue modulo p^(N-v) is the numerator unit times the inverse of the
	  divisor unit. A one-word divisor uses PadicDivWord instead.
	For example, with p = 7 and two digits of relative precision, exact 3
	divided by exact 2 is 5 + 3*7 + O(7^2): 2*26 = 52 = 3 (mod 49).

	The quotient is written while both units are still read, so an aliased
	operand is first moved aside as in PadicAdd.

	Divisor, exponent or storage failures terminate through PadicError.
	The caller packs the result and applies the finite-zero retention policy.
*/
static void PadicDiv(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y)
{
	int xexact = PadicIsExact(x), yexact = PadicIsExact(y);
	int normalized = PadicIsNormalized(x) && PadicIsNormalized(y);
	slong val, prec = 0, bound, other, width;
	const fmpz *uy = PadicUnit(y), *modulus;
	if ( out == x || out == y ) {
		PADIC_VALUE in = *out;
		fmpz_init(PadicUnit(out));
		PadicDiv(BHEAD out,x == out ? &in : x,y == out ? &in : y);
		fmpz_clear(PadicUnit(&in));
		return;
	}
	if ( PadicUnitIsZero(y) ) {
		PadicError(yexact ? PADIC_DIVZERO : PADIC_UNCERTAIN);
	}
	if ( PadicIsExactZero(x) ) {
		fmpz_zero(PadicUnit(out));
		PadicExact(out) = 1;
		PadicVal(out) = PadicPrec(out) = 0;
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	PadicSubExponent(&val,PadicVal(x),PadicVal(y));
	// Only finite operands contribute a bound on the unknown digits.
	if ( !xexact ) {
		PadicSubExponent(&prec,PadicPrec(x),PadicVal(y));
	}
	if ( !yexact ) {
		PadicSubExponent(&other,PadicPrec(y),PadicVal(y));
		PadicSubExponent(&bound,PadicVal(x),PadicVal(y));
		PadicAddExponent(&other,other,bound);
		if ( xexact || other < prec ) {
			prec = other;
		}
	}
	if ( !(xexact && yexact) && PadicDivReduced(BHEAD out,x,y,val,prec) ) {
		return;
	}
	PadicVal(out) = val;
	PadicPrec(out) = prec;
	PadicExact(out) = xexact && yexact;
	if ( fmpz_divisible(PadicUnit(x),uy) ) {
		fmpz_divexact(PadicUnit(out),PadicUnit(x),uy);
		PadicReduction(out) = normalized ? PADIC_NORMALIZED : PADIC_UNKNOWN;
		PadicReduce(BHEAD out,1);
		return;
	}
	/* The unit is nonzero, so the relative cap applies to it. */
	fmpz_set(PadicUnit(out),PadicUnit(x));
	PadicReduction(out) = PADIC_NORMALIZED;
	PadicApplyCaps(out);
	if ( PadicVal(out) >= PadicPrec(out) ) {
		fmpz_zero(PadicUnit(out));
		PadicVal(out) = PadicPrec(out);
		PadicReduction(out) = PADIC_REDUCED;
		return;
	}
	PadicSubExponent(&width,PadicPrec(out),PadicVal(out));
	modulus = CachedPadicModulus(BHEAD width);
	if ( !modulus ) {
		PadicError(PADIC_SIZE);
	}
	if ( fmpz_abs_fits_ui(uy) ) {
		fmpz_abs(pauxprime,uy);
		if ( fmpz_sgn(uy) < 0 ) {
			fmpz_neg(PadicUnit(out),PadicUnit(out));
		}
		PadicDivWord(BHEAD PadicUnit(out),PadicUnit(out),fmpz_get_ui(pauxprime),
			modulus,width);
	}
	else {
		fmpz_invmod(pauxprime,uy,modulus);
		fmpz_mul(PadicUnit(out),PadicUnit(out),pauxprime);
	}
	/* The residue of a p-adic unit is nonzero and again a p-adic unit. */
	fmpz_mod(PadicUnit(out),PadicUnit(out),modulus);
	PadicReduction(out) = PADIC_REDUCED;
}
/*
 		#] PadicDiv :
 		#[ PadicInv :

	Inverts the normalized value x into scratch value out, which may be x.
	This is PadicDiv of the exact one by x: a finite x of valuation v and
	bound N justifies the inverse bound N-2*v before the active caps, and an
	exact x gives an exact inverse when it fits the caps. The one is a local
	value, so no worker scratch value is disturbed.

	A zero x (exact zero or zero ball), exponent or storage failures
	terminate through PadicError, as in PadicDiv.
*/
static void PadicInv(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x)
{
	PADIC_VALUE one;
	PadicInit(&one);
	PadicOne(&one);
	PadicDiv(BHEAD out,&one,x);
	PadicClear(&one);
}
/*
 		#] PadicInv :
 		#[ PadicMulUncapped :

	Multiplies the normalized value x by the exact value y into out, which
	may be x or y, without applying caps or reducing the unit. Valuations
	add, and a finite bound of x shifts by the valuation of y, because exact
	scaling by p^w shifts the error by the same w. The unit is the integer
	product, which can exceed p^(N-v); the caller divides or reduces the
	result next, so the caps are applied once, to the final value. An exact
	zero operand gives the exact zero, which removes any uncertainty of x.

	The FORM rational extensions use this to multiply by the numerator of a
	FORM rational, or to move its denominator to the divisor.

	An unrepresentable valuation or bound emits the range diagnostic and
	terminates, the valuation being checked first.
*/
static void PadicMulUncapped(PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y)
{
	slong val, prec = 0;
	if ( PadicIsExactZero(x) || PadicUnitIsZero(y) ) {
		PadicZero(out);
		return;
	}
	PadicAddExponent(&val,PadicVal(x),PadicVal(y));
	if ( !PadicIsExact(x) ) {
		PadicAddExponent(&prec,PadicPrec(x),PadicVal(y));
	}
	fmpz_mul(PadicUnit(out),PadicUnit(x),PadicUnit(y));
	PadicVal(out) = val;
	PadicPrec(out) = prec;
	PadicExact(out) = PadicIsExact(x);
	/* A zero ball keeps v = N; a product of p-adic units stays normalized. */
	PadicReduction(out) = PadicUnitIsZero(out) ? PADIC_UNKNOWN : PADIC_NORMALIZED;
}
/*
 		#] PadicMulUncapped :
  	#] Value arithmetic :
  	#[ FORM rational extensions :
 		#[ FormRatToFmpz :

	Converts the internal FORM rational coefficient encoding (formrat/ratsize)
	to a numerator and a positive denominator in lowest terms. FORM-only
	extension: FLINT lacks a conversion from FORM's encoding.

	Maybe this should be moved to flintinterface.cc?
*/
static void FormRatToFmpz(fmpz_t resnum, fmpz_t resden, UWORD *formrat,
	WORD ratsize)
{
	WORD nnum, nden;
	UWORD *num, *den;
	int sign = 1;

	if ( ratsize < 0 ) {
		sign = -1;
		ratsize = -ratsize;
	}

	nnum = nden = (ratsize-1)/2;
	num = formrat;
	den = formrat + nnum;
	/* Remove padding */
	while ( nnum > 0 && num[nnum-1] == 0 ) {
		nnum--;
	}
	while ( nden > 0 && den[nden-1] == 0 ) {
		nden--;
	}

	if ( nnum > 0 ) {
		SetPadicInteger(resnum,num,sign*nnum);
	}
	else {
		fmpz_zero(resnum);
	}
	SetPadicInteger(resden,den,nden);

	_fmpq_canonicalise(resnum,resden);
}
/*
 		#] FormRatToFmpz :
 		#[ PadicSetFormRat :

	Splits the FORM rational formrat/nrat into exact values, because a unit
	is an integer: num gets the numerator with the rational's whole power of
	p, num = a*p^v, and den its denominator d, where p divides neither a nor
	d. The rational equals num/den; for p = 7, 5/98 = 5/(2*7^2) gives
	num = 5*7^-2 and den = 2. The caller multiplies by num and divides by
	den, so the caps apply once, to the final result. FORM-only extension:
	FLINT lacks p-adic values of rationals other than integers.

	Return value:
	- 1 with den set, when d > 1;
	- 0 when d = 1: the rational is num alone, and den is not changed.
	A zero rational gives the exact zero in num. The valuations are bounded
	by the sizes of a and d, so v is always representable.
*/
static int PadicSetFormRat(PHEAD PADIC_VALUE *num, PADIC_VALUE *den,
	UWORD *formrat, WORD nrat)
{
	slong va, vd = 0, v;
	FormRatToFmpz(pauxnum,pauxden,formrat,nrat);
	if ( fmpz_is_zero(pauxnum) ) {
		PadicZero(num);
		return(0);
	}
	va = fmpz_remove(pauxnum,pauxnum,PadicPrime);
	if ( !fmpz_is_one(pauxden) ) {
		vd = fmpz_remove(pauxden,pauxden,PadicPrime);
	}
	PadicSubExponent(&v,va,vd);
	PadicSetExactUnit(num,pauxnum,v);
	if ( fmpz_is_one(pauxden) ) {
		return(0);
	}
	PadicSetExactUnit(den,pauxden,0);
	return(1);
}
/*
 		#] PadicSetFormRat :
 		#[ PadicMulSmallRat :

	Multiplies the reduced finite p-adic value in by the FORM rational
	formrat/nrat when it is a one-word fraction a/d, writing the reduced
	product to out without converting the rational or forming a second
	p-adic value. out must be distinct from in. FORM-only extension: FLINT
	lacks multiplication by a rational scalar.

	Accepted inputs; anything else is declined:
	- in is reduced, finite and nonzero: 0 < u < M with M = p^(N-v), and p
	  does not divide u;
	- p fits one word, |nrat| == 3 (FORM pads both halves to the same
	  length, so each is one word) and d > 1;
	- p divides neither a nor d, so a/d is a p-adic unit and the product
	  keeps v and N;
	- the active caps would leave N unchanged (see PadicApplyCaps);
	- M is within the size limit (CachedPadicModulus).
	a/d need not be in lowest terms: a common factor is prime to p and
	cancels modulo M.

	Method: c = -(a*u)/M mod d makes a*u + c*M divisible by d, and
	x = (a*u + c*M)/d satisfies d*x = a*u (mod M). For p = 7, M = 49,
	a/d = 2/9 and u = 10: c = 4 and x = 216/9 = 24, and 9*24 = 20 (mod 49).
	1/M mod d is cached in the worker's PADIC_AUX for the last width and d.

	Return value:
	- 1 with out set: same v and N, finite, reduced unit;
	- 0 if declined. Nothing is changed, so the general path in
	  MulRatToPadic computes the product and raises any diagnostic.
*/
static int PadicMulSmallRat(PHEAD PADIC_VALUE *out,
	const PADIC_VALUE *in, const UWORD *formrat, WORD nrat)
{
	const slong hi = INT64_MAX;
	const slong v = PadicGetVal(in), N = PadicGetPrec(in);
	const fmpz *u = PadicGetUnit(in), *M;
	/* The product is formed in the worker's scratch integer and then moved
	   into out by PadicSetReducedUnit. */
	fmpz *x = pauxprime;
	ulong a, d, p, r, c;
	slong width;
	if ( PadicIsExact(in) || !PadicIsReduced(in) || v >= N
	 || !PadicSettings->wordprime || ( nrat != 3 && nrat != -3 ) ) {
		return(0);
	}
	a = (ulong)formrat[0];
	d = (ulong)formrat[1];
	p = (ulong)PadicSettings->wordprime;
	if ( d < 2 || a % p == 0 || d % p == 0 ) {
		return(0);
	}
	/* Where PadicSubExponent(N,v) would stop the run, decline: the general
	   path caps N first and reports its own failure. */
	if ( v < 0 && N > hi+v ) {
		return(0);
	}
	width = N-v;
	/* Decline whenever PadicApplyCaps would change N or raise its v+R
	   range error, so the result needs no capping. */
	if ( PadicSettings->has_absolute && N > PadicSettings->absolute ) {
		return(0);
	}
	if ( PadicSettings->has_relative && ( v > hi-PadicSettings->relative
	 || width > PadicSettings->relative ) ) {
		return(0);
	}
	/* If d divides u the general path cancels d and never needs M; do not
	   compute a new power for it. */
	if ( PadicAux->modulus_exponent != width && fmpz_fdiv_ui(u,d) == 0 ) {
		return(0);
	}
	M = CachedPadicModulus(BHEAD width);
	if ( !M ) {
		return(0);
	}
	if ( PadicAux->scaleexponent != width || PadicAux->scaled != d ) {
		PadicAux->scaleinv = n_invmod(fmpz_fdiv_ui(M,d),d);
		PadicAux->scaleexponent = width;
		PadicAux->scaled = d;
	}
	/* 0 < a*u < a*M and 0 <= c < d, so 0 < x < 2M when a < d. */
	fmpz_mul_ui(x,u,a);
	r = fmpz_fdiv_ui(x,d);
	c = r ? d-n_mulmod2(r,PadicAux->scaleinv,d) : 0;
	fmpz_addmul_ui(x,M,c);
	fmpz_divexact_ui(x,x,d);
	if ( a >= d ) {
		fmpz_mod(x,x,M);
	}
	else if ( fmpz_cmp(x,M) >= 0 ) {
		fmpz_sub(x,x,M);
	}
	/* x is u times a p-adic unit, so 0 < x < M and M-x is -x mod M. */
	if ( nrat < 0 ) {
		fmpz_sub(x,M,x);
	}
	PadicSetReducedUnit(out,x,v,N);
	return(1);
}
/*
 		#] PadicMulSmallRat :
  	#] FORM rational extensions :
  	#[ Context and scratch storage :
 		#[ InitPadicAux :

	Initializes one worker's scratch values and integers, modulus cache and
	the product, scaling and division caches.
	Initialize scalar fields too: scratch reuse must never inherit knowledge.
	Each value carries its own precision, and powers are allocated only when
	requested. Normalize's products start empty.
*/
static void InitPadicAux(PADIC_AUX *aux)
{
	aux->products = NULL;
	aux->nproducts = 0;
	aux->sortposition[0] = aux->sortposition[1] = 0;
	aux->mullimbs = NULL;
	aux->mulexponent = aux->scaleexponent = aux->divexponent = -1;
	aux->nmullimbs = aux->mulcapacity = 0;
	aux->mulnorm = aux->mulinv = aux->scaled = aux->scaleinv = 0;
	PadicInit(&aux->p1);
	PadicInit(&aux->p2);
	PadicInit(&aux->p3);
	fmpz_init(aux->ratnum);
	fmpz_init(aux->ratden);
	fmpz_init(aux->divunit);
	fmpz_init(aux->divinv);
	fmpz_init(aux->prime);
	fmpz_init(aux->modulus);
	aux->modulus_exponent = -1;
}
/*
 		#] InitPadicAux :
 		#[ ClearSinglePadicAux :

	Clears the FLINT objects owned by one initialized scratch record.
	The caller still owns aux and must release the record itself separately.
*/
static void ClearSinglePadicAux(PADIC_AUX *aux)
{
	LONG i;
	for ( i = 0; i < aux->nproducts; i++ ) {
		PadicClear(&aux->products[i]);
	}
	if ( aux->products ) {
		M_free(aux->products,"PADIC_AUX products");
	}
	if ( aux->mullimbs ) {
		M_free(aux->mullimbs,"PADIC_AUX mullimbs");
	}
	PadicClear(&aux->p1);
	PadicClear(&aux->p2);
	PadicClear(&aux->p3);
	fmpz_clear(aux->ratnum);
	fmpz_clear(aux->ratden);
	fmpz_clear(aux->divunit);
	fmpz_clear(aux->divinv);
	fmpz_clear(aux->prime);
	fmpz_clear(aux->modulus);
}
/*
 		#] ClearSinglePadicAux :
 		#[ AllocatePadicAux :
*/
static void AllocatePadicAux(void)
{
#ifdef WITHPTHREADS
	int id, totnum = AM.totalnumberofthreads;
	totnum += GetNumberOfSortBots(totnum - 1);
	for ( id = 0; id < totnum; id++ ) {
		PADIC_AUX *aux;
		if ( AB[id]->T.padic_aux_ ) {
			ClearSinglePadicAux((PADIC_AUX *)(AB[id]->T.padic_aux_));
			M_free(AB[id]->T.padic_aux_,"AB[id]->T.padic_aux_");
			AB[id]->T.padic_aux_ = 0;
		}
		aux = Malloc1(sizeof(PADIC_AUX),"AB[id]->T.padic_aux_");
		InitPadicAux(aux);
		AB[id]->T.padic_aux_ = (void *)aux;
	}
#else
	PADIC_AUX *aux;
	/*
		Single-thread build: AT.padic_aux_ is the only instance.
	*/
	if ( AT.padic_aux_ ) {
		ClearSinglePadicAux((PADIC_AUX *)(AT.padic_aux_));
		M_free(AT.padic_aux_,"AT.padic_aux_");
		AT.padic_aux_ = 0;
	}
	aux = Malloc1(sizeof(PADIC_AUX),"AT.padic_aux_");
	InitPadicAux(aux);
	AT.padic_aux_ = (void *)aux;
#endif
}
/*
 		#] AllocatePadicAux :
 		#[ ClearPadicAux :
*/
static void ClearPadicAux(void)
{
#ifdef WITHPTHREADS
	int id, totnum = AM.totalnumberofthreads;
	/* Startup errors can precede allocation of the thread-private structures. */
	if ( AB == NULL || AB[0] == NULL ) {
		return;
	}
	totnum += GetNumberOfSortBots(totnum - 1);
	for ( id = 0; id < totnum; id++ ) {
		if ( AB[id]->T.padic_aux_ ) {
			ClearSinglePadicAux((PADIC_AUX *)(AB[id]->T.padic_aux_));
			M_free(AB[id]->T.padic_aux_,"AB[id]->T.padic_aux_");
			AB[id]->T.padic_aux_ = 0;
		}
	}
#else
	if ( AT.padic_aux_ ) {
		ClearSinglePadicAux((PADIC_AUX *)(AT.padic_aux_));
		M_free(AT.padic_aux_,"AT.padic_aux_");
		AT.padic_aux_ = 0;
	}
#endif
}
/*
 		#] ClearPadicAux :
 		#[ StartPadicSystem :

	Validates and installs a complete p-adic context request.
	p is the prime as a decimal string; hasA and hasR enable the signed
	absolute cap and nonnegative relative cap respectively. At least one cap
	must be enabled. discard is 0 for retain mode and 1 for discard mode.
	No setting is inherited from an earlier context.

	Validation finishes before the old context is cleared. Successful setup
	allocates new worker/sortbot scratch; powers are cached privately on demand,
	so even a large numerical cap does not allocate a large power at startup.
	Invalid primes, missing caps, negative relative precision, invalid modes
	and caps outside FLINT's exponent range are diagnosed here. A rejected
	request leaves the existing context and scratch unchanged.

	Return value:
	- 0 on success,
	- 1 on an invalid prime or precision/mode configuration.
*/
int StartPadicSystem(UBYTE *p, int hasA, LONG absolute, int hasR, LONG relative, int discard)
{
	fmpz_t prime;
	PADIC_SETTINGS *settings;
	size_t words;
	int error = 0;
	if ( !hasA && !hasR ) {
		MesPrint("@At least one precision cap is required in %#StartPadic");
		return(1);
	}
	if ( hasR && relative < 0 ) {
		MesPrint("@Relative precision in %#StartPadic must be nonnegative");
		return(1);
	}
	if ( discard != 0 && discard != 1 ) {
		MesPrint("@Illegal mode in %#StartPadic");
		return(1);
	}
	if ( (hasA && (LONG)(slong)absolute != absolute) || (hasR && (LONG)(slong)relative != relative) ) {
		MesPrint("@P-adic parameter out of range in %#StartPadic");
		return(1);
	}
	fmpz_init(prime);
	if ( fmpz_set_str(prime,(char *)p,10) || fmpz_cmp_ui(prime,1) <= 0 ) {
		MesPrint("@Illegal prime number in %#StartPadic: %s",p);
		error = 1;
	}
	else if ( fmpz_is_prime(prime) != 1 ) {
		MesPrint("@The first parameter in %#StartPadic should be prime: %s",p);
		error = 1;
	}
	if ( !error ) {
		if ( PadicActive ) { // Clear the previous padic system
			ClearPadicSystem();
		}
		PadicPrecision = hasA ? absolute : 0;
		/* A prime above WORD_MAX_VALUE is also kept in packed form after the
		   settings; GetPadicInteger writes at most two words per FLINT limb.
		   Releasing the settings releases these words too. */
		words = fmpz_cmp_ui(prime,WORD_MAX_VALUE) > 0 ? 2*fmpz_size(prime) : 0;
		settings = Malloc1(sizeof(PADIC_SETTINGS)+words*sizeof(WORD),"PadicContext");
		fmpz_init_set(settings->prime,prime);
		settings->wordprime = words ? 0 : (WORD)fmpz_get_si(prime);
		settings->primewords = words ? (WORD *)(settings+1) : NULL;
		settings->nprimewords = words ? GetPadicInteger(prime,settings->primewords) : 0;
		settings->has_absolute = hasA;
		settings->absolute = absolute;
		settings->has_relative = hasR;
		settings->relative = relative;
		settings->discard = discard;
		ActivePadicContext = settings;
		AllocatePadicAux();
		PadicActive = 1;
	}
	fmpz_clear(prime);
	return(error);
}
/*
 		#] StartPadicSystem :
 		#[ SetPadicMode :

	Changes only the active context's retention mode between modules.
	discard is 0 to retain finite zero balls and 1 to remove them. The prime,
	caps, context identity and worker scratch remain unchanged. The caller
	reports errors; this helper neither restarts nor scans stored expressions.

	Return value:
	- 0 on success,
	- 1 when no p-adic context is active,
	- 2 for a mode other than 0 or 1.
*/
int SetPadicMode(int discard)
{
	if ( !PadicActive ) {
		return(1);
	}
	if ( discard != 0 && discard != 1 ) {
		return(2);
	}
	PadicSettings->discard = discard;
	return(0);
}
/*
 		#] SetPadicMode :
 		#[ ClearPadicSystem :

	Releases all runtime state associated with p-adic arithmetic, including:
	- per-thread aux buffers,
	- the active prime,
	- cached print buffer AO.padicspace.
*/
void ClearPadicSystem(void)
{
	ClearPadicAux();
	if ( PadicActive ) {
		fmpz_clear(PadicPrime);
	}
	if ( ActivePadicContext ) {
		M_free(ActivePadicContext,"PadicContext");
		ActivePadicContext = 0;
	}
	PadicActive = 0;
	PadicPrecision = 0;
	if ( AO.padicspace ) {
		M_free(AO.padicspace,"padicspace");
		AO.padicspace = 0;
	}
	AO.padicsize = 0;
	AO.padicncoeffs = 0;
}
/*
 		#] ClearPadicSystem :
 		#[ PadicProduct :

	Returns Normalize's running-product slot for the current nesting depth
	AT.NormDepth (at least 1 inside Normalize). One slot per depth means a
	nested Normalize between two factors cannot overwrite an outer product.
	Like p1-p3, a slot persists between terms; every product starts by
	unpacking its first factor. The worker's array grows when a deeper level
	is first used. Existing slots move with the array: an fmpz
	is one word that refers to any GMP storage it owns, so moving it is safe
	(PadicInit allows a bytewise move of an initialized value).
	New slots are initialized like the other scratch values, by PadicInit.
*/
static PADIC_VALUE *PadicProduct(PHEAD0)
{
	PADIC_AUX *aux = PadicAux;
	if ( AT.NormDepth > aux->nproducts ) {
		LONG i, n = AT.NormDepth;
		PADIC_VALUE *products = Malloc1(n*sizeof(PADIC_VALUE),"PADIC_AUX products");
		if ( aux->nproducts > 0 ) {
			memcpy(products,aux->products,(size_t)aux->nproducts*sizeof(PADIC_VALUE));
			M_free(aux->products,"PADIC_AUX products");
		}
		for ( i = aux->nproducts; i < n; i++ ) {
			PadicInit(&products[i]);
		}
		aux->products = products;
		aux->nproducts = n;
	}
	return(&aux->products[AT.NormDepth-1]);
}
/*
 		#] PadicProduct :
  	#] Context and scratch storage :
  	#[ Packed format :
 		#[ Explanations :

	p-adic coefficients are stored in a special function padic_ whose 
	arguments contain the relevant p-adic information from the FLINT library:
	    padic_(p, v, N, u)
	where
	- p is the prime,
	- v is the p-adic valuation,
	- N is the precision stored with this coefficient,
	- u is the FLINT unit.

	The prime p must match the active p-adic context configured through
	#StartPadic / #EndPadic. Both p and u are stored as FORM integers with
	denominator 1 on input. Inactive normalization preserves the unit encoding.
	Active arithmetic packs every unit in a LIMBS object, wrapped in a
	one-term argument with coefficient 1/1. The first payload limb stores
	p-adic sign and knowledge; remaining limbs are the unsigned magnitude,
	least significant first. Zero has one nonnegative zero limb. Recognition
	and FromPadic do not require an active context.

 		#] Explanations :
 		#[ GetPadicInteger :

	Converts a FLINT integer to the internal FORM integer encoding.
	On the supported limb layout, copy positive integers directly from a
	read-only GMP view. An integer stored inline by FLINT is written directly,
	reproducing the shared conversion's words, signed count and its
	replacement of a negative input by its absolute value. Other integers and
	layouts use the shared conversion.
*/
static WORD GetPadicInteger(fmpz_t in, WORD *out)
{
#if defined(COEFF_IS_MPZ) && !defined(WINDOWS)
	if ( !COEFF_IS_MPZ(*in) ) {
		ulong u = *in < 0 ? (ulong)0-(ulong)*in : (ulong)*in;
		WORD count = 0;
		if ( u ) {
			out[count++] = (WORD)(UWORD)u;
			if ( u >> BITSINWORD ) {
				out[count++] = (WORD)(UWORD)(u >> BITSINWORD);
			}
		}
		if ( *in < 0 ) {
			fmpz_neg(in,in);
			count = -count;
		}
		return(count);
	}
#endif
#if GMP_NUMB_BITS == 64 && GMP_NAIL_BITS == 0 && defined(mpz_limbs_read)
	slong n = fmpz_size(in), i;
	if ( n > 2 && fmpz_sgn(in) > 0 ) {
		mpz_t view;
		mp_srcptr limbs;
		WORD count = (WORD)(2*n);
		flint_mpz_init_set_readonly(view,in);
		limbs = mpz_limbs_read(view);
		for ( i = 0; i < n; i++ ) {
			out[2*i] = (WORD)(UWORD)limbs[i];
			out[2*i+1] = (WORD)(UWORD)(limbs[i] >> BITSINWORD);
		}
		flint_mpz_clear_readonly(view);
		if ( out[count-1] == 0 ) {
			count--;
		}
		return(count);
	}
#endif
	return(flint_fmpz_get_form(in,out));
}
/*
 		#] GetPadicInteger :
 		#[ SetPadicInteger :

	Converts the internal FORM integer encoding to a FLINT integer.
	At most two FORM words fit one FLINT limb and are set directly. On the
	supported limb layout, combine at most 256 FORM words in a fixed
	128-limb (1 KiB) buffer. Other GMP layouts and sizes use the shared conversion.
*/
static void SetPadicInteger(fmpz_t out, UWORD *in, WORD count)
{
	LONG n = count;
	if ( n < 0 ) {
		n = -n;
	}
	if ( n <= 2 ) {
		ulong u = n == 0 ? 0 : (ulong)in[0];
		if ( n == 2 ) {
			u |= (ulong)in[1] << BITSINWORD;
		}
		if ( count < 0 ) {
			fmpz_neg_ui(out,u);
		}
		else {
			fmpz_set_ui(out,u);
		}
		return;
	}
#if GMP_NUMB_BITS == 64 && GMP_NAIL_BITS == 0
	if ( n > 4 && n <= 256 ) {
		ulong limbs[128];
		LONG i;
		while ( n > 0 && in[n-1] == 0 ) {
			n--;
		}
		if ( n > 4 ) {
			for ( i = 0; i < (n+1)/2; i++ ) {
				limbs[i] = (ulong)in[2*i];
				if ( 2*i+1 < n ) {
					limbs[i] |= (ulong)in[2*i+1] << BITSINWORD;
				}
			}
			fmpz_set_ui_array(out,limbs,(slong)((n+1)/2));
			if ( count < 0 ) {
				fmpz_neg(out,out);
			}
			return;
		}
	}
#endif
	flint_fmpz_set_form(out,in,count);
}
/*
 		#] SetPadicInteger :
 		#[ TestLimbTerm :
	Validate only an opaque one-object term and its unit coefficient.
	Payload words have no generic numeric, sign or reduction interpretation.
*/
int TestLimbTerm(const WORD *term)
{
	if ( term[0] < LIMBHEAD+5 || term[1] != LIMBS ) {
		return(0);
	}
	if ( term[2] != term[0]-4 ) {
		return(0);
	}
	return(term[term[0]-3] == 1 && term[term[0]-2] == 1
		&& term[term[0]-1] == 3);
}
/*
 		#] TestLimbTerm :
 		#[ PadicLimbCapacity :
	Return the object capacity for at most count p-adic magnitude limbs.
	The caller supplies a nonnegative count bounded so the overhead fits LONG.
*/
LONG PadicLimbCapacity(LONG count)
{
	return(count+PADICLIMBHEAD);
}
/*
 		#] PadicLimbCapacity :
 		#[ ExpandPadicArgument :
	Write a validated p-adic LIMBS argument as an ordinary integer.
	With out NULL, return the required output length without writing. Otherwise
	callers must provide that space and ensure the length fits in WORD.
*/
int ExpandPadicArgument(WORD *out, const WORD *arg)
{
	const WORD *limbs = arg+ARGHEAD+1+PADICLIMBHEAD;
	WORD control = arg[ARGHEAD+1+LIMBHEAD];
	LONG n = arg[ARGHEAD+2]-PADICLIMBHEAD, size = ARGHEAD+2*n+2, i;
	/* Export canonical short arguments too, so ordinary literal matching
	   immediately sees small/zero units in its usual numeric representation. */
	if ( n == 1 && (UWORD)limbs[0] <= (UWORD)WORD_MAX_VALUE+(control & PADIC_NEGATIVE) ) {
		if ( out ) {
			out[0] = -SNUMBER;
			out[1] = control & PADIC_NEGATIVE ? UWordToWord((UWORD)0-(UWORD)limbs[0]) : limbs[0];
		}
		return(2);
	}
	if ( !out ) {
		return((int)size);
	}
	*out++ = (WORD)size;
	*out++ = 0;
	FILLARG(out);
	*out++ = (WORD)(2*n+2);
	i = n;
	NCOPY(out,limbs,i);
	*out++ = 1;
	for ( i = 1; i < n; i++ ) {
		*out++ = 0;
	}
	*out = (WORD)(control & PADIC_NEGATIVE ? -(2*n+1) : 2*n+1);
	return((int)size);
}
/*
 		#] ExpandPadicArgument :
 		#[ TestNativePadicShape :

	Checks the common padic_(p,v,N,u) encoding with WORD-sized p, v and N.
	The unit may be a small number or a compact limb term. Return 1 for a
	valid shape, otherwise 0 so TestPadic performs its general checks.
	This checks the encoding only; it does not certify a reduced unit.
*/
static int TestNativePadicShape(const WORD *fun)
{
	const WORD *arg;
	WORD length = fun[1];
	if ( length < FUNHEAD+8 ) {
		return(0);
	}
	arg = fun+FUNHEAD;
	if ( arg[0] != -SNUMBER || arg[1] <= 1
	 || arg[2] != -SNUMBER || arg[4] != -SNUMBER ) {
		return(0);
	}
	arg += 6;
	if ( arg[0] == -SNUMBER ) {
		return(length == FUNHEAD+8);
	}
	if ( length < FUNHEAD+6+ARGHEAD+PADICLIMBHEAD+5
	 || arg[0] != length-FUNHEAD-6
	 || arg[ARGHEAD] != arg[0]-ARGHEAD ) {
		return(0);
	}
	return(TestLimbTerm(arg+ARGHEAD));
}
/*
 		#] TestNativePadicShape :
 		#[ TestPadic :

	Checks whether fun has the shape of a legal padic_ with its arguments:
	- padic_(p,v,u) stores an exact value,
	- padic_(p,v,N,u) stores a finite value.
	p must be an integer greater than 1, v and N must fit the signed LONG
	range, and u must be an integer or a valid compact limb argument. This checks
	shape only: primality, the active prime and unit reduction are separate.
	Native reduction flags are trusted facts from the p-adic producers.
	Malformed shapes can therefore continue through ordinary function handling.

	Return value:
	- 1 if fun is a syntactically valid padic_ function,
	- 0 otherwise.
*/
int TestPadic(WORD *fun)
{
	WORD *f, *fstop;
	WORD nargs, nnum, i;
	ULONG x;
	if ( TestNativePadicShape(fun) ) {
		return(1);
	}
	f = fun + FUNHEAD;
	fstop = fun + fun[1];
	nargs = 0;
	while ( f < fstop ) {
		nargs++;
		NEXTARG(f);
	}
	if ( (nargs != 3 && nargs != 4) || f != fstop ) {
		return(0);
	}

	f = fun + FUNHEAD;
	/* p: integer greater than 1. Matching the active prime is checked separately. */
	if ( *f == -SNUMBER ) {
		if ( f[1] <= 1 ) {
			return(0);
		}
		f += 2;
	}
	else {
		if ( *f < ARGHEAD+4 || f[*f-1] <= 0 ) {
			return(0);
		}
		nnum = (WORD)((f[*f-1]-1)/2);
		if ( nnum <= 0 ) {
			return(0);
		}
		if ( *f != ARGHEAD + 2*nnum + 2 ) {
			return(0);
		}
		if ( f[ARGHEAD] != 2*nnum + 2 ) {
			return(0);
		}
		if ( f[ARGHEAD+nnum+1] != 1 ) {
			return(0);
		}
		for ( i = 1; i < nnum; i++ ) {
			if ( f[ARGHEAD+nnum+1+i] != 0 ) {
				return(0);
			}
		}
		if ( (UWORD)f[ARGHEAD+1] <= 1 ) {
			for ( i = 1; i < nnum; i++ ) {
				if ( f[ARGHEAD+1+i] != 0 ) {
					break;
				}
			}
			if ( i == nnum ) {
				return(0);
			}
		}
		f += *f;
	}
	/* v: signed LONG argument */
	if ( *f == -SNUMBER ) {
		f += 2;
	}
	else {
		if ( *f != ARGHEAD+6 ) {
			return(0);
		}
		if ( ABS(f[ARGHEAD+5]) != 5 ) {
			return(0);
		}
		if ( f[ARGHEAD+3] != 1 ) {
			return(0);
		}
		if ( f[ARGHEAD+4] != 0 ) {
			return(0);
		}
		x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
		if ( x > (ULONG)LONG_MAX_VALUE+(f[ARGHEAD+5] < 0) ) {
			return(0);
		}
		f += *f;
	}
	if ( nargs == 4 ) {
		/* N: signed LONG argument.  FLINT supports absolute precision at,
		   above, and below O(p^0). */
		if ( *f == -SNUMBER ) {
			f += 2;
		}
		else {
			if ( *f != ARGHEAD+6 ) {
				return(0);
			}
			if ( ABS(f[ARGHEAD+5]) != 5 ) {
				return(0);
			}
			if ( f[ARGHEAD+3] != 1 ) {
				return(0);
			}
			if ( f[ARGHEAD+4] != 0 ) {
				return(0);
			}
			x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
			if ( x > (ULONG)LONG_MAX_VALUE+(f[ARGHEAD+5] < 0) ) {
				return(0);
			}
			f += *f;
		}
	}

	/* u: FORM integer or private wrapped limb-list. */
	if ( *f == -SNUMBER ) {
		f += 2;
	}
	else if ( *f >= ARGHEAD+PADICLIMBHEAD+5 && f[ARGHEAD] == *f-ARGHEAD
	 && TestLimbTerm(f+ARGHEAD) ) {
		return(1);
	}
	else {
		nnum = (WORD)((ABS(fstop[-1])-1)/2);
		if ( nnum <= 0 ) {
			return(0);
		}
		if ( *f != ARGHEAD + 2*nnum + 2 ) {
			return(0);
		}
		if ( f[ARGHEAD] != 2*nnum + 2 ) {
			return(0);
		}
		/* Denominator must be exactly 1. */
		f += ARGHEAD + nnum + 1;
		if ( f[0] != 1 ) {
			return(0);
		}
		for ( i = 1; i < nnum; i++ ) {
			if ( f[i] != 0 ) {
				return(0);
			}
		}
	}
	return(1);
}
/*
 		#] TestPadic :
 		#[ CheckPadicPrime :

	Checks the prime of a structurally valid padic_ against the active context.
	A mismatch is fatal. With no active context there is nothing to compare.
	A short prime is compared with the word-size active prime, a long prime
	word by word with the context's packed prime (PADIC_SETTINGS). .
*/
void CheckPadicPrime(WORD *fun)
{
	WORD *f = fun + FUNHEAD;
	int matches;

	if ( !PadicActive ) {
		return;
	}
	if ( *f == -SNUMBER ) {
		matches = f[1] == PadicSettings->wordprime;
	}
	else {
		WORD nnum = (WORD)((f[*f-1]-1)/2);
		matches = nnum == PadicSettings->nprimewords
		 && memcmp(f+ARGHEAD+1,PadicSettings->primewords,(size_t)nnum*sizeof(WORD)) == 0;
	}
	if ( !matches ) {
		MLOCK(ErrorMessageLock);
		MesPrint("Prime in padic_ does not match the active p-adic prime.");
		MUNLOCK(ErrorMessageLock);
		Terminate(-1);
	}
}
/*
 		#] CheckPadicPrime :
 		#[ UnpackPadic :

	Reads the stored fields of a validated padic_ function into scratch value out:
	- padic_(p,v,u) represents the exact value u*p^v,
	- padic_(p,v,N,u) represents u*p^v + O(p^N).
	The argument count determines exactness; N is unused for an exact value.
	The integer unit u may use a small argument, an ordinary integer argument
	or the compact limb format written by PackPadic.

	fun must have passed TestPadic or have been produced by PackPadic, and
	out->unit must be initialized. The prime is checked against the active
	context before any fields are copied; a mismatch terminates the run.
	With no active context there is no prime check. The unit, valuation and
	precision are copied unchanged. Callers reduce the decoded value with
	PadicReduce.
*/
static void UnpackPadic(PADIC_VALUE *out, WORD *fun)
{
	CheckPadicPrime(fun);
	UnpackCheckedPadic(out,fun);
}
/*
 		#] UnpackPadic :
 		#[ UnpackCheckedPadic :

	UnpackPadic without the prime check, for a function whose recognition and
	prime check the caller has already done, or that PackPadic wrote with the
	active prime. The finite layout with short p, v and N (see
	TestNativePadicShape) is read directly; other layouts are walked argument
	by argument. Fields, unit and the reduction state of a packed unit are
	set through the value interface.
*/
static void UnpackCheckedPadic(PADIC_VALUE *out, WORD *fun)
{
	WORD *f, *arg;
	ULONG x;
	slong v, N;
	int nargs = 0, exact;

	/* A valid padic_ whose first three arguments are short and that has words
	   after them has four arguments: the finite layout, with u after N. */
	f = fun + FUNHEAD;
	if ( fun[1] > FUNHEAD+6 && f[0] == -SNUMBER && f[2] == -SNUMBER
	 && f[4] == -SNUMBER ) {
		f += 6;
		PadicSetStoredFields(out,(slong)f[-3],(slong)f[-1],0);
		goto DecodeUnit;
	}
	/* f now advances through v, optional N, u. */
	NEXTARG(f);

	/* Argument lengths vary, so walk them to distinguish the two valid forms. */
	arg = fun+FUNHEAD;
	while ( arg < fun+fun[1] ) {
		nargs++;
		NEXTARG(arg);
	}
	exact = nargs == 3;

	/* Decode v */
	if ( *f == -SNUMBER ) {
		v = (slong)f[1];
		f += 2;
	}
	else {
		x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
		v = (slong)((f[ARGHEAD+5] < 0) ? ULongToLong(-x) : ULongToLong(x));
		f += *f;
	}

	/* Only the finite form stores N; exact values leave it at an unused zero. */
	N = 0;
	if ( !exact ) {

		if ( *f == -SNUMBER ) {
			N = (slong)f[1];
			f += 2;
		}
		else {
			x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
			N = (slong)((f[ARGHEAD+5] < 0) ? ULongToLong(-x) : ULongToLong(x));
			f += *f;
		}

	}
	/* Ordinary numbers/text cannot assert facts: the state is unknown. */
	PadicSetStoredFields(out,v,N,exact);

	/* Decode the integer unit; only a packed unit carries reduction facts. */
DecodeUnit:
	if ( *f == -SNUMBER ) {
		PadicSetUnitSi(out,(slong)(f[1]));
	}
	/* An ordinary integer's term consists only of its coefficient. */
	else if ( f[ARGHEAD] == ABS(f[*f-1])+1 ) {
		WORD size = f[*f-1], nnum = (WORD)((ABS(size)-1)/2);
		while ( nnum && f[ARGHEAD+nnum] == 0 ) {
			nnum--;
		}
		PadicSetUnitWords(out,(UWORD *)(f+ARGHEAD+1),(size < 0) ? -nnum : nnum);
	}
	else {
		WORD control = f[ARGHEAD+1+LIMBHEAD];
		WORD count = f[ARGHEAD+2]-PADICLIMBHEAD;
		if ( count == 1 && f[ARGHEAD+1+PADICLIMBHEAD] == 0 ) {
			PadicSetUnitSi(out,0);
		}
		else {
			PadicSetUnitWords(out,(UWORD *)(f+ARGHEAD+1+PADICLIMBHEAD),
				control & PADIC_NEGATIVE ? -count : count);
		}
		PadicStateFromControl(out,control);
	}
}
/*
 		#] UnpackCheckedPadic :
 		#[ PadicPackedSize :

	Computes the complete padic_ function length in FORM words before
	exporting limbs.
	in must have an integer unit. Exact values use three arguments and may
	have a signed unit; finite values use four arguments and a reduced unit.
	A finite zero has v=N and u=0. Exact zero is removed by the caller.
	The check reserves the surrounding term length and rational coefficient.

	Return value:
	- the packed function length when it fits WORD and MaxTermSize,
	- PADIC_SIZE otherwise.
*/
static int PadicPackedSize(const PADIC_VALUE *in)
{
	ulong words = FUNHEAD, limbs;
	int i;
	if ( PadicSettings->wordprime ) {
		words += 2;
	}
	else {
		words += ARGHEAD+2*PadicSettings->nprimewords+2;
	}
	for ( i = 0; i < (PadicIsExact(in) ? 1 : 2); i++ ) {
		slong value = i == 0 ? PadicGetVal(in) : PadicGetPrec(in);
		words += value >= WORD_MIN_VALUE && value <= WORD_MAX_VALUE ? 2 : ARGHEAD+6;
	}
	limbs = (fmpz_bits(PadicGetUnit(in))+BITSINWORD-1)/BITSINWORD;
	words += ARGHEAD+1+PADICLIMBHEAD+(limbs ? limbs : 1)+3;
	if ( words > WORD_MAX_VALUE || words+4 > (ulong)(AM.MaxTer/(LONG)sizeof(WORD)) ) {
		return(PADIC_SIZE);
	}
	return((int)words);
}
/*
 		#] PadicPackedSize :
 		#[ PackPadic :

	Writes a fully reduced padic value into fun using the active prime:
	- exact: padic_(p,v,u),
	- finite: padic_(p,v,N,u), including padic_(p,N,N,0) for a zero ball.
	The unit must be integral. Small prime/exponent fields use short arguments;
	every unit uses a control limb and at least one magnitude limb.
	The caller must provide enough output space.
	PadicPackedSize checks the full padic_ function before any limbs are written.
*/
static void PackPadic(WORD *fun, PADIC_VALUE *in)
{
	WORD *t;
	LONG v, N;
	ULONG x;
	WORD *arg;
	WORD nnum, nabs, i, p = PadicSettings->wordprime;

	if ( PadicPackedSize(in) < 0 ) {
		PadicError(PADIC_SIZE);
	}
	v = (LONG)PadicGetVal(in);
	N = (LONG)PadicGetPrec(in);

	t = fun;
	*t++ = PADICFUN;
	t++; // fun[1] (function length) is filled at the end.
	FILLFUN(t);

	if ( p ) {
		*t++ = -SNUMBER;
		*t++ = p;
	}
	else {
		WORD *w = PadicSettings->primewords;
		arg = t + ARGHEAD + 1;
		nnum = i = PadicSettings->nprimewords;
		NCOPY(arg,w,i);
		*arg++ = 1;
		for ( i = 1; i < nnum; i++ ) {
			*arg++ = 0;
		}
		*arg++ = 2*nnum+1;
		*t++ = ARGHEAD + 2*nnum + 2;
		*t++ = 0;
		FILLARG(t);
		*t++ = 2*nnum + 2;
		t = arg;
	}

	/*
		Pack valuation v and, for finite values only, precision N:
		compact -SNUMBER when it fits in WORD, otherwise as a two-word
		long integer argument.
	*/
	for ( i = 0; i < (PadicIsExact(in) ? 1 : 2); i++ ) {
		LONG value = i == 0 ? v : N;
		if ( value >= WORD_MIN_VALUE && value <= WORD_MAX_VALUE ) {
			*t++ = -SNUMBER;
			*t++ = (WORD)value;
		}
		else {
			x = LongAbs(value);
			*t++ = ARGHEAD + 6;
			*t++ = 0;
			FILLARG(t);
			*t++ = 6;
			*t++ = (WORD)(UWORD)x;
			*t++ = (WORD)(UWORD)(x >> BITSINWORD);
			*t++ = 1;
			*t++ = 0;
			*t++ = value < 0 ? -5 : 5;
		}
	}
	{
		/* Pack the unit */
		arg = t + ARGHEAD + 1 + PADICLIMBHEAD;
		/* The shared integer extractor requires a nonzero magnitude. */
		nnum = PadicUnitIsZero(in) ? 0 : PadicGetUnitWords(in,arg);
		nabs = ABS(nnum);
		if ( nabs == 0 ) {
			nabs = 1;
			arg[0] = 0;
		}
		t[0] = ARGHEAD + 1 + PADICLIMBHEAD + nabs + 3;
		for ( i = 1; i < ARGHEAD; i++ ) {
			t[i] = 0;
		}
		t[ARGHEAD] = t[0] - ARGHEAD;
		t[ARGHEAD+1] = LIMBS;
		t[ARGHEAD+2] = PADICLIMBHEAD + nabs;
		t[ARGHEAD+1+LIMBHEAD] = PadicStateToControl(in) | (nnum < 0 ? PADIC_NEGATIVE : 0);
		t += *t;
		t[-3] = 1;
		t[-2] = 1;
		t[-1] = 3;
	}
	fun[1] = (WORD)(t - fun);
}
/*
 		#] PackPadic :
 		#[ PadicResult :

	Packs a successful arithmetic result or removes its term when appropriate.
	Exact zero is removed in either mode and a finite zero ball is removed
	only in discard mode. All other results are packed into
	out, so a retained zero ball returns success rather than term removal.
	PackPadic handles any packing failure with the fatal size diagnostic.

	Return value:
	- 0 with a packed padic_ function in out,
	- 1 when the result removes the term.
	Fatal failures terminate the run.
*/
static int PadicResult(WORD *out, PADIC_VALUE *value)
{
	// A retained ball must reach the sorter as a padic_ function, not a removed term.
	if ( PadicIsExactZero(value)
	 || (PadicSettings->discard && PadicIsZeroBall(value)) ) {
		return(1);
	}
	PackPadic(out,value);
	return(0);
}
/*
 		#] PadicResult :
 		#[ IsReducedPadic :

	Reads full reduction from a validated padic_ without proving it again.
	Returns the unit argument and the function's argument count for zero
	policy and copying. Ordinary numeric units carry no reduction assertion.
	fun must have passed TestPadic or have been produced by PackPadic.
	The native finite layout needs no argument walk.
*/
static int IsReducedPadic(const WORD *fun, const WORD **unit, int *nargs)
{
	const WORD *arg = fun+FUNHEAD, *stop = fun+fun[1];
	/* Short p, v and N followed by more words: the four-argument finite
	   layout, as in UnpackCheckedPadic. */
	if ( fun[1] > FUNHEAD+6 && arg[0] == -SNUMBER && arg[2] == -SNUMBER
	 && arg[4] == -SNUMBER ) {
		*unit = arg+6;
		*nargs = 4;
	}
	else {
		*nargs = 0;
		do {
			*unit = arg;
			(*nargs)++;
			NEXTARG(arg);
		} while ( arg < stop );
	}
	arg = *unit;
	if ( arg[0] < 0 || arg[ARGHEAD] == ABS(arg[arg[0]-1])+1 ) {
		return(0);
	}
	return((arg[ARGHEAD+1+LIMBHEAD] & PADIC_STATE_MASK) == PADIC_REDUCED);
}
/*
 		#] IsReducedPadic :
 		#[ UnitIsZeroPadic :

	Tests the validated native unit argument returned by IsReducedPadic.
	A zero magnitude has exactly one zero limb.
*/
static int UnitIsZeroPadic(const WORD *unit)
{
	return(unit[ARGHEAD+2] == PADICLIMBHEAD+1
	 && unit[ARGHEAD+1+PADICLIMBHEAD] == 0);
}
/*
 		#] UnitIsZeroPadic :
 		#[ ConvertPadicLimbs32 :
*/
int ConvertPadicLimbs32(int32_t *out, LONG capacity, const int32_t *in,
	int sourcebits, int targetbits)
{
	LONG n, count, size, i;
	uint32_t high;
	if ( (sourcebits != 16 && sourcebits != 32)
	 || (targetbits != 16 && targetbits != 32) || in[0] != LIMBS
	 || in[1] < PADICLIMBHEAD+1 ) {
		return(-1);
	}
	/* This facade converts p-adic payloads, not arbitrary future LIMBS users. */
	if ( (uint32_t)in[LIMBHEAD] & ~(PADIC_NEGATIVE|PADIC_STATE_MASK)
	 || (in[LIMBHEAD] & PADIC_STATE_MASK) == PADIC_STATE_MASK ) {
		return(-1);
	}
	n = (LONG)in[1]-PADICLIMBHEAD;
	if ( in[1] < PADICLIMBHEAD+1
	 || in[1] > (sourcebits == 16 ? INT16_MAX : INT32_MAX) ) {
		return(-1);
	}
	if ( sourcebits > targetbits && n > (INT16_MAX-PADICLIMBHEAD+1)/2 ) {
		return(-2);
	}
	high = (uint32_t)in[PADICLIMBHEAD+n-1];
	if ( sourcebits == 16 ) {
		high &= 0xffffU;
	}
	if ( high == 0 && (n != 1 || (in[LIMBHEAD] & PADIC_NEGATIVE)) ) {
		return(-1);
	}
	count = n;
	if ( sourcebits < targetbits ) {
		count = (n+1)/2;
	}
	else if ( sourcebits > targetbits ) {
		count = 2*n-(high <= 0xffffU);
	}
	size = PADICLIMBHEAD+count;
	if ( size > capacity || size > (targetbits == 16 ? INT16_MAX : INT32_MAX) ) {
		return(-2);
	}
	if ( out ) {
		out[0] = LIMBS;
		out[1] = (int32_t)size;
		out[LIMBHEAD] = in[LIMBHEAD]; /* Never rechunk control into magnitude. */
		for ( i = 0; i < count; i++ ) {
			uint32_t limb;
			if ( sourcebits < targetbits ) {
				limb = (uint32_t)in[PADICLIMBHEAD+2*i] & 0xffffU;
				if ( 2*i+1 < n ) {
					limb |= ((uint32_t)in[PADICLIMBHEAD+2*i+1] & 0xffffU) << 16;
				}
			}
			else if ( sourcebits > targetbits ) {
				limb = ((uint32_t)in[PADICLIMBHEAD+i/2] >> (16*(i%2))) & 0xffffU;
			}
			else {
				limb = (uint32_t)in[PADICLIMBHEAD+i];
			}
			out[PADICLIMBHEAD+i] = (int32_t)limb;
		}
	}
	return((int)size);
}
/*
 		#] ConvertPadicLimbs32 :
  	#] Packed format :
  	#[ Packed operations :
 		#[ ReducePadic :

	Reduces one validated padic_ function and packs the result into out.
	Stored precision and exactness are preserved. The active mode determines
	whether a finite zero ball is removed. The context must be active.
	Normalize, the only caller, has already recognized fun and checked its
	prime, so neither is repeated here.

	Return value:
	- 0 with a packed result in out,
	- 1 if the term is removed.
	Reduction and packing failures terminate through PadicError.
*/
int ReducePadic(PHEAD WORD *out, WORD *fun)
{
	const WORD *unit;
	int nargs;
	if ( IsReducedPadic(fun,&unit,&nargs) ) {
		if ( UnitIsZeroPadic(unit)
		 && (nargs == 3 || PadicSettings->discard) ) {
			return(1);
		}
		/* Normalize may reuse the input's type word; retain its flags. */
		memmove(out,fun,(size_t)fun[1]*sizeof(WORD));
		out[0] = PADICFUN;
		return(0);
	}
	UnpackCheckedPadic(paux1,fun);
	PadicReduce(BHEAD paux1,0);
	return(PadicResult(out,paux1));
}
/*
 		#] ReducePadic :
 		#[ AddRatToPadic :

	Adds the ordinary FORM rational in formrat to the padic_ function infun.
	nrat is the signed length of the FORM coefficient encoding.
	The rational stays exact in scratch through addition: for q = a/d with
	d > 1 (PadicSetFormRat) the sum is (x*d+a)/d. Multiplying x by the
	p-adic unit d changes neither its valuation nor its bound, so the caps
	of the sum are those of the quotient and dividing by d leaves them
	unchanged. The finite bound of the input padic_ function still limits
	the result; addition cannot recover lost digits.
	The context must be active and input padic_ functions must be valid.
	New results use the active caps and mode.

	Return value:
	- 0 with a packed exact, finite nonzero or retained zero-ball result,
	- 1 if exact zero or a discarded finite zero removes the term.
	Reduction, arithmetic and packing failures terminate through PadicError.
*/
static int AddRatToPadic(PHEAD WORD *outfun, WORD *infun, UWORD *formrat, WORD nrat)
{
	UnpackPadic(paux1,infun);
	PadicReduce(BHEAD paux1,0);
	if ( PadicSetFormRat(BHEAD paux2,paux3,formrat,nrat) ) {
		PadicMulUncapped(paux1,paux1,paux3);
		PadicAdd(BHEAD paux1,paux1,paux2);
		PadicDiv(BHEAD paux2,paux1,paux3);
		return(PadicResult(outfun,paux2));
	}
	PadicAdd(BHEAD paux3,paux1,paux2);
	return(PadicResult(outfun,paux3));
}
/*
 		#] AddRatToPadic :
 		#[ MulRatToPadic :

	Multiplies the padic_ function infun by the ordinary FORM rational in formrat.
	nrat is the signed length of the FORM coefficient encoding.
	Normalize uses this for a term with both coefficient forms. The rational
	stays exact through reduction; its valuation shifts the input error bound.
	A one-word integer c (|nrat| == 3 and denominator 1) needs no rational:
	PadicNeg negates for c = -1 and PadicMulSi scales by any other c. A
	one-word fraction takes PadicMulSmallRat. Any other rational q = a/d,
	including a longer integer, multiplies by a without caps and then
	divides by d (PadicSetFormRat).
	The context must be active. infun must be recognized with its prime
	checked, or NULL for Normalize's running product (MulPadicProduct).
	New results use the active caps and mode.

	Return value:
	- 0 with a packed exact, finite nonzero or retained zero-ball result,
	- 1 if exact zero or a discarded finite zero removes the term.
	Reduction, arithmetic and packing failures terminate through PadicError.
*/
int MulRatToPadic(PHEAD WORD *outfun, WORD *infun, UWORD *formrat, WORD nrat)
{
	PADIC_VALUE *in;
	/* Normalize passes either a recognized, prime-checked factor or NULL
	   for its running product (MulPadicProduct), which is already unpacked. */
	if ( infun ) {
		in = paux1;
		UnpackCheckedPadic(in,infun);
	}
	else {
		in = PadicProduct(BHEAD0);
	}
	PadicReduce(BHEAD in,0);
	/* FORM stores the integer c as formrat[0] over formrat[1] = 1. */
	if ( ( nrat == 3 || nrat == -3 ) && formrat[1] == 1 ) {
		if ( nrat < 0 && formrat[0] == 1 ) {
			PadicNeg(BHEAD paux3,in);
		}
		else {
			PadicMulSi(BHEAD paux3,in,nrat < 0 ? -(slong)formrat[0] : (slong)formrat[0]);
		}
		return(PadicResult(outfun,paux3));
	}
	/* The fused path reads formrat itself; convert only when it declines. */
	if ( PadicMulSmallRat(BHEAD paux3,in,formrat,nrat) ) {
		return(PadicResult(outfun,paux3));
	}
	if ( PadicSetFormRat(BHEAD paux2,paux3,formrat,nrat) ) {
		PadicMulUncapped(paux2,in,paux2);
		PadicDiv(BHEAD paux1,paux2,paux3);
		return(PadicResult(outfun,paux1));
	}
	PadicMulUncapped(paux3,in,paux2);
	PadicReduce(BHEAD paux3,1);
	return(PadicResult(outfun,paux3));
}
/*
 		#] MulRatToPadic :
 		#[ AddPadic :

	Adds padic_ functions in1 and in2 and writes the result into outfun.
	Finite operands limit the sum to their smaller precision. Exact operands
	can cancel exactly; matching finite residues leave a zero ball.
	The context must be active and input padic_ functions must be valid.
	New results use the active caps and mode.

	Return value:
	- 0 with a packed exact, finite nonzero or retained zero-ball result,
	- 1 if exact zero or a discarded finite zero removes the term.
	Reduction, arithmetic and packing failures terminate through PadicError.
*/
static int AddPadic(PHEAD WORD *outfun, WORD *in1, WORD *in2)
{
	UnpackPadic(paux1,in1);
	PadicReduce(BHEAD paux1,0);
	UnpackPadic(paux2,in2);
	PadicReduce(BHEAD paux2,0);
	PadicAdd(BHEAD paux3,paux1,paux2);
	return(PadicResult(outfun,paux3));
}
/*
 		#] AddPadic :
 		#[ MulPadic :

	Multiplies padic_ functions in1 and in2 and writes the result into outfun.
	Each finite error bound shifts by the other operand's valuation. Exact
	results keep exactness when their reduced units fit the active caps.
	The context must be active and input padic_ functions must be valid.
	New results use the active caps and mode.

	Return value:
	- 0 with a packed exact, finite nonzero or retained zero-ball result,
	- 1 if exact zero or a discarded finite zero removes the term.
	Reduction, arithmetic and packing failures terminate through PadicError.
*/
int MulPadic(PHEAD WORD *outfun, WORD *in1, WORD *in2)
{
	UnpackPadic(paux1,in1);
	PadicReduce(BHEAD paux1,0);
	UnpackPadic(paux2,in2);
	PadicReduce(BHEAD paux2,0);
	PadicMul(BHEAD paux3,paux1,paux2);
	return(PadicResult(outfun,paux3));
}
/*
 		#] MulPadic :
 		#[ MulPadicProduct :

	Multiplies Normalize's running product of padic_ factors by the factor
	fun. A non-NULL first starts the product from that factor; NULL continues
	the product of the previous call at this nesting depth. Normalize has
	recognized every factor and checked its prime; a first factor may also be
	a quotient that DivPadicWithRat packed with the active prime.

	The product stays unpacked between factors and PadicMul multiplies it in
	place. The baseline instead used MulPadic, which packed each product into
	Normalize's padicaccum and unpacked it again for the next factor. Exact
	zero and a finite zero ball in discard mode still remove the term at the
	factor that produces them. Only the final coefficient must fit in a term:
	PackPadicProduct or MulRatToPadic packs it and stops with the size
	diagnostic if it does not, so an intermediate product may exceed the term
	size when a later finite factor shrinks it (owner decision, EPIC-03-S02).

	As after the baseline's pack and unpack, an exact product has N = 0:
	unpacking an exact value sets N = 0, PadicMul leaves it 0 when both
	factors are exact, and reduction never writes N of an exact value.

	Return value:
	- 0 if the term keeps the product,
	- 1 if the product removes the term.
	Reduction and arithmetic failures terminate through PadicError.
*/
int MulPadicProduct(PHEAD WORD *first, WORD *fun)
{
	PADIC_VALUE *product = PadicProduct(BHEAD0);
	if ( first ) {
		UnpackCheckedPadic(product,first);
	}
	PadicReduce(BHEAD product,0);
	UnpackCheckedPadic(paux2,fun);
	PadicReduce(BHEAD paux2,0);
	PadicMul(BHEAD product,product,paux2);
	/* The removal checks of PadicResult; a removed term never reads the
	   product again. The size check waits for the final pack. */
	if ( PadicIsExactZero(product)
	 || (PadicSettings->discard && PadicIsZeroBall(product)) ) {
		return(1);
	}
	return(0);
}
/*
 		#] MulPadicProduct :
 		#[ PackPadicProduct :

	Packs Normalize's running product at the current nesting depth into out.
	MulPadicProduct has already applied the removal checks; PackPadic stops
	with the size diagnostic if the final product does not fit in a term.
*/
void PackPadicProduct(PHEAD WORD *out)
{
	PackPadic(out,PadicProduct(BHEAD0));
}
/*
 		#] PackPadicProduct :
 		#[ DivPadic :

	Divides padic_ function in1 by padic_ function in2 and writes the result
	into outfun.
	Both input error bounds constrain the quotient. Exact quotients are reduced
	before testing fit; an evaluated zero-ball divisor is insufficient precision.
	The context must be active and input padic_ functions must be valid.
	New results use the active caps and mode.

	Return value:
	- 0 with a packed exact, finite nonzero or retained zero-ball result,
	- 1 if exact zero or a discarded finite zero removes the term.
	Reduction, arithmetic and packing failures terminate through PadicError.
*/
int DivPadic(PHEAD WORD *outfun, WORD *in1, WORD *in2)
{
	UnpackPadic(paux1,in1);
	PadicReduce(BHEAD paux1,0);
	UnpackPadic(paux2,in2);
	PadicReduce(BHEAD paux2,0);
	PadicDiv(BHEAD paux3,paux1,paux2);
	return(PadicResult(outfun,paux3));
}
/*
 		#] DivPadic :
 		#[ DivPadicWithRat :

	Combines Normalize's rational coefficient and optional p-adic numerator
	with one p-adic denominator, and writes the quotient into outfun:

	    q * numerator / denominator

	q is the exact rational in FORM's formrat buffer, with signed length nrat.
	numerator is a padic_ or NULL for exact 1; denominator is a padic_.
	The context must be active. Both padic_ functions must be valid and match
	the active prime.
	outfun may alias either padic_: both inputs are decoded before the result 
	is packed.

	PadicSetFormRat splits q = a/d. a is multiplied into the numerator and d
	into the denominator, without applying precision caps or packing an
	intermediate padic_. Division can then cancel factors before the result
	is capped. For example, q=5, numerator=6 and denominator=3 give exact 10
	before caps, without first approximating 5/3. This also preserves digits
	needed when q has negative p-adic valuation.

	This handles one denominator factor, not the whole term. Normalize supplies
	its current p-adic accumulator and consumes q after this call. A later
	denominator is processed by another call, using the already capped result.
	Scratch belongs to the calling worker and is reused by subsequent calls.

	Return value:
	- 0 with a packed exact, finite nonzero or retained zero-ball result,
	- 1 if the result removes the term under the current mode.
	Divisor, reduction and packing failures terminate through PadicError.
*/
int DivPadicWithRat(PHEAD WORD *outfun, WORD *numerator, WORD *denominator,
	UWORD *formrat, WORD nrat)
{
	PADIC_VALUE *num, *den;
	// paux3 = a*p^v and, when d > 1, paux2 = d: q = paux3/paux2.
	int hasden = PadicSetFormRat(BHEAD paux3,paux2,formrat,nrat);
	if ( numerator ) {
		UnpackPadic(paux1,numerator);
		PadicReduce(BHEAD paux1,0);
		/* Multiply without caps; an exact zero q makes an exact zero
		   numerator, which removes any uncertainty in it. */
		PadicMulUncapped(paux1,paux1,paux3);
		num = paux1;
		den = paux3;
	}
	// Without a padic_ function numerator, a*p^v is the exact numerator.
	else {
		num = paux3;
		den = paux1;
	}
	/* Check the divisor even for a zero numerator. Divide before applying
	   caps; PadicResult then packs the successful quotient. */
	UnpackPadic(den,denominator);
	PadicReduce(BHEAD den,0);
	if ( hasden ) {
		PadicMulUncapped(den,den,paux2);
	}
	PadicDiv(BHEAD paux2,num,den);
	return(PadicResult(outfun,paux2));
}
/*
 		#] DivPadicWithRat :
 		#[ InvPadic :

	Computes 1/fun and writes the result into outfun.
	PadicInv divides the exact one by the value. A finite input of valuation v
	and precision N justifies the inverse bound N-2*v before active caps.
	The context must be active and input padic_ functions must be valid.
	New results use the active caps and mode.

	Return value:
	- 0 with a packed exact, finite nonzero or retained zero-ball result,
	- 1 if exact zero or a discarded finite zero removes the term.
	Reduction, arithmetic and packing failures terminate through PadicError.
*/
int InvPadic(PHEAD WORD *outfun, WORD *fun)
{
	UnpackPadic(paux2,fun);
	PadicReduce(BHEAD paux2,0);
	// Divide the exact one by the value, without an intermediate bound.
	PadicInv(BHEAD paux3,paux2);
	return(PadicResult(outfun,paux3));
}
/*
 		#] InvPadic :
  	#] Packed operations :
  	#[ Rational reconstruction :
 		#[ ReconstructPadic :

	Converts a validated padic_ function to a FORM rational coefficient in out.
	The buffer holds numerator/denominator limbs and the final length magnitude;
	*nratout receives the signed length used by the caller to restore the sign.
	Exact values are converted directly when the coefficient fits local storage.
	A finite zero ball becomes rational candidate zero, deliberately losing N.

	Finite nonzero units mirror the FORM-level recipe:

	    FromPadic, padic;
	    id padic(p?,v?,N?,u?) = makerational_(u,p^(N-v))*p^v;	
	
	A candidate discards the precision bound and is not a proof of the 
	original exact rational value. The context must be active. 
	A prime mismatch or a range/storage failure during stored-value reduction 
	is fatal.

	Return value:
	- 0 when a coefficient was written,
	- -1 for an invalid input, failed reconstruction or insufficient local
	  number storage after stored-value reduction.
	The caller leaves the padic_ function intact and owns the nonfatal
	warning policy.
*/
static int ReconstructPadic(PHEAD UWORD *out, WORD *nratout, WORD *fun)
{
	fmpz_t modulus, ppower;
	UWORD *u, *mod, *formpower;
	WORD nu, nmod, npower, nred, i;
	slong v, N, modexp;
	int retval = -1;

	if ( TestPadic(fun) == 0 ) {
		return(-1);
	}
	UnpackPadic(paux1,fun);
	PadicReduce(BHEAD paux1,0);
	v = PadicGetVal(paux1);
	N = PadicGetPrec(paux1);
	// Exact values bypass the lossy modular candidate reconstruction.
	if ( PadicIsExact(paux1) ) {
		WORD nnum, nden, length;
		ulong exponent = v < 0 ? (ulong)0-(ulong)v : (ulong)v;
		if ( !PadicPowerFits(exponent,AM.MaxTal) ) {
			return(-1);
		}
		/* A reduced stored value has an integer unit. */
		fmpz_set(pauxnum,PadicGetUnit(paux1));
		fmpz_one(pauxden);
		fmpz_pow_ui(pauxprime,PadicPrime,exponent);
		if ( v < 0 ) {
			fmpz_mul(pauxden,pauxden,pauxprime);
		}
		else {
			fmpz_mul(pauxnum,pauxnum,pauxprime);
		}
		nnum = (WORD)((fmpz_bits(pauxnum)+BITSINWORD-1)/BITSINWORD);
		nden = (WORD)((fmpz_bits(pauxden)+BITSINWORD-1)/BITSINWORD);
		length = MaX(nnum,nden);
		if ( length > AM.MaxTal ) {
			return(-1);
		}
		for ( i = 0; i < 2*length; i++ ) {
			out[i] = 0;
		}
		/* Integer extraction makes the numerator positive; its return value
		   preserves the sign needed by the rational coefficient. */
		nnum = GetPadicInteger(pauxnum,(WORD *)out);
		GetPadicInteger(pauxden,(WORD *)(out+length));
		*nratout = (WORD)(nnum < 0 ? -(2*length+1) : 2*length+1);
		out[2*length] = (UWORD)ABS(*nratout);
		return(0);
	}
	if ( PadicUnitIsZero(paux1) ) {
		out[0] = 0;
		out[1] = 1;
		*nratout = INCLENG(1);
		out[2] = (UWORD)ABS(*nratout);
		return(0);
	}
	// Reduction checked N-v; candidate and local-storage failures stay recoverable.
	PadicSubExponent(&modexp,N,v);
	if ( modexp <= 0
	 || !PadicPowerFits((ulong)modexp,AM.MaxTal)
	 || !PadicPowerFits(v < 0 ? (ulong)0-(ulong)v : (ulong)v,AM.MaxTal) ) {
		return(-1);
	}

	fmpz_init(modulus);
	fmpz_init(ppower);
	u = NumberMalloc("ReconstructPadic");
	mod = NumberMalloc("ReconstructPadic");
	formpower = NumberMalloc("ReconstructPadic");

	/* Reconstruct the reduced scratch residue, never stale input or control. */
	if ( (fmpz_bits(PadicGetUnit(paux1))+BITSINWORD-1)/BITSINWORD
	 > (ulong)AM.MaxTal ) {
		goto ClearAndReturn;
	}
	nu = PadicGetUnitWords(paux1,(WORD *)u);

	/* mod = modulus = p^(N-v). */
	fmpz_pow_ui(modulus,PadicPrime,(ulong)modexp);
	if ( (fmpz_bits(modulus)+BITSINWORD-1)/BITSINWORD > (ulong)AM.MaxTal ) {
		goto ClearAndReturn;
	}
	nmod = flint_fmpz_get_form(modulus,(WORD *)mod);

	/*
		Match makerational_: rational reconstruction works with the residue
		class u mod p^(N-v), so reduce u in place when it lies outside the
		modulus range. The quotient is not needed.
	*/
	if ( BigLong(u,ABS(nu),mod,nmod) >= 0 ) {
		UWORD *quotient = NumberMalloc("ReconstructPadic");
		UWORD *remainder = NumberMalloc("ReconstructPadic");
		WORD nquot, nrem;

		if ( DivLong(u,nu,mod,nmod,quotient,&nquot,remainder,&nrem) ) {
			NumberFree(remainder,"ReconstructPadic");
			NumberFree(quotient,"ReconstructPadic");
			goto ClearAndReturn;
		}
		for ( i = 0; i < ABS(nrem); i++ ) {
			u[i] = remainder[i];
		}
		nu = nrem;
		NumberFree(quotient,"ReconstructPadic");
		NumberFree(remainder,"ReconstructPadic");
		if ( nu == 0 ) {
			out[0] = 0;
			out[1] = 1;
			nred = 1;
			goto StoreCoefficient;
		}
	}
	if ( ABS(nu) == 1 && nmod == 1
	 && u[0] <= (UWORD)WORD_MAX_VALUE
	 && mod[0] <= (UWORD)WORD_MAX_VALUE ) {
		WORD num, den;
		WORD sign = (nu < 0) ? -1 : 1;

		if ( MakeRational((WORD)u[0],(WORD)mod[0],&num,&den) ) {
			goto ClearAndReturn;
		}
		if ( sign < 0 ) {
			num = -num;
		}
		if ( num < 0 ) {
			out[0] = (UWORD)(-num);
			nred = -1;
		}
		else {
			out[0] = (UWORD)num;
			nred = 1;
		}
		out[1] = (UWORD)den;
	}
	else {
		if ( MakeLongRational(BHEAD u,nu,mod,nmod,out,&nred) ) {
			goto ClearAndReturn;
		}
	}
	/* A candidate can have a common power of p in its numerator and
	   denominator. Cancelling it loses known digits, so check the reduced
	   rational against the full stored modulus before discarding the bound. */
	SetPadicInteger(pauxnum,out,nred);
	SetPadicInteger(pauxden,out+ABS(nred),ABS(nred));
	_fmpq_canonicalise(pauxnum,pauxden);
	if ( fmpz_divisible(pauxden,PadicPrime) ) {
		goto ClearAndReturn;
	}
	fmpz_mul(ppower,pauxden,PadicGetUnit(paux1));
	fmpz_sub(ppower,ppower,pauxnum);
	if ( !fmpz_divisible(ppower,modulus) ) {
		goto ClearAndReturn;
	}

	/*
		The reconstruction above returns only the rational unit. Now apply the
		p-adic valuation with FORM's rational arithmetic so the coefficient is
		normalized in the same way as makerational_ output.
	*/
	if ( v > 0 ) {
		fmpz_pow_ui(ppower,PadicPrime,(ulong)v);
		npower = flint_fmpz_get_form(ppower,(WORD *)formpower);
		if ( Mully(BHEAD out,&nred,formpower,npower) ) {
			goto ClearAndReturn;
		}
	}
	else if ( v < 0 ) {
		fmpz_pow_ui(ppower,PadicPrime,(ulong)(-v));
		npower = flint_fmpz_get_form(ppower,(WORD *)formpower);
		if ( Divvy(BHEAD out,&nred,formpower,npower) ) {
			goto ClearAndReturn;
		}
	}

StoreCoefficient:
	*nratout = INCLENG(nred);
	out[2*ABS(nred)] = (UWORD)ABS(*nratout);
	retval = 0;

ClearAndReturn:
	NumberFree(formpower,"ReconstructPadic");
	NumberFree(mod,"ReconstructPadic");
	NumberFree(u,"ReconstructPadic");
	fmpz_clear(ppower);
	fmpz_clear(modulus);
	return(retval);
}
/*
 		#] ReconstructPadic :
  	#] Rational reconstruction :
  	#[ Printing :
 		#[ EnsurePadicPrintBuffer :

	Keeps AO.padicspace large enough for size bytes, including the final zero.
	The caller must ensure size fits in LONG. An existing allocation is reused
	when it fits; a larger request replaces it without preserving its contents.
	AO.padicsize records capacity until ClearPadicSystem releases the buffer.
*/
static void EnsurePadicPrintBuffer(size_t size)
{
	if ( AO.padicspace && size <= (size_t)AO.padicsize ) {
		return;
	}
	if ( AO.padicspace ) {
		M_free(AO.padicspace,"padicspace");
	}
	AO.padicspace = (UBYTE *)Malloc1(size,"padicspace");
	AO.padicsize = (LONG)size;
}
/*
 		#] EnsurePadicPrintBuffer :
 		#[ AllocatePadicPrintBuffer :

	Allocates AO.padicspace for a readable p-adic series and its O(p^N) suffix.
	The bound uses the number of unit digits, the prime's decimal length and
	maxexp, an upper bound on the magnitude of displayed exponents. Existing
	print space grows only when the checked size exceeds its capacity.

	Return value:
	- 0 on success,
	- PADIC_SIZE if the requested buffer size cannot be represented.
*/
static int AllocatePadicPrintBuffer(LONG ncoeffs, const fmpz_t prime, LONG maxexp)
{
	size_t digits_p = fmpz_sizeinbase(prime,10), digits_exp = 1;

	if ( ncoeffs < 1 ) {
		ncoeffs = 1;
	}
	if ( digits_p == 0 ) {
		digits_p = 1;
	}
	while ( maxexp >= 10 ) {
		maxexp /= 10;
		digits_exp++;
	}

	{
		size_t per = 2*digits_p+digits_exp+5, suffix = 2*digits_p+digits_exp+32;
		if ( per > (size_t)LONG_MAX_VALUE || suffix > (size_t)LONG_MAX_VALUE
		 || (size_t)ncoeffs > ((size_t)LONG_MAX_VALUE-suffix)/per ) {
			return(PADIC_SIZE);
		}
		AO.padicncoeffs = ncoeffs;
		EnsurePadicPrintBuffer((size_t)ncoeffs*per+suffix);
	}
	return(0);
}
/*
 		#] AllocatePadicPrintBuffer :
 		#[ AppendPadicText :

	Appends len bytes of text at position *pos of out, a buffer of size >= 1
	bytes, and advances *pos. One byte stays free for the final zero, which
	the caller writes: text that does not fit before it is dropped, exactly
	as snprintf drops it. *pos never exceeds size-1.
*/
static void AppendPadicText(char *out, size_t size, size_t *pos, const char *text, size_t len)
{
	size_t room = size-1-*pos;
	if ( len > room ) {
		len = room;
	}
	memcpy(out+*pos,text,len);
	*pos += len;
}
/*
 		#] AppendPadicText :
 		#[ FormatPadicSeries :

	Writes the readable form "(series+O(p^N))" of a finite nonzero p-adic
	value u*p^v + O(p^N) to out, a buffer of size >= 1 bytes, and terminates
	it. u is the integer unit, only read; p is the prime and prime its
	decimal string.

	The series repeats, byte for byte, what FLINT 3.6.0's padic_get_str
	wrote in PADIC_SERIES mode (src/padic/get_str.c), which FORM used before:
	- the base-p digits d_j of u, j = 0, 1, ..., come from a copy x of u as
	  d = x mod p, then x = (x-d)/p by exact division, as in FLINT, and are
	  written from the lowest exponent upward;
	- a digit at exponent j+v = 0 is written alone as "d"; every other digit
	  as "d*p^e" with e = j+v in decimal, also when e is 1 or negative
	  ("2*7^-1 + 1 + 6*7^1");
	- zero digits are omitted, and a digit 1 keeps its factor ("1*7^3");
	- every written digit with j >= 1 is preceded by " + ", even when no
	  term precedes it. That happens only for a unit divisible by p, which a
	  reduced FORM value never has, but the rule is kept as FLINT has it.
	The suffix "+O(p^N))" and the leading "(" are those PrintPadic added
	with snprintf. Bytes beyond size-1 are dropped as snprintf dropped them
	(AppendPadicText), so even a buffer smaller than the string gives the
	former bytes. AllocatePadicPrintBuffer sizes the buffer from the digit
	count of u, the prime's length and the longest exponent.

	Each digit costs a pass over x, so a unit of n digits costs O(n^2) word
	operations, as it did in FLINT; the exact division is cheaper than a
	floor division with remainder. Exponents j+v stay within [v, N) for a
	reduced unit, so they cannot overflow.

	Return value:
	- 1 when the string was written,
	- 0 if u is not positive: zero balls are formatted by PrintPadic, and
	  FLINT's digit loop would not end for a negative unit, which a reduced
	  value never has. out is then left unchanged.
*/
static int FormatPadicSeries(char *out, size_t size, const fmpz *u, slong v, slong N,
	const fmpz *p, const char *prime)
{
	fmpz_t x, d;
	char *digit, number[32];
	size_t pos = 0, nprime = strlen(prime);
	slong j;
	if ( fmpz_sgn(u) <= 0 ) {
		return(0);
	}
	/* A digit is below p, so it has at most the decimal length of p. */
	digit = (char *)flint_malloc(fmpz_sizeinbase(p,10)+2);
	fmpz_init_set(x,u);
	fmpz_init(d);
	AppendPadicText(out,size,&pos,"(",1);
	for ( j = 0; !fmpz_is_zero(x); j++ ) {
		fmpz_mod(d,x,p);
		fmpz_sub(x,x,d);
		fmpz_divexact(x,x,p);
		if ( fmpz_is_zero(d) ) {
			continue;
		}
		if ( j > 0 ) {
			AppendPadicText(out,size,&pos," + ",3);
		}
		fmpz_get_str(digit,10,d);
		AppendPadicText(out,size,&pos,digit,strlen(digit));
		if ( j+v != 0 ) {
			AppendPadicText(out,size,&pos,"*",1);
			AppendPadicText(out,size,&pos,prime,nprime);
			snprintf(number,sizeof(number),"^%lld",(long long)(j+v));
			AppendPadicText(out,size,&pos,number,strlen(number));
		}
	}
	AppendPadicText(out,size,&pos,"+O(",3);
	AppendPadicText(out,size,&pos,prime,nprime);
	snprintf(number,sizeof(number),"^%lld))",(long long)N);
	AppendPadicText(out,size,&pos,number,strlen(number));
	out[pos] = 0;
	fmpz_clear(d);
	fmpz_clear(x);
	flint_free(digit);
	return(1);
}
/*
 		#] FormatPadicSeries :
 		#[ PrintPadic :

	Formats a padic_ function for readable output in AO.padicspace:
	- exact values use (u*p^v), or (u) when v=0,
	- finite nonzero values use a series followed by +O(p^N),
	- finite zero balls use (O(p^N)).

	Return value:
	- the string length on success; AO owns the resulting buffer,
	- 0 if the context is inactive, the shape is invalid or no series was produced.
	Decoding/range/storage failures use the fatal arithmetic error path.
*/
int PrintPadic(WORD *fun)
{
	GETIDENTITY
	char *prime, *unit;
	LONG count;
	slong width;
	int status;
	size_t size;
	if ( !PadicActive || !TestPadic(fun) ) {
		return(0);
	}
	UnpackPadic(paux1,fun);
	PadicReduce(BHEAD paux1,0);
	if ( !PadicIsExact(paux1) ) {
		PadicSubExponent(&width,PadicGetPrec(paux1),PadicGetVal(paux1));
	}
	prime = fmpz_get_str(NULL,10,PadicPrime);
	if ( PadicIsExact(paux1) ) {
		unit = fmpz_get_str(NULL,10,PadicGetUnit(paux1));
		size = strlen(prime)+strlen(unit)+80;
		EnsurePadicPrintBuffer(size);
		if ( PadicGetVal(paux1) == 0 ) {
			snprintf((char *)AO.padicspace,size,"(%s)",unit);
		}
		else {
			snprintf((char *)AO.padicspace,size,"(%s*%s^(%lld))",unit,prime,(long long)PadicGetVal(paux1));
		}
		flint_free(unit);
	}
	else {
		// Trailing unknown digits do not require space for the entire cap.
		count = PadicUnitIsZero(paux1) ? 1
			: (LONG)fmpz_flog(PadicGetUnit(paux1),PadicPrime)+1;
		status = AllocatePadicPrintBuffer(count,PadicPrime,LONG_MAX_VALUE);
		if ( status ) {
			flint_free(prime);
			PadicError(status);
		}
		if ( PadicUnitIsZero(paux1) ) {
			snprintf((char *)AO.padicspace,(size_t)AO.padicsize,"(O(%s^%lld))",prime,(long long)PadicGetPrec(paux1));
		}
		else if ( !FormatPadicSeries((char *)AO.padicspace,(size_t)AO.padicsize,PadicGetUnit(paux1),
				PadicGetVal(paux1),PadicGetPrec(paux1),PadicPrime,prime) ) {
			flint_free(prime);
			return(0);
		}
	}
	flint_free(prime);
	return((int)strlen((char *)AO.padicspace));
}
/*
 		#] PrintPadic :
  	#] Printing :
  	#[ Compiler/runtime statements :
 		#[ CoToPadic :

	Compiler front-end for the `ToPadic;` statement.
	This only validates syntax and records the action; the actual conversion is
	performed on terms at execution time by ToPadic().
*/
int CoToPadic(UBYTE *s)
{
	if ( !PadicActive ) {
		MesPrint("&Illegal attempt to convert to padic_ without activating p-adic numbers.");
		MesPrint("&Forgotten %#startpadic instruction?");
		return(1);
	}
	while ( *s == ' ' || *s == ',' || *s == '\t' ) {
		s++;
	}
	if ( *s ) {
		MesPrint("&Illegal argument(s) in ToPadic statement: '%s'",s);
		return(1);
	}
	Add2Com(TYPETOPADIC);
	return(0);
}
/*
 		#] CoToPadic :
 		#[ CoPadicToRat :

	Compiler front-end for the `PadicToRat;` statement.
	The runtime action is implemented by PadicToRat().
*/
int CoPadicToRat(UBYTE *s)
{
	if ( !PadicActive ) {
		MesPrint("&Illegal attempt to convert from padic_ without activating p-adic numbers.");
		MesPrint("&Forgotten %#startpadic instruction?");
		return(1);
	}
	while ( *s == ' ' || *s == ',' || *s == '\t' ) {
		s++;
	}
	if ( *s ) {
		MesPrint("&Illegal argument(s) in PadicToRat statement: '%s'",s);
		return(1);
	}
	Add2Com(TYPEPADICTORAT);
	return(0);
}
/*
 		#] CoPadicToRat :
 		#[ CoFromPadic :

	Compiler front-end for the `FromPadic, f;` statement.
	The target must be a declared regular function.
*/
int CoFromPadic(UBYTE *s)
{
	WORD numfun;
	int type;
	UBYTE *t, c;

	while ( *s == ' ' || *s == ',' || *s == '\t' ) {
		s++;
	}
	t = SkipAName(s);
	if ( t == 0 ) {
		goto syntaxerror;
	}
	c = *t;
	*t = 0;
	type = GetName(AC.varnames,s,&numfun,NOAUTO);
	*t = c;
	if ( type != CFUNCTION || functions[numfun].spec != 0
	  || numfun + FUNCTION == PADICFUN ) {
		goto syntaxerror;
	}
	while ( *t == ' ' || *t == ',' || *t == '\t' ) {
		t++;
	}
	if ( *t ) {
		goto syntaxerror;
	}
	Add3Com(TYPEFROMPADIC,numfun+FUNCTION);
	return(0);

syntaxerror:
	MesPrint("&FromPadic statement needs one declared regular function for its argument");
	return(1);
}
/*
 		#] CoFromPadic :
 		#[ ToPadic :

	Executes ToPadic on term and continues Generator at level.
	The ordinary rational coefficient becomes an exact padic_ function if
	its reduced integer unit fits; otherwise it becomes a finite approximation under the
	active caps. Its sign moves into the unit and the outer coefficient is 1/1.
	An existing terminal padic_ function with coefficient 1/1 is already converted.

	Exact zero and discarded finite zero stop this term. Retained finite zero
	continues with its bound. The sizes of the new padic_ function and outer
	coefficient are checked before writing, and temporary workspace advancement
	is restored.

	Return value:
	- 1 if the p-adic context is inactive,
	- 0 when conversion removes the term,
	- otherwise the status returned by Generator.
	Arithmetic/range/storage failures are fatal.
*/
int ToPadic(PHEAD WORD *term, WORD level)
{
	GETBIDENTITY
	WORD *t, *tstop, *oldwork, nsize, ncoef;
	int length, status;
	PADIC_VALUE *result;

	if ( !PadicActive ) {
		return(1);
	}

	t = term + *term;
	ncoef = t[-1];          
	nsize = ABS(ncoef);     
	tstop = t - nsize;      

	/* If there is already a proper padic_, with rational coefficient 1/1 we are done. */
	if ( ncoef == 3 && t[-2] == 1 && t[-3] == 1 ) {
		t = term + 1;
		while ( t < tstop ) {
			if ( *t == PADICFUN && (t+t[1] == tstop) && TestPadic(t) ) {
				CheckPadicPrime(t);
				return(Generator(BHEAD term,level));
			}
			t += t[1]; /* advance to the next function in the term */
		}
	}

	/* The coefficient a/d is the exact a*p^v, divided by d when d > 1. */
	if ( PadicSetFormRat(BHEAD paux1,paux2,(UWORD *)tstop,ncoef) ) {
		PadicDiv(BHEAD paux3,paux1,paux2);
		result = paux3;
	}
	else {
		PadicReduce(BHEAD paux1,1);
		result = paux1;
	}
	// Include the existing monomial and the new outer coefficient.
	length = PadicPackedSize(result);
	if ( length < 0 || tstop-term+length+3 > AM.MaxTer/(LONG)sizeof(WORD) ) {
		PadicError(PADIC_SIZE);
	}
	if ( PadicResult(tstop,result) ) {
		return(0);
	}
	tstop += tstop[1]; /* advance past the newly written padic_ */
	*tstop++ = 1;
	*tstop++ = 1;
	*tstop++ = 3;
	*term = tstop - term;
	oldwork = AT.WorkPointer;
	AT.WorkPointer = tstop;
	status = Generator(BHEAD term,level);
	AT.WorkPointer = oldwork;
	return(status);
}
/*
 		#] ToPadic :
 		#[ PadicToRat :

	Runtime implementation of `PadicToRat;`.

	This finds a terminal `padic_` coefficient record and converts it back to a
	FORM rational coefficient by rational reconstruction. If no reconstruction
	exists at the current precision, the padic_ coefficient is left untouched.
*/
int PadicToRat(PHEAD WORD *term, WORD level)
{
	GETBIDENTITY
	static int warnflag = 1;
	WORD *tstop, *t, *stop, *from, nsize, nsign, ncoef, i;
	UWORD *rat;

	if ( !PadicActive ) {
		return(1);
	}

	tstop = term + *term;
	nsize = ABS(tstop[-1]);
	nsign = tstop[-1] < 0 ? -1 : 1;
	tstop -= nsize;
	t = term + 1;
	/*
		The term must end in a single proper padic_ function, followed by a unit
		coefficient 1/1 (the sign is carried separately in tstop[-1]).
	*/
	while ( t < tstop ) {
		if ( *t == PADICFUN && t + t[1] == tstop && TestPadic(t)
		 && nsize == 3 && tstop[0] == 1 && tstop[1] == 1 ) {
			break;
		}
		t += t[1];
	}
	if ( t < tstop ) {
		rat = (UWORD *)TermMalloc("PadicToRat");
		if ( ReconstructPadic(BHEAD rat,&ncoef,t) ) {
			if ( warnflag ) {
				MLOCK(ErrorMessageLock);
				if ( warnflag ) {
					MesPrint("%w Warning: p-adic coefficient could not be reconstructed in PadicToRat");
					warnflag = 0;
				}
				MUNLOCK(ErrorMessageLock);
			}
			TermFree((WORD *)rat,"PadicToRat");
			return(Generator(BHEAD term,level));
		}
		if ( rat[0] == 0 && rat[1] == 1 && ncoef == 3 ) {
			TermFree((WORD *)rat,"PadicToRat");
			return(0);
		}
		stop = (WORD *)(((UBYTE *)term) + AM.MaxTer);
		if ( t + ABS(ncoef) > stop ) {
			MLOCK(ErrorMessageLock);
			MesPrint("Term too complex after p-adic to rational conversion. MaxTermSize = %10l",
				AM.MaxTer/sizeof(WORD));
			MUNLOCK(ErrorMessageLock);
			TermFree((WORD *)rat,"PadicToRat");
			Terminate(-1);
			return(1);
		}
		from = (WORD *)rat;
		i = ABS(ncoef);
		NCOPY(t,from,i)
		t[-1] = ncoef*nsign;
		*term = t - term;
		TermFree((WORD *)rat,"PadicToRat");
	}
	return(Generator(BHEAD term,level));
}
/*
 		#] PadicToRat :
 		#[ FromPadic :

	Runtime implementation of `FromPadic, f;`.
	Each syntactically valid padic_ function becomes an ordinary function f
	with the same fields:
	- padic_(p,v,u) becomes f(p,v,u),
	- padic_(p,v,N,u) becomes f(p,v,N,u).
	Compact units expand to ordinary signed integer arguments for matching.
	Nested padic_ functions are left for their own execution level. No active
	context or prime match is required because this is structural export,
	not arithmetic.
*/
int FromPadic(PHEAD WORD *term, WORD level, WORD target)
{
	GETBIDENTITY
	WORD *t, *first, *stop, *newterm, *out, *oldworkpointer = AT.WorkPointer;
	int len, retval;

	stop = term+*term;
	stop -= ABS(stop[-1]);
	for ( t = term+1; t < stop; t += t[1] ) {
		if ( *t == PADICFUN && TestPadic(t) ) {
			break;
		}
	}
	if ( t == stop ) {
		return(Generator(BHEAD term,level));
	}
	first = t;
	if ( AT.WorkPointer < term+*term ) {
		AT.WorkPointer = term+*term;
	}
	newterm = AT.WorkPointer;
	out = newterm+1;
	t = term+1;
	len = first-t;
	NCOPY(out,t,len);
	while ( t < stop ) {
		if ( t == first || (*t == PADICFUN && TestPadic(t)) ) {
			WORD *arg = t+FUNHEAD, *fun = out;
			/* The last argument is the unit in both forms of the padic_ function. */
			while ( arg < t+t[1] ) {
				WORD *next = arg;
				NEXTARG(next);
				if ( next == t+t[1] ) {
					break;
				}
				arg = next;
			}
			len = arg-t;
			NCOPY(out,t,len);
			if ( *t == -SNUMBER ) {
				len = 2;
				NCOPY(out,t,len);
			}
			else if ( t[ARGHEAD] == ABS(t[*t-1])+1 ) {
				len = *t;
				NCOPY(out,t,len);
			}
			else {
				len = ExpandPadicArgument(out,t);
				out += len;
				NEXTARG(t);
			}
			fun[1] = (WORD)(out-fun);
			*fun = target;
		}
		else {
			len = t[1];
			NCOPY(out,t,len);
		}
	}
	len = term+*term-stop;
	NCOPY(out,stop,len);
	*newterm = (WORD)(out-newterm);
	AT.WorkPointer = out;
	retval = Generator(BHEAD newterm,level);
	AT.WorkPointer = oldworkpointer;
	return(retval);
}
/*
 		#] FromPadic :
  	#] Compiler/runtime statements :
  	#[ Sorting :
 		#[ TestSortPadic :

	TestPadic for Compare1's test of a terminal padic_ coefficient. which is
	0 for Compare1's first term and 1 for its second. With an active context
	the position of a recognized coefficient in term is recorded in the
	worker's PADIC_AUX, so AddWithPadic and MergeWithPadic need not search for
	it again. Compare1 sets AT.SortPadicMode only directly after a successful
	call for each term that the mode selects, so a selected position always
	belongs to the terms just compared. AddWithPadic and MergeWithPadic reset
	both positions to 0 wherever they reset the mode.

	Return value: as TestPadic.
*/
int TestSortPadic(PHEAD WORD *term, WORD *fun, int which)
{
	if ( TestPadic(fun) == 0 ) {
		return(0);
	}
	if ( PadicActive ) {
		PadicAux->sortposition[which] = (WORD)(fun-term);
	}
	return(1);
}
/*
 		#] TestSortPadic :
 		#[ PadicSortCoefficient :

	Returns the padic_ coefficient of term that Compare1 recorded with
	TestSortPadic; which is as there.
*/
static inline WORD *PadicSortCoefficient(PHEAD WORD *term, int which)
{
	return(term+PadicAux->sortposition[which]);
}
/*
 		#] PadicSortCoefficient :
 		#[ AddWithPadic :

	Sort helper used when two otherwise identical terms differ only in their
	coefficient and that coefficient involves padic_.

	Compare1() in sort.c sets AT.SortPadicMode to indicate which term(s) carry a
	padic_ coefficient record:
	- 3: both terms end with a proper padic_ record
	- 1: only *ps1 has padic_, *ps2 has a rational coefficient
	- 2: only *ps2 has padic_, *ps1 has a rational coefficient

	AddWithPadic computes the p-adic sum and rewrites *ps1 to contain exactly one
	padic_ record and a unit coefficient 1/1. It tries to reuse term space in
	place and otherwise allocates in the sort buffer.
*/
int AddWithPadic(PHEAD WORD **ps1, WORD **ps2)
{
	GETBIDENTITY
	SORTING *S = AT.SS;
	WORD *coef1, *coef2, size1, size2, *fun1, *fun2, *fun3;
	WORD *s1, *s2, *t1, *t2, i, j, jj;
	int padicret;

	if ( !PadicActive ) {
		return(0);
	}

	s1 = *ps1;
	s2 = *ps2;
	coef1 = s1 + *s1;
	size1 = coef1[-1];
	coef1 -= ABS(size1);
	coef2 = s2 + *s2;
	size2 = coef2[-1];
	coef2 -= ABS(size2);

	/* Compare1 validated the final object as the p-adic coefficient and
	   recorded its position. */
	if ( AT.SortPadicMode == 3 ) {
		/* Both coefficients are normalized padic_ records. */
		fun1 = PadicSortCoefficient(BHEAD s1,0);
		fun2 = PadicSortCoefficient(BHEAD s2,1);
	}
	else if ( AT.SortPadicMode == 1 ) {
		/* First coefficient is padic_, second is rational. */
		fun1 = PadicSortCoefficient(BHEAD s1,0);
		fun2 = coef2;
	}
	else if ( AT.SortPadicMode == 2 ) {
		/* Second coefficient is padic_, first is rational. */
		fun2 = PadicSortCoefficient(BHEAD s2,1);
		fun1 = coef1;
	}
	else {
		MLOCK(ErrorMessageLock);
		MesPrint("Illegal value %d for AT.SortPadicMode in AddWithPadic.",AT.SortPadicMode);
		MUNLOCK(ErrorMessageLock);
		Terminate(-1);
		return(0);
	}

	fun3 = TermMalloc("AddWithPadic");
	if ( AT.SortPadicMode == 3 ) {
		padicret = AddPadic(BHEAD fun3,fun1,fun2);
	}
	else if ( AT.SortPadicMode == 1 ) {
		padicret = AddRatToPadic(BHEAD fun3,fun1,(UWORD *)coef2,size2);
	}
	else {
		padicret = AddRatToPadic(BHEAD fun3,fun2,(UWORD *)coef1,size1);
	}
	if ( padicret ) {
		TermFree(fun3,"AddWithPadic");
		/* Exact zero and discarded zero balls remove both terms. */
		*ps1 = *ps2 = 0;
		AT.SortPadicMode = 0;
		PadicAux->sortposition[0] = PadicAux->sortposition[1] = 0;
		return(0);
	}

	if ( AT.SortPadicMode == 3 ) {
		/* Prefer overwriting an existing padic_ record in-place if it fits. */
		if ( fun1[1] == fun3[1] ) {
Over1:
			i = fun3[1];
			t1 = fun1;
			t2 = fun3;
			NCOPY(t1,t2,i);
			*t1++ = 1;
			*t1++ = 1;
			*t1++ = 3;
			*s1 = t1-s1;
			goto Finished;
		}
		else if ( fun2[1] == fun3[1] ) {
Over2:
			i = fun3[1];
			t1 = fun2;
			t2 = fun3;
			NCOPY(t1,t2,i);
			*t1++ = 1;
			*t1++ = 1;
			*t1++ = 3;
			*s2 = t1-s2;
			*ps1 = s2;
			goto Finished;
		}
		else if ( fun1[1] >= fun3[1] ) {
			goto Over1;
		}
		else if ( fun2[1] >= fun3[1] ) {
			goto Over2;
		}
	}
	else if ( AT.SortPadicMode == 1 ) {
		if ( fun1[1] >= fun3[1] ) {
			goto Over1;
		}
		else if ( fun3[1]+3 <= ABS(size2) ) {
			goto Over2;
		}
	}
	else if ( AT.SortPadicMode == 2 ) {
		if ( fun2[1] >= fun3[1] ) {
			goto Over2;
		}
		else if ( fun3[1]+3 <= ABS(size1) ) {
			goto Over1;
		}
	}

	jj = fun1-s1;
	/* Required space: prefix + padic_ record + coefficient words (1,1,3). */
	j = jj+fun3[1]+3;
	if ( (S->sFill + j) >= S->sTop2 ) {
		/* Make space in the sort buffer and refresh pointers. */
		GarbHand();
		s1 = *ps1;
		fun1 = s1+jj;
	}
	t1 = S->sFill;
	for ( i = 0; i < jj; i++ ) {
		*t1++ = s1[i];
	}
	i = fun3[1];
	s1 = fun3;
	NCOPY(t1,s1,i);
	*t1++ = 1;
	*t1++ = 1;
	*t1++ = 3;
	*ps1 = S->sFill;
	**ps1 = t1-*ps1;
	S->sFill = t1;

Finished:
	*ps2 = 0;
	TermFree(fun3,"AddWithPadic");
	AT.SortPadicMode = 0;
	PadicAux->sortposition[0] = PadicAux->sortposition[1] = 0;
	if ( **ps1 > AM.MaxTer/((LONG)(sizeof(WORD))) ) {
		MLOCK(ErrorMessageLock);
		MesPrint("Term too complex after p-adic addition in sort. MaxTermSize = %10l",
			AM.MaxTer/sizeof(WORD));
		MUNLOCK(ErrorMessageLock);
		Terminate(-1);
	}
	return(1);
}
/*
 		#] AddWithPadic :
 		#[ MergeWithPadic :

	Variant of AddWithPadic used during patch merging: it computes the p-adic sum
	and rewrites term1 in-place if possible, otherwise it shifts/overwrites
	memory so that *interm1 points to the updated term.
*/
int MergeWithPadic(PHEAD WORD **interm1, WORD **interm2)
{
	GETBIDENTITY
	WORD *coef1, *coef2, size1, size2, *fun1, *fun2, *fun3, *tt;
	WORD jj, *t1, *t2, i, *term1 = *interm1, *term2 = *interm2;
	int retval = 0, padicret;

	if ( !PadicActive ) {
		return(0);
	}

	coef1 = term1+*term1;
	size1 = coef1[-1];
	coef1 -= ABS(size1);
	coef2 = term2+*term2;
	size2 = coef2[-1];
	coef2 -= ABS(size2);
	/* Compare1 validated the final object as the p-adic coefficient and
	   recorded its position. */
	if ( AT.SortPadicMode == 3 ) {
		fun1 = PadicSortCoefficient(BHEAD term1,0);
		fun2 = PadicSortCoefficient(BHEAD term2,1);
	}
	else if ( AT.SortPadicMode == 1 ) {
		fun1 = PadicSortCoefficient(BHEAD term1,0);
		fun2 = coef2;
	}
	else if ( AT.SortPadicMode == 2 ) {
		fun2 = PadicSortCoefficient(BHEAD term2,1);
		fun1 = coef1;
	}
	else {
		MLOCK(ErrorMessageLock);
		MesPrint("Illegal value %d for AT.SortPadicMode in MergeWithPadic.",AT.SortPadicMode);
		MUNLOCK(ErrorMessageLock);
		Terminate(-1);
		return(0);
	}

	fun3 = TermMalloc("MergeWithPadic");
	if ( AT.SortPadicMode == 3 ) {
		padicret = AddPadic(BHEAD fun3,fun1,fun2);
	}
	else if ( AT.SortPadicMode == 1 ) {
		padicret = AddRatToPadic(BHEAD fun3,fun1,(UWORD *)coef2,size2);
	}
	else {
		padicret = AddRatToPadic(BHEAD fun3,fun2,(UWORD *)coef1,size1);
	}
	if ( padicret ) {
		TermFree(fun3,"MergeWithPadic");
		AT.SortPadicMode = 0;
		PadicAux->sortposition[0] = PadicAux->sortposition[1] = 0;
		return(0);
	}
	if ( AT.SortPadicMode == 3 ) {
		if ( fun1[1] + ABS(size1) == fun3[1] + 3 ) {
OnTopOf1:
			/* The new (padic_ + 1/1) fits exactly on top of the old suffix. */
			t1 = fun3;
			t2 = fun1;
			for ( i = 0; i < fun3[1]; i++ ) {
				*t2++ = *t1++;
			}
			*t2++ = 1;
			*t2++ = 1;
			*t2++ = 3;
			retval = 1;
		}
		else if ( fun1[1] + ABS(size1) > fun3[1] + 3 ) {
Shift1:
			/* There is slack in term1; shift the tail down and rewrite in place. */
			t2 = term1 + *term1;
			tt = t2;
			*--t2 = 3;
			*--t2 = 1;
			*--t2 = 1;
			t1 = fun3 + fun3[1];
			for ( i = 0; i < fun3[1]; i++ ) {
				*--t2 = *--t1;
			}
			t1 = fun1;
			while ( t1 > term1 ) {
				*--t2 = *--t1;
			}
			*t2 = tt-t2;
			term1 = t2;
			retval = 1;
		}
		else {
			jj = fun3[1]-fun1[1]+3-ABS(size1);
Over1:
			/* term1 needs to grow: move the start pointer back by jj words. */
			t2 = term1-jj;
			t1 = term1;
			while ( t1 < fun1 ) {
				*t2++ = *t1++;
			}
			term1 -= jj;
			*term1 += jj;
			for ( i = 0; i < fun3[1]; i++ ) {
				*t2++ = fun3[i];
			}
			*t2++ = 1;
			*t2++ = 1;
			*t2++ = 3;
			retval = 1;
		}
	}
	else if ( AT.SortPadicMode == 1 ) {
		if ( fun1[1] + ABS(size1) == fun3[1] + 3 ) {
			goto OnTopOf1;
		}
		else if ( fun1[1] + ABS(size1) > fun3[1] + 3 ) {
			goto Shift1;
		}
		else {
			jj = fun3[1]-fun1[1]+3-ABS(size1);
			goto Over1;
		}
	}
	else {
		if ( fun3[1] + 3 == ABS(size1) ) {
			goto OnTopOf1;
		}
		else if ( fun3[1] + 3 < ABS(size1) ) {
			goto Shift1;
		}
		else {
			jj = fun3[1]+3-ABS(size1);
			goto Over1;
		}
	}
	*interm1 = term1;
	TermFree(fun3,"MergeWithPadic");
	AT.SortPadicMode = 0;
	PadicAux->sortposition[0] = PadicAux->sortposition[1] = 0;
	return(retval);
}
/*
 		#] MergeWithPadic :
  	#] Sorting :
*/
