/** @file padic.c
 *
 *  FORM stores a p-adic coefficient as a padic_ function in a term.
 *  Arithmetic works on unpacked values using FLINT and GMP integers.
 *  Normalization and sorting pack the result back into the term.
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

/* Include GMP first so FLINT declares its GMP-dependent functions. */
#include <gmp.h>
#if defined(WINDOWS)
/* FLINT defines a function-like WORD macro on Windows. */
#undef WORD
#endif

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/mpn_extras.h>
#include <flint/ulong_extras.h>

#if defined(WINDOWS)
/* Restore the FORM word type. */
#undef WORD
#define WORD FORM_WORD
#endif

/* The integer conversions pair two FORM words per FLINT limb. */
STATIC_ASSERT(BITSINWORD == 32);
STATIC_ASSERT(sizeof(slong) == sizeof(int64_t));
STATIC_ASSERT(sizeof(ulong) == sizeof(uint64_t));
STATIC_ASSERT(FLINT_BITS == 64);

/* #StartPadic selects the prime, precision caps and zero-ball policy.
   Each coefficient carries its own prime, checked before arithmetic.

   The absolute cap limits N. The relative cap limits N-v for a nonzero
   value. When both apply, use the tighter bound. The has_absolute and
   has_relative flags distinguish an omitted cap from a cap of zero.

   Exact zero always removes the term. For a zero ball O(p^N), the
   discard flag controls whether the term survives.
       0   Keep the term and its precision bound.
       1   Remove the term. */
#define PadicActive            AC.activePadic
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

/* In a packed p-adic unit, bit 0 of the first payload word marks a
   negative sign. Bits 1 and 2 encode a single reduction state.

       PADIC_UNKNOWN      Normalization and reduction are unchecked.
       PADIC_NORMALIZED   All factors of p have been removed from the unit.
       PADIC_REDUCED      The value is normalized and reduced at its
                          stored precision.

   These states let arithmetic skip work already done. */
#define PADICLIMBHEAD (LIMBHEAD+1)
#define PADIC_NEGATIVE 1
#define PADIC_UNKNOWN 0
#define PADIC_NORMALIZED 2
#define PADIC_REDUCED 4
#define PADIC_STATE_MASK (PADIC_NORMALIZED|PADIC_REDUCED)

/* Keep p^v separate so a large valuation costs only one exponent.
   The value is unit*p^v, with an error O(p^N) unless exact is set. */
typedef struct PADIC_VALUE_ {
	fmpz_t unit;
	slong v, N;
	int exact;
	int reduction; /* Facts about these fields, never about current result caps. */
} PADIC_VALUE;

/* Writers must update the reduction state when they change a field. */
#define PadicUnit(x) ((x)->unit)
#define PadicVal(x)  ((x)->v)
#define PadicPrec(x) ((x)->N)
#define PadicExact(x) ((x)->exact)
#define PadicReduction(x) ((x)->reduction)

enum { PADIC_RANGE = -1, PADIC_SIZE = -2, PADIC_DIVZERO = -3,
	PADIC_UNCERTAIN = -4 };

/* Each worker caches M = p^k and the division data used to reduce
   products modulo M. An exponent of -1 marks an invalid cache.
   Changing the active prime invalidates all caches.

   For division by d, reuse an inverse only when k and |d| both match.
       scaleinv   M^(-1) mod |d| for a one-word divisor.
       divinv     |d|^(-1) mod M for a multi-limb divisor. */
typedef struct PADIC_AUX_ {
	PADIC_VALUE p1, p2, p3;
	fmpz_t ratnum, ratden;  /* A FORM rational's numerator and denominator */
	fmpz_t prime, modulus; /* Scratch integer and cached power of p */
	slong modulus_exponent; /* Exponent of the cached power of p */
	PADIC_VALUE *products; /* Normalize's running product per AT.NormDepth */
	LONG nproducts;        /* Number of allocated products */
	WORD sortposition[2];  /* Coefficient offsets in Compare1's two terms */
	mp_limb_t *mullimbs;   /* PadicMulReduced: modulus, inverse, operands, result */
	slong mulexponent;     /* Exponent of the modulus in mullimbs */
	slong nmullimbs;       /* Limbs of that modulus */
	slong mulcapacity;     /* Allocated limbs in mullimbs */
	ulong mulnorm;         /* Left shift that normalizes the modulus */
	ulong mulinv;          /* Inverse of a one-limb modulus, else of its top limbs */
	slong scaleexponent;   /* k for PadicMulSmallRat and PadicDivWord */
	ulong scaled, scaleinv; /* One-word divisor and cached inverse of M */
	slong divexponent;     /* k for the inverse in PadicDivReduced */
	fmpz_t divunit, divinv; /* Divisor magnitude and its inverse modulo M */
	int reconstructionWarned; /* This worker knows the warning was issued. */
} PADIC_AUX;

#define PadicAux ((PADIC_AUX *)(AT.padic_aux_))
#define paux1 (&PadicAux->p1)
#define paux2 (&PadicAux->p2)
#define paux3 (&PadicAux->p3)
#define pauxtmp (PadicAux->prime)
#define pauxnum (PadicAux->ratnum)
#define pauxden (PadicAux->ratden)

static WORD GetPadicInteger(fmpz_t in, WORD *out);
static void SetPadicInteger(fmpz_t out, UWORD *in, WORD count);
static void PadicError(int error) NORETURN;
static void PadicMulSi(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x, slong c);
static void UnpackCheckedPadic(PADIC_VALUE *out, WORD *fun);

/*
  	#] Includes :
  	#[ Value interface :

	A normalized nonzero value has all factors of p in its valuation v.
	Reduction puts a nonzero finite unit u in the range 0 < u < p^(N-v).
	Exact units may be signed. Exact zero has v = 0. A finite zero ball
	O(p^N) has u = 0 and v = N, a lower bound on the valuation.
	The reduction state describes the stored fields.
	The active precision caps apply separately to new results.
	
 		#[ PadicIsExact :
*/
static inline int PadicIsExact(const PADIC_VALUE *value)
{
	return(PadicExact(value));
}
/*
 		#] PadicIsExact :
 		#[ PadicIsReduced :
*/
static inline int PadicIsReduced(const PADIC_VALUE *value)
{
	return(PadicReduction(value) == PADIC_REDUCED);
}
/*
 		#] PadicIsReduced :
 		#[ PadicIsNormalized :

	A reduced value is also normalized. A normalized finite unit may
	still need reduction modulo p^(N-v).
*/
static inline int PadicIsNormalized(const PADIC_VALUE *value)
{
	return(PadicReduction(value) != PADIC_UNKNOWN);
}
/*
 		#] PadicIsNormalized :
 		#[ PadicUnitIsZero :
*/
static inline int PadicUnitIsZero(const PADIC_VALUE *value)
{
	return(fmpz_is_zero(PadicUnit(value)));
}
/*
 		#] PadicUnitIsZero :
 		#[ PadicIsExactZero :
*/
static inline int PadicIsExactZero(const PADIC_VALUE *value)
{
	return(PadicIsExact(value) && PadicUnitIsZero(value));
}
/*
 		#] PadicIsExactZero :
 		#[ PadicIsZeroBall :
*/
static inline int PadicIsZeroBall(const PADIC_VALUE *value)
{
	return(!PadicIsExact(value) && PadicUnitIsZero(value));
}
/*
 		#] PadicIsZeroBall :
 		#[ PadicCopy :

	Copy the unit into independent storage. Preserve the precision and
	reduction state without rounding.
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
*/
static inline slong PadicGetVal(const PADIC_VALUE *value)
{
	return(PadicVal(value));
}
/*
 		#] PadicGetVal :
 		#[ PadicGetPrec :

	N is meaningful only for finite values.
*/
static inline slong PadicGetPrec(const PADIC_VALUE *value)
{
	return(PadicPrec(value));
}
/*
 		#] PadicGetPrec :
 		#[ PadicGetUnit :

	Borrow the unit for reading until the next write to the value.
*/
static inline const fmpz *PadicGetUnit(const PADIC_VALUE *value)
{
	return(PadicUnit(value));
}
/*
 		#] PadicGetUnit :
 		#[ PadicInit :

	Initialize exact zero with unknown reduction state. Each value owns
	its FLINT unit. A bytewise move transfers ownership, so call PadicClear
	once on the final owner.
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
*/
static inline void PadicClear(PADIC_VALUE *value)
{
	fmpz_clear(PadicUnit(value));
}
/*
 		#] PadicClear :
 		#[ PadicZero :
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

	Only a packed unit can supply a known reduction state during import.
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

	The caller has reduced the finite unit. Swap it into out so the caller
	can reuse the previous unit as scratch without copying its digits.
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

	Take a signed unit with all factors of p removed. The caller receives
	the old unit of out in exchange.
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

	Set only the unit. The caller supplies the reduction state.
*/
static inline void PadicSetUnitSi(PADIC_VALUE *out, slong u)
{
	fmpz_set_si(PadicUnit(out),u);
}
/*
 		#] PadicSetUnitSi :
 		#[ PadicSetUnitWords :

	Set only the unit, taking its sign from count. The caller supplies
	the reduction state.
*/
static inline void PadicSetUnitWords(PADIC_VALUE *out, UWORD *in, WORD count)
{
	SetPadicInteger(PadicUnit(out),in,count);
}
/*
 		#] PadicSetUnitWords :
 		#[ PadicGetUnitWords :

	Return the signed word count. Extraction replaces the unit by its
	magnitude, so the caller must consume the sign before reusing it.
*/
static inline WORD PadicGetUnitWords(PADIC_VALUE *in, WORD *out)
{
	return(GetPadicInteger(PadicUnit(in),out));
}
/*
 		#] PadicGetUnitWords :
 		#[ PadicStateFromControl :
*/
static inline void PadicStateFromControl(PADIC_VALUE *out, WORD control)
{
	PadicReduction(out) = control & PADIC_STATE_MASK;
}
/*
 		#] PadicStateFromControl :
 		#[ PadicStateToControl :
*/
static inline WORD PadicStateToControl(const PADIC_VALUE *in)
{
	return((WORD)PadicReduction(in));
}
/*
 		#] PadicStateToControl :
  	#] Value interface :
  	#[ Value arithmetic :

	The operations follow FLINT's padic_radix conventions where possible.
	FORM implements them with arbitrary-size primes, explicit exactness
	and a separate reduction state. Code outside the value interface and
	arithmetic uses accessors to read and update values.
	Arithmetic uses the active settings and thread-private scratch space.
	Addition, multiplication and division accept normalized operands and
	allow out to alias either input. They reduce results under the active
	caps. Arithmetic errors terminate the run through PadicError.

 		#[ PadicError :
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

	Check the range before adding so the signed sum cannot overflow.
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

	Subtract directly because negating the smallest signed exponent
	would overflow.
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

	Use floor(log2(p)) as a lower bound on the bits per digit. A failed
	test rules out constructing the power. Passing the test only estimates
	the space needed.
*/
static int PadicPowerFits(ulong exponent, LONG words)
{
	ulong bits = fmpz_bits(PadicPrime)-1;
	return(words > 0 && exponent <= (ulong)words*BITSINWORD/bits);
}
/*
 		#] PadicPowerFits :
 		#[ CachedPadicModulus :

	Reuse p^exponent across operations at the same precision width.
	The caller borrows the power until this worker changes the exponent.
	Return NULL for a nonpositive exponent or a power beyond the size limit.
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

	Move every factor of p from the unit into v without changing N.
	Caps and reduction are separate steps. Reduction takes the finite
	unit modulo p^(N-v) if v < N and gives a zero ball otherwise.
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
	a = fmpz_remove(PadicUnit(out),PadicUnit(out),PadicPrime);
	if ( a ) {
		PadicAddExponent(&PadicVal(out),PadicVal(out),a);
	}
	PadicReduction(out) = PADIC_NORMALIZED;
}
/*
 		#] PadicCanonicalise :
 		#[ PadicApplyCaps :

	Limit N to the smaller enabled bound, absolute A or relative v+R.
	A zero ball has no leading nonzero digit, so only A can lower its bound.

	Test for an exact fit first if the result may stay exact. Applying
	caps changes the bound and exactness flag without reducing the unit.
	A new bound may require a new residue or a new valuation for zero.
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
	/* A nonzero unit stays coprime to p but may need reduction at the
	   new precision. A zero ball may also need its v reset to N. */
	if ( (oldN != PadicPrec(out) || oldexact != PadicIsExact(out))
	 && PadicIsReduced(out) ) {
		PadicReduction(out) = PadicUnitIsZero(out) ? PADIC_UNKNOWN : PADIC_NORMALIZED;
	}
}
/*
 		#] PadicApplyCaps :
 		#[ PadicReduceGeneral :

	Reduce a normalized value at its stored precision or, when caps is
	set, at the precision allowed for a new result.

	An exact nonzero unit with d base-p digits stays exact if d <= R and
	v+d <= A for the enabled caps. Otherwise retain just the digits below
	N. When v >= N no digits survive and the result is O(p^N).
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
		/* The sign consumes no digits in the exact-fit test. */
		fmpz_abs(pauxtmp,PadicUnit(out));
		digits = fmpz_flog(pauxtmp,PadicPrime)+1;
		/* A relative-only context does not need the potentially huge v+d sum. */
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
*/
static inline int PadicPositiveIntegerUnit(const PADIC_VALUE *value)
{
	const fmpz *unit = PadicUnit(value);
#if defined(COEFF_IS_MPZ) && !defined(WINDOWS)
	/* Only large FLINT integers need a separate sign query. */
	return((COEFF_IS_MPZ(*unit) ? fmpz_sgn(unit) : *unit) > 0);
#else
	return(fmpz_sgn(unit) > 0);
#endif
}
/*
 		#] PadicPositiveIntegerUnit :
 		#[ PadicUnitInRange :

	Test whether a positive unit is below p^k without building the power.
	For a word-sized prime, compare bit lengths first. If p is close to
	a power of two b, Bernoulli's inequality gives a tighter lower bound
	(b-k*(b-p))*b^(k-1). Only equal bit lengths require a comparison of
	the leading bits.

	Return value:
	    1   The unit is below p^k.
	    0   The bound is inconclusive. Use general reduction.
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

	Keep stored precision and exactness. Skip reduction for a unit already
	marked as reduced. For a word-sized prime, a positive unit in range
	needs only a divisibility check if normalization is unknown.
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

	Normalize before applying the relative cap, since removing factors
	of p raises v. Once the caps have been applied, any further reduction
	uses the resulting precision.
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

	Use caps = 0 to preserve the precision of a stored operand or an
	already capped intermediate value. Use caps = 1 to apply the active
	caps to a new result.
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

	Align the units at the smaller valuation and keep the smaller finite
	bound. Equal valuations can cancel leading digits, so normalize the
	sum before applying the relative cap.

	With unequal valuations the lower nonzero unit fixes the valuation.
	Skip a distant higher term if it cannot affect the retained digits.
	For two exact inputs, first rule out cancellation that could make the
	sum fit exactly. For example, 342 - 7^3 fits even a one-digit cap.
*/
static void PadicAdd(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x, const PADIC_VALUE *y)
{
	const PADIC_VALUE *low = x, *high = y;
	slong gap, limit, digits;
	const fmpz *power;
	if ( out == x || out == y ) {
		/* Move the aliased input aside and give out a fresh unit.
		   This preserves the input without copying its digits. */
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
	PadicReduction(out) = PADIC_UNKNOWN;
	PadicSubExponent(&gap,PadicVal(high),PadicVal(low));
	if ( !PadicIsExact(out) && gap && PadicVal(high) >= PadicPrec(out) ) {
		fmpz_set(PadicUnit(out),PadicUnit(low));
		PadicReduce(BHEAD out,1);
		return;
	}
	if ( gap && !PadicUnitIsZero(low) ) {
		fmpz_set(PadicUnit(out),PadicUnit(low));
		/* Apply the caps provisionally to see whether the higher term
		   can affect any retained digit. */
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
			/* Keep one extra bit to allow for cancellation near the cutoff. */
			digits = (slong)fmpz_bits(PadicUnit(low))+1;
			if ( gap > limit && gap > digits ) {
				PadicReduce(BHEAD out,0);
				return;
			}
			/* Both inputs are exact. Restore exactness to test whether
			   the full sum fits the caps after cancellation. */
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

	Fast path for multiplication by -1 in MulRatToPadic. For a reduced
	finite nonzero unit u, one subtraction gives M-u modulo M = p^(N-v).
	If a tighter cap makes u >= M, reduce u first. Other cases use
	PadicMulSi.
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

	Shift u by the same amount as the modulus d. Return 1 if the shifted
	operand fits in n limbs and is below d, or 0 to use general reduction.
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

	Cache M = p^width and its precomputed inverses for repeated products.
	For several limbs, shift M until the top bit is set so division can
	estimate quotient limbs from the leading bits.

	Return value:
	    1   The worker's multiplication buffer is ready.
	    0   The power exceeds the size limit.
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
		/* Keep the cache invalid until the modulus and inverses agree. */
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

	Multiply positive units modulo the cached M = p^(prec-val).
	PadicDivReduced reuses this product by passing the inverse of the
	divisor's magnitude as the second factor.

	With a single-limb multiplier, the product of a residue and that
	multiplier has at most one quotient limb. One division step therefore
	suffices. For larger operands use the full precomputed inverse.

	Neither unit is divisible by p, so the residue r is nonzero and the
	negative product has residue M-r.

	Return value:
	    1   Reduced product stored in out.
	    0   An operand failed the range check. Leave out unchanged.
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
		/* With a < d the quotient fits one limb. Keep the remainder in a. */
		a[n] = mpn_mul_1(a,a,n,fmpz_get_ui(u2));
		flint_mpn_divrem_preinv1(q,a,n+1,d,n,aux->mulinv);
	}
	else {
		if ( !PadicMulLimbs(b,u2,n,norm,d) ) {
			return(0);
		}
		/* The output must be disjoint from both inputs. */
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

	Fast path for PadicMul and PadicMulSi when both units are reduced
	and nonzero and at least one operand is finite.

	Neither unit contributes a factor of p, so the valuations simply add.
	Apply the caps first and compute the residue directly to avoid a
	separate reduction of the full product.

	Fall back if no digits survive, the width overflows, the modulus
	exceeds the size limit or either unit is too large for the modulus.

	Return value:
	    1   Reduced product stored in out.
	    0   Use ordinary multiplication and reduction. Leave out unchanged.
*/
static int PadicMulReduced(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y, slong val, slong prec)
{
	const fmpz *ux = PadicUnit(x), *uy = PadicUnit(y);
	slong width, bound;
	int negative = 0;
	if ( !PadicIsReduced(x) || !PadicIsReduced(y)
	 || (!PadicIsExact(x) && !PadicPositiveIntegerUnit(x))
	 || (!PadicIsExact(y) && !PadicPositiveIntegerUnit(y)) ) {
		return(0);
	}
	if ( PadicSettings->has_absolute && prec > PadicSettings->absolute ) {
		prec = PadicSettings->absolute;
	}
	/* Like PadicApplyCaps, check v+R for overflow even if A is tighter. */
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
		fmpz_neg(pauxtmp,ux);
		ux = pauxtmp;
		negative = 1;
	}
	else if ( fmpz_sgn(uy) < 0 ) {
		fmpz_neg(pauxtmp,uy);
		uy = pauxtmp;
		negative = 1;
	}
	return(PadicMulModular(BHEAD out,ux,uy,negative,val,prec));
}
/*
 		#] PadicMulReduced :
 		#[ PadicMul :

	Valuations add. Each finite operand contributes its error bound shifted
	by the other valuation, giving min(Nx+vy, Ny+vx) when both are finite.
	A zero ball contributes v = N. Exact zero makes the product exact zero.
*/
static void PadicMul(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y)
{
	int xexact = PadicIsExact(x), yexact = PadicIsExact(y);
	int normalized = PadicIsNormalized(x) && PadicIsNormalized(y);
	slong val, prec = 0, other;
	if ( PadicIsExactZero(x) || PadicIsExactZero(y) ) {
		PadicZero(out);
		return;
	}
	PadicAddExponent(&val,PadicVal(x),PadicVal(y));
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

	Multiply by a signed machine integer without importing a FORM rational.
	For nonzero c = m*p^k with m coprime to p, shift v and any finite N
	by k, then multiply the unit by m. A prime wider than one limb cannot
	divide a nonzero machine integer.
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
	/* A product of nonzero normalized units stays normalized. */
	PadicReduction(out) = !PadicUnitIsZero(out) && normalized ? PADIC_NORMALIZED : PADIC_UNKNOWN;
	PadicReduce(BHEAD out,1);
}
/*
 		#] PadicMulSi :
 		#[ PadicDivWord :

	Fast path for division by a one-word divisor d > 1 coprime to
	M = p^width. Inverting M modulo d keeps the cached inverse in
	one word even when M is large.

	Choose c = -u*M^(-1) mod d in [0,d). Then d divides u+c*M and
	(u+c*M)/d represents u/d modulo M. For u = 20, M = 49 and d = 9,
	we get c = 4 and (20+4*49)/9 = 24.

	If 0 <= u < M, the quotient is already in [0,M). Otherwise the
	caller must reduce it modulo M. The output may alias u.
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

	Fast path for PadicDiv when the numerator unit is nonzero and at
	least one operand is finite. The quotient must be finite, so skip
	the test for exact divisibility and work modulo M = p^(prec-val).

	Reduce the numerator modulo M as needed. For a one-word divisor, add
	a multiple of M to make division exact. For larger divisors, reuse
	the cached inverse when the divisor magnitude and width match.

	The caller supplies separate storage for out and a nonzero divisor.
	Fall back for a zero numerator unit, no retained digits, a width
	that overflows or a modulus beyond the size limit.

	Return value:
	    1   Reduced quotient stored in out.
	    0   Use general division. Leave out unchanged.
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
	/* Like PadicApplyCaps, check v+R for overflow even if A is tighter. */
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
	/* Reduction modulo M accounts for the numerator's sign. If we use
	   its magnitude instead, restore the sign on the final residue. */
	if ( fmpz_cmpabs(ux,M) >= 0 ) {
		fmpz_mod(pauxtmp,ux,M);
		ux = pauxtmp;
	}
	else if ( fmpz_sgn(ux) < 0 ) {
		fmpz_neg(pauxtmp,ux);
		ux = pauxtmp;
		negative = 1;
	}
	if ( fmpz_sgn(uy) < 0 ) {
		negative ^= 1;
	}
	if ( !fmpz_abs_fits_ui(uy) ) {
		if ( aux->divexponent != width || fmpz_cmpabs(aux->divunit,uy) != 0 ) {
			/* If inversion fails, the new divisor must never be
			   paired with the old inverse. */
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
	/* Use out as scratch to pass a nonnegative value to fmpz_get_ui. */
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

	Subtract valuations and retain the smaller available relative precision.
	For v = vx-vy the finite bounds are Nx-vy and v+(Ny-vy).

	Check the divisor even for a zero numerator. An exact zero divisor
	gives a division by zero error. A zero ball leaves too little
	precision to rule out zero.

	Exact division of the units can preserve exactness. Otherwise compute
	the quotient modulo p^(N-v) at the capped precision. For example,
	3/2 modulo 7^2 is 26 because 2*26 = 3 + 49.
*/
static void PadicDiv(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y)
{
	int xexact = PadicIsExact(x), yexact = PadicIsExact(y);
	int normalized = PadicIsNormalized(x) && PadicIsNormalized(y);
	slong val, prec = 0, other, width;
	const fmpz *uy = PadicUnit(y), *modulus;
	if ( out == x || out == y ) {
		/* Move the aliased input aside and give out a fresh unit.
		   This preserves the input without copying its digits. */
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
		PadicZero(out);
		return;
	}
	PadicSubExponent(&val,PadicVal(x),PadicVal(y));
	if ( !xexact ) {
		PadicSubExponent(&prec,PadicPrec(x),PadicVal(y));
	}
	if ( !yexact ) {
		PadicSubExponent(&other,PadicPrec(y),PadicVal(y));
		PadicAddExponent(&other,other,val);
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
		fmpz_abs(pauxtmp,uy);
		if ( fmpz_sgn(uy) < 0 ) {
			fmpz_neg(PadicUnit(out),PadicUnit(out));
		}
		PadicDivWord(BHEAD PadicUnit(out),PadicUnit(out),fmpz_get_ui(pauxtmp),
			modulus,width);
	}
	else {
		fmpz_invmod(pauxtmp,uy,modulus);
		fmpz_mul(PadicUnit(out),PadicUnit(out),pauxtmp);
	}
	/* The residue of a p-adic unit is nonzero and again a p-adic unit. */
	fmpz_mod(PadicUnit(out),PadicUnit(out),modulus);
	PadicReduction(out) = PADIC_REDUCED;
}
/*
 		#] PadicDiv :
 		#[ PadicInv :

	Divide exact one by x so the precision caps apply only to the inverse.
	For x = u*p^v + O(p^N) with nonzero unit u, inversion changes v to -v
	and preserves N-v relative digits. The bound before caps is N-2*v.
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

	Multiply by an exact factor y. Its valuation shifts both v and any
	finite N of x. Leave the unit unreduced so a subsequent division can
	use the full product before rounding.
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
	/* A product of nonzero normalized units stays normalized. */
	PadicReduction(out) = PadicUnitIsZero(out) ? PADIC_UNKNOWN : PADIC_NORMALIZED;
}
/*
 		#] PadicMulUncapped :
  	#] Value arithmetic :
  	#[ FORM rational extensions :
	A FORM rational can have a denominator coprime to p. Keep this factor
	separate until division so the p-adic unit remains an integer.
 		#[ FormRatToFmpz :

	The signed length gives the sign and the padded width of each half
	of the FORM coefficient. Strip padding before importing the integers.
	Store the fraction in lowest terms with a positive denominator.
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

	Move all powers of p into the numerator's valuation. For p = 7,
	5/98 becomes (5*7^-2)/2. Both parts are exact.

	Return value:
	    0   The rational is num alone. Leave den unchanged.
	    1   Divide num by the remaining denominator in den.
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

	Fast path for MulRatToPadic with a one-word fraction a/d. Reading
	a and d directly avoids constructing separate p-adic values for them.

	For a reduced finite nonzero unit u, require that p divides neither
	a nor d and that the caps preserve N. Any common factor of a and d
	is then invertible modulo M = p^(N-v), so it need not be cancelled.

	Choose c = -a*u*M^(-1) mod d in [0,d) so d divides a*u+c*M.
	For a < d the quotient (a*u+c*M)/d is below 2*M, so at most one
	subtraction is needed.

	Return value:
	    1   Reduced result stored in out with the original v and N.
	    0   Use general rational arithmetic. Leave out unchanged.
*/
static int PadicMulSmallRat(PHEAD PADIC_VALUE *out,
	const PADIC_VALUE *in, const UWORD *formrat, WORD nrat)
{
	const slong hi = INT64_MAX;
	const slong v = PadicGetVal(in), N = PadicGetPrec(in);
	const fmpz *u = PadicGetUnit(in), *M;
	fmpz *x = pauxtmp;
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
	/* The general path can cap N before computing a width that overflows. */
	if ( v < 0 && N > hi+v ) {
		return(0);
	}
	width = N-v;
	/* Leave changes to N and overflow of v+R to the general path. */
	if ( PadicSettings->has_absolute && N > PadicSettings->absolute ) {
		return(0);
	}
	if ( PadicSettings->has_relative && ( v > hi-PadicSettings->relative
	 || width > PadicSettings->relative ) ) {
		return(0);
	}
	/* If d divides u, exact division avoids building a new modulus. */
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
	The active prime and caps are shared. Each thread, including each sort
	helper, owns its temporaries and caches for the life of the context.
	Replacing the context invalidates all powers and inverses at once.
 		#[ InitPadicAux :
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
	aux->reconstructionWarned = 0;
}
/*
 		#] InitPadicAux :
 		#[ ClearSinglePadicAux :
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

	Validate the decimal prime, enabled caps and zero-ball policy before
	replacing the active context. Powers of p are computed on demand.

	Return value:
	    0   New settings and thread-local storage installed.
	    1   Invalid request. The previous context is unchanged.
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
		if ( PadicActive ) {
			ClearPadicSystem();
		}
		/* Store a long prime after the settings in the same allocation.
		   Each FLINT limb needs at most two FORM words. */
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

	Change only the policy for zero balls. Reuse the active context and
	worker caches and leave stored expressions untouched.

	Return value:
	    0   Mode set to retain (0) or discard (1) zero balls.
	    1   No active context.
	    2   Invalid mode.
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
	if ( AO.padicspace ) {
		M_free(AO.padicspace,"padicspace");
		AO.padicspace = 0;
	}
	AO.padicsize = 0;
}
/*
 		#] ClearPadicSystem :
 		#[ PadicProduct :

	Keep a separate running product for each nesting depth of Normalize.
	Slots persist across terms, so unpack the first factor to reset the
	slot. Growing the array moves the slots. Reacquire the pointer after
	a nested call.
*/
static PADIC_VALUE *PadicProduct(PHEAD0)
{
	PADIC_AUX *aux = PadicAux;
	if ( AT.NormDepth > aux->nproducts ) {
		LONG i, n = AT.NormDepth;
		PADIC_VALUE *products = Malloc1(n*sizeof(PADIC_VALUE),"PADIC_AUX products");
		if ( aux->nproducts > 0 ) {
			/* The new slots take ownership of the FLINT units.
			   Free the old array without clearing the units. */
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
	The argument count distinguishes the two coefficient forms.
	    padic_(p,v,u)     represents u*p^v exactly.
	    padic_(p,v,N,u)   represents u*p^v + O(p^N).
	Input may use ordinary integers for u. Arithmetic packs u as a LIMBS
	object in a one-term argument with coefficient 1/1. The first payload
	word holds the sign and reduction state. The remaining words hold the
	magnitude, least significant first. Zero has one unsigned zero word.
 		#[ GetPadicInteger :

	Write the magnitude in FORM words and return the signed word count.
	A negative input becomes positive. For large positive inputs read
	GMP limbs directly, splitting each into two words.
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

	Import a signed word count and an unsigned magnitude. Pair words in
	a bounded stack buffer for medium-sized inputs and leave larger ones
	to the shared conversion routine.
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

	Recognize a term containing only a LIMBS object and coefficient 1/1.
	The payload format depends on the enclosing function.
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
*/
LONG PadicLimbCapacity(LONG count)
{
	return(count+PADICLIMBHEAD);
}
/*
 		#] PadicLimbCapacity :
 		#[ ExpandPadicArgument :

	Expand a packed unit to an ordinary integer argument for matching
	and output. Use the short form when possible. Return the length in
	words, also when out is NULL for a size query. For a write, the
	caller must provide that space and ensure the length fits in a WORD.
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

	Fast path for TestPadic when p, v and N are short and the unit is
	short or packed. Fixed offsets avoid walking the argument list.
	A miss requires the full argument checks.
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

	Check the three- or four-argument layout even when arithmetic is
	inactive. Require p > 1 here. Context setup checks primality.
	Arithmetic checks the active prime and reduces the unit, trusting
	the reduction flags set when the unit was packed.

	Return value:
	    1   Recognized p-adic coefficient.
	    0   Treat the function as an ordinary function.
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
	/* The valuation must fit a signed LONG. */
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
		/* N can be negative, zero or positive. */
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

	/* Accept an ordinary integer or a packed unit. */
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

	An active context requires the stored prime to match its prime.
	A mismatch is fatal even if the unit needs no arithmetic.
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

	Read a recognized coefficient into an initialized value. Check the
	prime before decoding and leave reduction to the caller.
*/
static void UnpackPadic(PADIC_VALUE *out, WORD *fun)
{
	CheckPadicPrime(fun);
	UnpackCheckedPadic(out,fun);
}
/*
 		#] UnpackPadic :
 		#[ UnpackCheckedPadic :

	The caller has already checked the prime or packed the value with it.
	Only a packed unit carries reduction information.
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
	NEXTARG(f);

	/* Argument lengths vary, so walk them to distinguish the two valid forms. */
	arg = fun+FUNHEAD;
	while ( arg < fun+fun[1] ) {
		nargs++;
		NEXTARG(arg);
	}
	exact = nargs == 3;

	if ( *f == -SNUMBER ) {
		v = (slong)f[1];
		f += 2;
	}
	else {
		x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
		v = (slong)((f[ARGHEAD+5] < 0) ? ULongToLong(-x) : ULongToLong(x));
		f += *f;
	}

	/* Only the finite form stores N. */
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
	PadicSetStoredFields(out,v,N,exact);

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

	Compute the function length before exporting any limbs. Reserve space
	for the term length and the outer coefficient 1/1.

	Return value:
	    > 0          Function length in words.
	    PADIC_SIZE   The length exceeds WORD or MaxTermSize limits.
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

	Pack a reduced value with the active prime. The caller supplies the
	space. Exporting a negative unit moves its sign into the control
	word and leaves the input unit positive.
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
	t++; /* fun[1] (function length) is filled at the end. */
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

	A retained zero ball carries precision into subsequent sums.

	Return value:
	    0   Coefficient packed into out.
	    1   Exact zero or a discarded zero ball. The caller must
	        remove the term.
*/
static int PadicResult(WORD *out, PADIC_VALUE *value)
{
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

	Let ReducePadic reuse a packed coefficient without decoding its unit.
	Locate the unit, count the arguments and check the reduction state
	in the control word. Ordinary integer arguments carry no such state.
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
*/
static int UnitIsZeroPadic(const WORD *unit)
{
	return(unit[ARGHEAD+2] == PADICLIMBHEAD+1
	 && unit[ARGHEAD+1+PADICLIMBHEAD] == 0);
}
/*
 		#] UnitIsZeroPadic :
 		#[ ConvertPadicLimbs32 :

	Convert the magnitude between 16- and 32-bit words. Copy the control
	word separately. A NULL output requests only the converted size.

	Return value:
	    > 0   Length in target words, including the header.
	     -1   Invalid word width or malformed payload.
	     -2   The result exceeds the target length or capacity.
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
	if ( (uint32_t)in[LIMBHEAD] & ~(PADIC_NEGATIVE|PADIC_STATE_MASK)
	 || (in[LIMBHEAD] & PADIC_STATE_MASK) == PADIC_STATE_MASK ) {
		return(-1);
	}
	n = (LONG)in[1]-PADICLIMBHEAD;
	if ( in[1] > (sourcebits == 16 ? INT16_MAX : INT32_MAX) ) {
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
		out[LIMBHEAD] = in[LIMBHEAD]; /* Keep the control word separate. */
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
	These operations use an active context and recognized coefficients.
	Reduce stored inputs at their own precision and apply the active caps
	to new arithmetic results. For operations returning an integer, the
	caller uses the following convention.
	Return value:
	    0   Keep the packed coefficient or running product.
	    1   Remove the term because the result is exact zero or a
	        discarded zero ball.
 		#[ ReducePadic :

	Normalize has already checked the prime. A reduced coefficient can
	be copied directly unless the zero policy removes the term.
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
		/* Restore the function type while preserving the other header words. */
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

	Compute x + a/d as (d*x + a)/d to keep the rational exact through
	the addition. The remaining denominator d is coprime to p, so scaling
	by d preserves the valuation and finite bound. Leave d*x uncapped
	until the addition.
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

	Scale a checked coefficient or, if infun is NULL, the running product.
	Handle single-word integers directly before splitting a general
	rational into numerator and denominator.
*/
int MulRatToPadic(PHEAD WORD *outfun, WORD *infun, UWORD *formrat, WORD nrat)
{
	PADIC_VALUE *in;
	if ( infun ) {
		in = paux1;
		UnpackCheckedPadic(in,infun);
	}
	else {
		in = PadicProduct(BHEAD0);
	}
	PadicReduce(BHEAD in,0);
	if ( ( nrat == 3 || nrat == -3 ) && formrat[1] == 1 ) {
		if ( nrat < 0 && formrat[0] == 1 ) {
			PadicNeg(BHEAD paux3,in);
		}
		else {
			PadicMulSi(BHEAD paux3,in,nrat < 0 ? -(slong)formrat[0] : (slong)formrat[0]);
		}
		return(PadicResult(outfun,paux3));
	}
	/* Try the short fraction before importing both integers. */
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

	Normalize multiplies factors in place to avoid converting each
	intermediate product to and from a padic_ function. Only the final
	product must fit in a term since a later factor can shrink it.

	Start with first if supplied, otherwise continue the product at this
	normalization depth. Apply the caps and zero policy after each factor.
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
	if ( PadicIsExactZero(product)
	 || (PadicSettings->discard && PadicIsZeroBall(product)) ) {
		return(1);
	}
	return(0);
}
/*
 		#] MulPadicProduct :
 		#[ PackPadicProduct :
*/
void PackPadicProduct(PHEAD WORD *out)
{
	PackPadic(out,PadicProduct(BHEAD0));
}
/*
 		#] PackPadicProduct :
 		#[ DivPadic :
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

	For a rational factor a/d, compute (a*x)/(d*y) with x = 1 when the
	numerator is absent. Even a zero numerator requires checking y.

	Leave both products uncapped so division can cancel common factors.
	For example, (5*6)/3 gives exact 10 before caps without rounding 5/3.
	Normalize consumes a/d once and uses the capped quotient as the
	numerator for the next denominator factor.
*/
int DivPadicWithRat(PHEAD WORD *outfun, WORD *numerator, WORD *denominator,
	UWORD *formrat, WORD nrat)
{
	PADIC_VALUE *num, *den;
	int hasden = PadicSetFormRat(BHEAD paux3,paux2,formrat,nrat);
	if ( numerator ) {
		UnpackPadic(paux1,numerator);
		PadicReduce(BHEAD paux1,0);
		PadicMulUncapped(paux1,paux1,paux3);
		num = paux1;
		den = paux3;
	}
	else {
		num = paux3;
		den = paux1;
	}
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
*/
int InvPadic(PHEAD WORD *outfun, WORD *fun)
{
	UnpackPadic(paux2,fun);
	PadicReduce(BHEAD paux2,0);
	PadicInv(BHEAD paux3,paux2);
	return(PadicResult(outfun,paux3));
}
/*
 		#] InvPadic :
  	#] Packed operations :
  	#[ Rational reconstruction :
 		#[ ReconstructPadic :

	Convert a recognized coefficient to a FORM rational. Exact values
	only need the factor p^v. A zero ball gives the candidate zero.

	For a finite nonzero value, reconstruct a/b from u modulo p^(N-v).
	Cancelling a common factor of p can lose digits, so check that b is
	coprime to p and b*u agrees with a modulo the full power. Then apply
	p^v. A matching candidate need not be the original rational.

	A prime mismatch is fatal, as are range and storage errors during
	reduction of the stored value. The caller handles later failures.

	Return value:
	     0   Coefficient written to out with signed length in *nratout.
	    -1   Reconstruction failed or the numbers need more local storage.
	         The caller keeps the original coefficient.
*/
static int ReconstructPadic(PHEAD UWORD *out, WORD *nratout, WORD *fun)
{
	fmpz_t modulus, ppower;
	UWORD *u, *mod, *formpower;
	WORD nu, nmod, npower, nred, i;
	slong v, N, modexp;
	int retval = -1;

	UnpackPadic(paux1,fun);
	PadicReduce(BHEAD paux1,0);
	v = PadicGetVal(paux1);
	N = PadicGetPrec(paux1);
	if ( PadicIsExact(paux1) ) {
		WORD nnum, nden, length;
		ulong exponent = v < 0 ? (ulong)0-(ulong)v : (ulong)v;
		if ( !PadicPowerFits(exponent,AM.MaxTal) ) {
			return(-1);
		}
		fmpz_set(pauxnum,PadicGetUnit(paux1));
		fmpz_one(pauxden);
		fmpz_pow_ui(pauxtmp,PadicPrime,exponent);
		if ( v < 0 ) {
			fmpz_mul(pauxden,pauxden,pauxtmp);
		}
		else {
			fmpz_mul(pauxnum,pauxnum,pauxtmp);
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
		/* The signed word count preserves the sign of the numerator. */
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

	if ( (fmpz_bits(PadicGetUnit(paux1))+BITSINWORD-1)/BITSINWORD
	 > (ulong)AM.MaxTal ) {
		goto ClearAndReturn;
	}
	nu = PadicGetUnitWords(paux1,(WORD *)u);

	fmpz_pow_ui(modulus,PadicPrime,(ulong)modexp);
	if ( (fmpz_bits(modulus)+BITSINWORD-1)/BITSINWORD > (ulong)AM.MaxTal ) {
		goto ClearAndReturn;
	}
	nmod = flint_fmpz_get_form(modulus,(WORD *)mod);

	/* Reduction and the zero check guarantee 0 < u < p^(N-v). */
	if ( nu == 1 && nmod == 1
	 && u[0] <= (UWORD)WORD_MAX_VALUE
	 && mod[0] <= (UWORD)WORD_MAX_VALUE ) {
		WORD num, den;

		if ( MakeRational((WORD)u[0],(WORD)mod[0],&num,&den) ) {
			goto ClearAndReturn;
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
	/* Check the candidate after cancelling common factors. */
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
	Readable output uses the stored precision. AO owns the reusable text
	buffer. Each call to PrintPadic can replace its contents.
 		#[ EnsurePadicPrintBuffer :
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

	Bound the space for each digit, prime and exponent, plus the final
	O(p^N). Return 0 on success or PADIC_SIZE on size overflow.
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
		EnsurePadicPrintBuffer((size_t)ncoeffs*per+suffix);
	}
	return(0);
}
/*
 		#] AllocatePadicPrintBuffer :
 		#[ AppendPadicText :

	Reserve one byte for the caller's terminator and silently discard
	any text that does not fit.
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

	Extract base-p digits from a copy x of u. Subtracting d = x mod p
	makes the division x = (x-d)/p exact. Digit j multiplies p^(v+j).
	For 0 < u < p^(N-v), each exponent lies in [v,N) and cannot overflow.

	Skip zero digits and omit the power at exponent zero. For example,
	u = 50 and v = -1 at p = 7 give 1*7^-1 + 1*7^1 before the O(p^N) term.

	Return value:
	    1   Series formatted in out.
	    0   The unit is nonpositive. Leave out unchanged.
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

	Return the number of characters in AO.padicspace, or zero to let
	the caller print the function normally. Exact values retain their
	signed unit. A zero ball prints only its precision bound.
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
		/* Trailing unknown digits do not require space for the entire cap. */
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
	The compiler records each conversion for execution on individual
	terms. Compilation returns 0 on success or 1 after a diagnostic.
	ToPadic and PadicToRat require an active context. FromPadic only
	exposes the stored arguments.
 		#[ CoToPadic :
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

	The target must be a declared regular function distinct from padic_.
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

	Replace the rational coefficient by a terminal padic_ followed by
	1/1. Leave an existing p-adic coefficient with outer factor +1 intact.
	Pass surviving terms to Generator with the workspace above the term.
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

	if ( ncoef == 3 && t[-2] == 1 && t[-3] == 1 ) {
		t = term + 1;
		while ( t < tstop ) {
			if ( *t == PADICFUN && (t+t[1] == tstop) && TestPadic(t) ) {
				CheckPadicPrime(t);
				return(Generator(BHEAD term,level));
			}
			t += t[1];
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
	/* Include the existing monomial and the new outer coefficient. */
	length = PadicPackedSize(result);
	if ( length < 0 || tstop-term+length+3 > AM.MaxTer/(LONG)sizeof(WORD) ) {
		PadicError(PADIC_SIZE);
	}
	if ( PadicResult(tstop,result) ) {
		return(0);
	}
	tstop += tstop[1];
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

	Reconstruct only a terminal padic_ with outer coefficient +1 or -1.
	Restore the outer sign on success. A failed reconstruction leaves the
	term intact and a reconstructed zero removes it.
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
			/* Clearing warnflag limits the process to one warning.
			   On its first failure each worker sets reconstructionWarned
			   so later failures can skip the lock. */
			if ( !PadicAux->reconstructionWarned ) {
				MLOCK(ErrorMessageLock);
				if ( warnflag ) {
					MesPrint("%w Warning: p-adic coefficient could not be reconstructed in PadicToRat");
					warnflag = 0;
				}
				MUNLOCK(ErrorMessageLock);
				PadicAux->reconstructionWarned = 1;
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

	Copy the term into the workspace, replacing each recognized padic_
	at this level by the target function with ordinary integer arguments.
	Leave nested occurrences for their own execution level. Copying the
	stored fields requires neither an active context nor a prime match.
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
	With p-adic arithmetic active, Compare1 treats a trailing padic_ as
	a coefficient so terms with the same monomial compare equal. It
	clears the thread-local bit mask AT.SortPadicMode before each
	comparison. For like terms, the mask selects how to add coefficients.

	    0   No p-adic addition.
	    1   First coefficient p-adic, second rational.
	    2   First coefficient rational, second p-adic.
	    3   Both coefficients p-adic.

	Each set bit marks a valid padic_ offset for the corresponding term.
	AddWithPadic and MergeWithPadic use only those offsets, then clear
	the mask and both offsets.
 		#[ TestSortPadic :

	Save the coefficient offset during Compare1 so addition and merging
	can find it without scanning the term again. Use which = 0 for the
	first term and which = 1 for the second. With no active context,
	return the recognition result without saving an offset.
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
*/
static inline WORD *PadicSortCoefficient(PHEAD WORD *term, int which)
{
	return(term+PadicAux->sortposition[which]);
}
/*
 		#] PadicSortCoefficient :
 		#[ AddWithPadic :

	Add coefficients of like terms. Reuse an input term when the packed
	sum fits, otherwise allocate space in the sort buffer. The buffer may
	move, so the caller must use the updated pointers.

	Return value:
	    1   *ps1 points to the sum and *ps2 is cleared.
	    0   The sum cancels or is discarded, or arithmetic is inactive.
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

	Combine like terms during patch merging. Keep the end of the first
	term fixed and move its start to accommodate the new coefficient.

	Return value:
	    1   *interm1 points to the sum.
	    0   No term to keep, or arithmetic is inactive.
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
			/* Write backwards from the end of term1 to close the gap. */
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
			/* Grow term1 by moving its start back by jj words. */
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
