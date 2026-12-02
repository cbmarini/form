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
  	#[ Includes: padic.c
*/
#include "form3.h"
#include <stdio.h>
#include <string.h>

/*
 * FLINT's padic mpq conversion API requires gmp.h to be included before
 * flint headers.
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
#include <flint/padic.h>
#include <flint/ulong_extras.h>

#if defined(WINDOWS)
// Redefine WORD here to match form3.h.
#undef WORD
#define WORD FORM_WORD
#endif

/*
	FORM keeps a single active p-adic context per run:
	- prime p
	- independently enabled absolute/relative caps and retain/discard mode
	The context is configured by #StartPadic / #EndPadic.

	The internal `padic_` function stores p explicitly.
	Its prime must match the active `PadicContext` before the coefficient
	is used in p-adic arithmetic.
*/
#define PadicActive            AC.activePadic
#define PadicPrecision         AC.activePadicPrecision
#define ActivePadicContext     AC.activePadicContext
typedef struct PADIC_SETTINGS_ {
	padic_ctx_t flint;
	LONG absolute, relative;
	int has_absolute, has_relative, discard;
} PADIC_SETTINGS;
#define PadicSettings ((PADIC_SETTINGS *)(ActivePadicContext))
#define PadicContext (PadicSettings->flint)

/* A rational unit is temporary only: stored exact padic_ functions have integer
   units. Keeping the power of p separate avoids enormous powers for large valuations. */
typedef struct PADIC_VALUE_ {
	fmpq_t unit;
	slong v, N;
	int exact;
} PADIC_VALUE;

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
	padic_t display;
	fmpq_t q1;
	fmpz_t prime, modulus;
	slong modulus_exponent;
} PADIC_AUX;

/*
	AT.padic_aux_ is allocated by StartPadicSystem() for all threads.
	When p-adics are not active this pointer is 0.
*/
#define PadicAux ((PADIC_AUX *)(AT.padic_aux_))
#define paux1 (&PadicAux->p1)
#define paux2 (&PadicAux->p2)
#define paux3 (&PadicAux->p3)
#define pauxq1 (PadicAux->q1)
#define pauxprime (PadicAux->prime)

static WORD GetPadicInteger(fmpz_t in, WORD *out);
static void SetPadicInteger(fmpz_t out, UWORD *in, WORD count);
static int TestNativePadicShape(const WORD *fun);
static void PadicError(int error) NORETURN;
static inline void PadicReduce(PHEAD PADIC_VALUE *out, int caps);
static void PadicSetRational(PADIC_VALUE *out, const fmpq_t in);
static const fmpz *CachedPadicModulus(PHEAD slong exponent);
static void PadicAdd(PHEAD PADIC_VALUE *out, const PADIC_VALUE *in1, const PADIC_VALUE *in2);
static int AddPadic(PHEAD WORD *outfun, WORD *in1, WORD *in2);
static int AddRatToPadic(PHEAD WORD *outfun, WORD *infun, UWORD *formrat, WORD nrat);
static inline void PadicReduceGeneral(PHEAD PADIC_VALUE *out, int caps);
static int PadicResult(WORD *out, PADIC_VALUE *value);

/*
 	#] Includes : 
  	#[ Context and auxiliary storage :
 		#[ InitPadicAux :

	Initializes one worker's rational units, display value and modulus cache.
	The state fields of p1, p2 and p3 are set by the operations that fill them.
	Each value carries its own precision, and powers are allocated only when
	requested.
*/
static void InitPadicAux(PADIC_AUX *aux)
{
	fmpq_init(aux->p1.unit); fmpq_init(aux->p2.unit); fmpq_init(aux->p3.unit);
	padic_init(aux->display);
	fmpq_init(aux->q1);
	fmpz_init(aux->prime); fmpz_init(aux->modulus);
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
	fmpq_clear(aux->p1.unit); fmpq_clear(aux->p2.unit); fmpq_clear(aux->p3.unit);
	padic_clear(aux->display);
	fmpq_clear(aux->q1);
	fmpz_clear(aux->prime); fmpz_clear(aux->modulus);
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
	if ( AB == NULL || AB[0] == NULL ) return;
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
		settings = Malloc1(sizeof(PADIC_SETTINGS),"PadicContext");
		padic_ctx_init(settings->flint,prime,0,0,PADIC_SERIES);
		settings->has_absolute = hasA; settings->absolute = absolute;
		settings->has_relative = hasR; settings->relative = relative;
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
	if ( !PadicActive ) return(1);
	if ( discard != 0 && discard != 1 ) return(2);
	PadicSettings->discard = discard;
	return(0);
}
/*
 		#] SetPadicMode :
 		#[ ClearPadicSystem :

	Releases all runtime state associated with p-adic arithmetic, including:
	- per-thread aux buffers,
	- the FLINT context,
	- cached print buffer AO.padicspace.
*/
void ClearPadicSystem(void)
{
	ClearPadicAux();
	if ( PadicActive ) {
		padic_ctx_clear(PadicContext);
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
  	#] Context and auxiliary storage :
  	#[ Helpers :
 		#[ PadicError :

	Reports a fatal p-adic arithmetic error and terminates the run.
	error identifies an exponent range, coefficient size or divisor failure.
	The calling helper has already checked the condition; successful operations
	do not call this function. Message locking keeps worker diagnostics together.
*/
static void PadicError(int error)
{
	MLOCK(ErrorMessageLock);
	if ( error == PADIC_UNCERTAIN ) MesPrint("Insufficient precision for a possibly zero p-adic divisor.");
	else if ( error == PADIC_DIVZERO ) MesPrint("Division by zero in p-adic arithmetic.");
	else if ( error == PADIC_SIZE ) MesPrint("P-adic coefficient exceeds MaxTermSize.");
	else MesPrint("P-adic exponent or precision out of range.");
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
	const slong hi = FLINT_BITS == 64 ? INT64_MAX : INT32_MAX;
	const slong lo = -hi-1;
	if ( (b > 0 && a > hi-b) || (b < 0 && a < lo-b) ) PadicError(PADIC_RANGE);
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
	const slong hi = FLINT_BITS == 64 ? INT64_MAX : INT32_MAX;
	const slong lo = -hi-1;
	if ( (b < 0 && a > hi+b) || (b > 0 && a < lo+b) ) PadicError(PADIC_RANGE);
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
	ulong bits = fmpz_bits(PadicContext->p)-1;
	return(words > 0 && exponent <= (ulong)words*BITSINWORD/bits);
}
/*
 		#] PadicPowerFits :
 		#[ PadicCopy :

	Copies the unit, valuation, finite bound and exactness flag from in to out.
	Both records must be initialized. The rational is copied into out's own
	FLINT storage; no mutable unit storage is shared between the records.
*/
static void PadicCopy(PADIC_VALUE *out, const PADIC_VALUE *in)
{
	fmpq_set(out->unit,in->unit);
	out->v = in->v; out->N = in->N; out->exact = in->exact;
}
/*
 		#] PadicCopy :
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
	 || !PadicPowerFits((ulong)exponent,AM.MaxTer/(LONG)sizeof(WORD)) ) return(NULL);
	if ( PadicAux->modulus_exponent != exponent ) {
		fmpz_pow_ui(PadicAux->modulus,PadicContext->p,(ulong)exponent);
		PadicAux->modulus_exponent = exponent;
	}
	return(PadicAux->modulus);
}
/*
 		#] CachedPadicModulus :
  	#] Helpers :
  	#[ Internal p-adic function format :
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
	Active arithmetic packs units as -SNUMBER or a private PADICLIMBS object
	in a one-term argument with coefficient 1/1. Its positive length
	is PADICLIMBHEAD+n; its signed count is +/-n, followed by n unsigned
	FORM limbs, least significant first. Zero uses -SNUMBER. Recognition and
	FromPadic do not require an active context.

		#] Explanations :
 		#[ GetPadicInteger :

	Converts a FLINT integer to the internal FORM integer encoding.
	On the supported limb layout, copy positive integers directly from a
	read-only GMP view. Small integers, negative integers and other layouts
	use the shared conversion, including its established sign handling.
*/
static WORD GetPadicInteger(fmpz_t in, WORD *out)
{
#if BITSINWORD == 32 && FLINT_BITS == 64 && GMP_NUMB_BITS == 64 && GMP_NAIL_BITS == 0 && defined(mpz_limbs_read)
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
		if ( out[count-1] == 0 ) count--;
		return(count);
	}
#endif
	return(flint_fmpz_get_form(in,out));
}
/*
 		#] GetPadicInteger :
 		#[ SetPadicInteger :

	Converts the internal FORM integer encoding to a FLINT integer.
	On the supported limb layout, combine at most 256 FORM words in a fixed
	128-limb (1 KiB) buffer. Other layouts and sizes use the shared conversion.
*/
static void SetPadicInteger(fmpz_t out, UWORD *in, WORD count)
{
#if BITSINWORD == 32 && FLINT_BITS == 64 && GMP_NUMB_BITS == 64 && GMP_NAIL_BITS == 0
	LONG n = count, i;
	if ( n < 0 ) n = -n;
	if ( n > 4 && n <= 256 ) {
		ulong limbs[128];
		while ( n > 0 && in[n-1] == 0 ) n--;
		if ( n > 4 ) {
			for ( i = 0; i < (n+1)/2; i++ ) {
				limbs[i] = (ulong)in[2*i];
				if ( 2*i+1 < n ) limbs[i] |= (ulong)in[2*i+1] << BITSINWORD;
			}
			fmpz_set_ui_array(out,limbs,(slong)((n+1)/2));
			if ( count < 0 ) fmpz_neg(out,out);
			return;
		}
	}
#endif
	flint_fmpz_set_form(out,in,count);
}
/*
 		#] SetPadicInteger :
 		#[ TestPadicLimbTerm :
*/
int TestPadicLimbTerm(const WORD *term)
{
	LONG n;
	if ( term[0] < PADICLIMBHEAD+5 || term[1] != PADICLIMBS ) return(0);
	if ( term[2] != term[0]-4 || term[3] == WORD_MIN_VALUE ) return(0);
	n = ABS(term[3]);
	if ( n == 0 || term[2] != PADICLIMBHEAD+n ) return(0);
	if ( (UWORD)term[PADICLIMBHEAD+n] == 0 ) return(0);
	return(term[term[0]-3] == 1 && term[term[0]-2] == 1
		&& term[term[0]-1] == 3);
}
/*
 		#] TestPadicLimbTerm :
 		#[ ExpandPadicArgument :
	Write a validated PADICLIMBS argument as an ordinary integer.
	Callers must provide enough output space and ensure the length fits in WORD.
*/
int ExpandPadicArgument(WORD *out, const WORD *arg)
{
	const WORD *limbs = arg+ARGHEAD+1+PADICLIMBHEAD;
	WORD count = arg[ARGHEAD+PADICLIMBHEAD];
	LONG n = ABS(count), size = ARGHEAD+2*n+2, i;
	*out++ = (WORD)size;
	*out++ = 0;
	FILLARG(out);
	*out++ = (WORD)(2*n+2);
	i = n; NCOPY(out,limbs,i);
	*out++ = 1;
	for ( i = 1; i < n; i++ ) *out++ = 0;
	*out = (WORD)(count < 0 ? -(2*n+1) : 2*n+1);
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
	if ( length < FUNHEAD+8 ) return(0);
	arg = fun+FUNHEAD;
	if ( arg[0] != -SNUMBER || arg[1] <= 1
	 || arg[2] != -SNUMBER || arg[4] != -SNUMBER ) return(0);
	arg += 6;
	if ( arg[0] == -SNUMBER ) return(length == FUNHEAD+8);
	if ( length < FUNHEAD+6+ARGHEAD+PADICLIMBHEAD+5
	 || arg[0] != length-FUNHEAD-6
	 || arg[ARGHEAD] != arg[0]-ARGHEAD ) return(0);
	return(TestPadicLimbTerm(arg+ARGHEAD));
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
	if ( TestNativePadicShape(fun) ) return(1);
	f = fun + FUNHEAD;
	fstop = fun + fun[1];
	nargs = 0;
	while ( f < fstop ) {
		nargs++;
		NEXTARG(f);
	}
	if ( (nargs != 3 && nargs != 4) || f != fstop ) return(0);

	f = fun + FUNHEAD;
	/* p: integer greater than 1. Matching the active prime is checked separately. */
	if ( *f == -SNUMBER ) {
		if ( f[1] <= 1 ) return(0);
		f += 2;
	}
	else {
		if ( *f < ARGHEAD+4 || f[*f-1] <= 0 ) return(0);
		nnum = (WORD)((f[*f-1]-1)/2);
		if ( nnum <= 0 ) return(0);
		if ( *f != ARGHEAD + 2*nnum + 2 ) return(0);
		if ( f[ARGHEAD] != 2*nnum + 2 ) return(0);
		if ( f[ARGHEAD+nnum+1] != 1 ) return(0);
		for ( i = 1; i < nnum; i++ ) {
			if ( f[ARGHEAD+nnum+1+i] != 0 ) return(0);
		}
		if ( (UWORD)f[ARGHEAD+1] <= 1 ) {
			for ( i = 1; i < nnum; i++ ) {
				if ( f[ARGHEAD+1+i] != 0 ) break;
			}
			if ( i == nnum ) return(0);
		}
		f += *f;
	}
	/* v: signed LONG argument */
	if ( *f == -SNUMBER ) {
		f += 2;
	}
	else {
		if ( *f != ARGHEAD+6 ) return(0);
		if ( ABS(f[ARGHEAD+5]) != 5 ) return(0);
		if ( f[ARGHEAD+3] != 1 ) return(0);
		if ( f[ARGHEAD+4] != 0 ) return(0);
		x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
		if ( x > (ULONG)LONG_MAX_VALUE+(f[ARGHEAD+5] < 0) ) return(0);
		f += *f;
	}
	if ( nargs == 4 ) {
		/* N: signed LONG argument.  FLINT supports absolute precision at,
		   above, and below O(p^0). */
		if ( *f == -SNUMBER ) {
			f += 2;
		}
		else {
			if ( *f != ARGHEAD+6 ) return(0);
			if ( ABS(f[ARGHEAD+5]) != 5 ) return(0);
			if ( f[ARGHEAD+3] != 1 ) return(0);
			if ( f[ARGHEAD+4] != 0 ) return(0);
			x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
			if ( x > (ULONG)LONG_MAX_VALUE+(f[ARGHEAD+5] < 0) ) return(0);
			f += *f;
		}
	}

	/* u: FORM integer or private wrapped limb-list. */
	if ( *f == -SNUMBER ) {
		f += 2;
	}
	else if ( *f > 0 && f[ARGHEAD] == *f-ARGHEAD && TestPadicLimbTerm(f+ARGHEAD) ) {
		return(1);
	}
	else {
		nnum = (WORD)((ABS(fstop[-1])-1)/2);
		if ( nnum <= 0 ) return(0);
		if ( *f != ARGHEAD + 2*nnum + 2 ) return(0);
		if ( f[ARGHEAD] != 2*nnum + 2 ) return(0);
		/* Denominator must be exactly 1. */
		f += ARGHEAD + nnum + 1;
		if ( f[0] != 1 ) return(0);
		for ( i = 1; i < nnum; i++ ) {
			if ( f[i] != 0 ) return(0);
		}
	}
	return(1);
}
/*
 		#] TestPadic :
 		#[ CheckPadicPrime :

	Checks the prime of a structurally valid padic_ against the active context.
	A mismatch is fatal. With no active context there is nothing to compare.
*/
void CheckPadicPrime(WORD *fun)
{
	WORD *f = fun + FUNHEAD;
	int matches;

	if ( !PadicActive ) return;
	if ( *f == -SNUMBER ) {
		matches = fmpz_equal_si(PadicContext->p,(slong)f[1]);
	}
	else {
		WORD nnum = (WORD)((f[*f-1]-1)/2);
		GETIDENTITY

		flint_fmpz_set_form(pauxprime,(UWORD *)(f+ARGHEAD+1),nnum);
		matches = fmpz_equal(pauxprime,PadicContext->p);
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
	WORD *f, *arg;
	ULONG x;
	int nargs = 0;

	CheckPadicPrime(fun);
	/* The prime is already checked; f now advances through v, optional N, u. */
	f = fun + FUNHEAD;
	NEXTARG(f);

	/* Argument lengths vary, so walk them to distinguish the two valid forms. */
	arg = fun+FUNHEAD;
	while ( arg < fun+fun[1] ) {
		nargs++;
		NEXTARG(arg);
	}
	out->exact = nargs == 3;
	
	/* Decode v */
	if ( *f == -SNUMBER ) {
		out->v = (slong)f[1];
		f += 2;
	}
	else {
		x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
		out->v = (slong)((f[ARGHEAD+5] < 0) ? ULongToLong(-x) : ULongToLong(x));
		f += *f;
	}

	/* Only the finite form stores N; exact values leave it at an unused zero. */
	out->N = 0;
	if ( !out->exact ) {

		if ( *f == -SNUMBER ) {
			out->N = (slong)f[1];
			f += 2;
		}
		else {
			x = ((ULONG)(UWORD)f[ARGHEAD+2] << BITSINWORD) + (UWORD)f[ARGHEAD+1];
			out->N = (slong)((f[ARGHEAD+5] < 0) ? ULongToLong(-x) : ULongToLong(x));
			f += *f;
		}

	}

	/* Decode the integer unit into the numerator of the rational scratch value. */
	if ( *f == -SNUMBER ) {
		fmpz_set_si(fmpq_numref(out->unit),(slong)(f[1]));
	}
	/* An ordinary integer's term consists only of its coefficient. */
	else if ( f[ARGHEAD] == ABS(f[*f-1])+1 ) {
		WORD size = f[*f-1], nnum = (WORD)((ABS(size)-1)/2);
		while ( nnum && f[ARGHEAD+nnum] == 0 ) nnum--;
		SetPadicInteger(fmpq_numref(out->unit),(UWORD *)(f+ARGHEAD+1),
			(size < 0) ? -nnum : nnum);
	}
	else {
		/* Compact units store a signed limb count followed by the magnitude. */
		SetPadicInteger(fmpq_numref(out->unit),(UWORD *)(f+ARGHEAD+1+PADICLIMBHEAD),
			f[ARGHEAD+PADICLIMBHEAD]);
	}
	fmpz_one(fmpq_denref(out->unit));
}
/*
 		#] UnpackPadic :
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
	slong small;
	int i;
	if ( fmpz_cmp_ui(PadicContext->p,WORD_MAX_VALUE) <= 0 ) words += 2;
	else {
		limbs = (fmpz_bits(PadicContext->p)+BITSINWORD-1)/BITSINWORD;
		words += ARGHEAD+2*limbs+2;
	}
	for ( i = 0; i < (in->exact ? 1 : 2); i++ ) {
		slong value = i == 0 ? in->v : in->N;
		words += value >= WORD_MIN_VALUE && value <= WORD_MAX_VALUE ? 2 : ARGHEAD+6;
	}
	if ( fmpz_fits_si(fmpq_numref(in->unit))
	 && (small = fmpz_get_si(fmpq_numref(in->unit)),small >= WORD_MIN_VALUE && small <= WORD_MAX_VALUE) ) words += 2;
	else {
		limbs = (fmpz_bits(fmpq_numref(in->unit))+BITSINWORD-1)/BITSINWORD;
		words += ARGHEAD+1+PADICLIMBHEAD+limbs+3;
	}
	if ( words > WORD_MAX_VALUE || words+4 > (ulong)(AM.MaxTer/(LONG)sizeof(WORD)) ) return(PADIC_SIZE);
	return((int)words);
}
/*
 		#] PadicPackedSize :
 		#[ PackPadic :

	Writes a normalized padic value into fun using the active prime:
	- exact: padic_(p,v,u),
	- finite: padic_(p,v,N,u), including padic_(p,N,N,0) for a zero ball.
	The unit must be integral. Small fields use short arguments; large units
	use signed compact limbs. The caller must provide enough output space.
	PadicPackedSize checks the full padic_ function before any limbs are written.
*/
static void PackPadic(WORD *fun, PADIC_VALUE *in)
{
	WORD *t;
	LONG v, N, small;
	ULONG x;
	WORD *arg;
	WORD nnum, nabs, i;

	if ( PadicPackedSize(in) < 0 ) PadicError(PADIC_SIZE);
	v = (LONG)in->v;
	N = (LONG)in->N;

	t = fun;
	*t++ = PADICFUN;
	t++; // fun[1] (function length) is filled at the end.
	FILLFUN(t);

	if ( fmpz_cmp_ui(PadicContext->p,WORD_MAX_VALUE) <= 0 ) {
		*t++ = -SNUMBER;
		*t++ = (WORD)fmpz_get_si(PadicContext->p);
	}
	else {
		arg = t + ARGHEAD + 1;
		nnum = GetPadicInteger(PadicContext->p,arg);
		arg += nnum;
		*arg++ = 1;
		for ( i = 1; i < nnum; i++ ) *arg++ = 0;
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
	for ( i = 0; i < (in->exact ? 1 : 2); i++ ) {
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
	if ( fmpz_fits_si(fmpq_numref(in->unit))
	  && (small = (LONG)fmpz_get_si(fmpq_numref(in->unit)),
	      small >= WORD_MIN_VALUE && small <= WORD_MAX_VALUE) ) {
		*t++ = -SNUMBER;
		*t++ = (WORD)small;
	}
	else {
		// The signed limb count preserves negative exact units.
		arg = t + ARGHEAD + 1 + PADICLIMBHEAD;
		nnum = GetPadicInteger(fmpq_numref(in->unit),arg);
		nabs = ABS(nnum);
		t[0] = ARGHEAD + 1 + PADICLIMBHEAD + nabs + 3;
		for ( i = 1; i < ARGHEAD; i++ ) t[i] = 0;
		t[ARGHEAD] = t[0] - ARGHEAD;
		t[ARGHEAD+1] = PADICLIMBS;
		t[ARGHEAD+2] = PADICLIMBHEAD + nabs;
		t[ARGHEAD+3] = nnum;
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
	if ( fmpq_is_zero(value->unit)
	 && (value->exact || PadicSettings->discard) ) return(1);
	PackPadic(out,value);
	return(0);
}
/*
 		#] PadicResult :
 		#[ ConvertPadicLimbs32 :
*/
int ConvertPadicLimbs32(int32_t *out, LONG capacity, const int32_t *in,
	int sourcebits, int targetbits)
{
	LONG n, count, size, i;
	uint32_t high;
	if ( (sourcebits != 16 && sourcebits != 32)
	 || (targetbits != 16 && targetbits != 32) || in[0] != PADICLIMBS
	 || in[2] == INT32_MIN || in[2] == 0 ) return(-1);
	n = in[2] < 0 ? -(LONG)in[2] : in[2];
	if ( in[1] < PADICLIMBHEAD+1 || n != (LONG)in[1]-PADICLIMBHEAD
	 || in[1] > (sourcebits == 16 ? INT16_MAX : INT32_MAX) ) return(-1);
	if ( sourcebits > targetbits && n > (INT16_MAX-PADICLIMBHEAD+1)/2 )
		return(-2);
	high = (uint32_t)in[PADICLIMBHEAD+n-1];
	if ( sourcebits == 16 ) high &= 0xffffU;
	if ( high == 0 ) return(-1);
	count = n;
	if ( sourcebits < targetbits ) count = (n+1)/2;
	else if ( sourcebits > targetbits ) count = 2*n-(high <= 0xffffU);
	size = PADICLIMBHEAD+count;
	if ( size > capacity || size > (targetbits == 16 ? INT16_MAX : INT32_MAX) )
		return(-2);
	if ( out ) {
		out[0] = PADICLIMBS; out[1] = (int32_t)size;
		out[2] = (int32_t)(in[2] < 0 ? -count : count);
		for ( i = 0; i < count; i++ ) {
			uint32_t limb;
			if ( sourcebits < targetbits ) {
				limb = (uint32_t)in[PADICLIMBHEAD+2*i] & 0xffffU;
				if ( 2*i+1 < n ) limb |= ((uint32_t)in[PADICLIMBHEAD+2*i+1] & 0xffffU) << 16;
			}
			else if ( sourcebits > targetbits )
				limb = ((uint32_t)in[PADICLIMBHEAD+i/2] >> (16*(i%2))) & 0xffffU;
			else limb = (uint32_t)in[PADICLIMBHEAD+i];
			out[PADICLIMBHEAD+i] = (int32_t)limb;
		}
	}
	return((int)size);
}
/*
 		#] ConvertPadicLimbs32 :
  	#] Internal p-adic function format :
  	#[ Rekenen :
		#[ FormRatToFmpq :

	Converts the internal FORM rational coefficient encoding (formrat/ratsize)
	to a FLINT rational fmpq.

	Maybe this should be moved to flintinterface.cc?
*/
static void FormRatToFmpq(fmpq_t result, UWORD *formrat, WORD ratsize)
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
	while ( nnum > 0 && num[nnum-1] == 0 ) nnum--;
	while ( nden > 0 && den[nden-1] == 0 ) nden--;

	if ( nnum > 0 ) {
		SetPadicInteger(fmpq_numref(result),num,sign*nnum);
	}
	else {
		fmpz_zero(fmpq_numref(result));
	}
	SetPadicInteger(fmpq_denref(result),den,nden);

	fmpq_canonicalise(result);
}
/*
		#] FormRatToFmpq :
 		#[ PadicCanonicalise :

	Factors powers of the active prime out of out->unit into its valuation.
	The value is represented as p^v*unit; the temporary unit may be rational.
	A nonzero normalized unit has no factor p in its numerator or denominator.
	Exact zero gets v=0; a finite zero ball gets v=N, its valuation lower bound.
	This step does not apply caps or reduce a finite residue modulo p^(N-v).

	An unrepresentable valuation emits the range diagnostic and terminates.
*/
static void PadicCanonicalise(PADIC_VALUE *out)
{
	slong a, b, shift;
	if ( fmpq_is_zero(out->unit) ) {
		out->v = out->exact ? 0 : out->N;
		return;
	}
	// Denominator factors lower v; numerator factors raise it.
	a = fmpz_remove(fmpq_numref(out->unit),fmpq_numref(out->unit),PadicContext->p);
	// Stored units have denominator 1, which needs no factor removal.
	// Checking if the denominator is 1 helps performance. 
	b = fmpz_is_one(fmpq_denref(out->unit)) ? 0
		: fmpz_remove(fmpq_denref(out->unit),fmpq_denref(out->unit),PadicContext->p);
	if ( a != b ) {
		PadicSubExponent(&shift,a,b);
		PadicAddExponent(&out->v,out->v,shift);
	}
}
/*
 		#] PadicCanonicalise :
 		#[ PadicSetRational :

	Copies a canonical rational in into exact scratch value out and factors
	its powers of p into v. The remaining unit can still be rational here;
	stored padic_ functions still require integer units.
	The caller applies fit/cap rules after the full mixed operation is reduced.

	An unrepresentable valuation emits the range diagnostic and terminates.
*/
static void PadicSetRational(PADIC_VALUE *out, const fmpq_t in)
{
	fmpq_set(out->unit,in);
	out->v = out->N = 0; out->exact = 1;
	PadicCanonicalise(out);
}
/*
 		#] PadicSetRational :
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
	slong bound;
	if ( PadicSettings->has_absolute ) {
		if ( out->exact || out->N > PadicSettings->absolute )
			out->N = PadicSettings->absolute;
		out->exact = 0;
	}
	if ( PadicSettings->has_relative && !fmpq_is_zero(out->unit) ) {
		PadicAddExponent(&bound,out->v,PadicSettings->relative);
		if ( out->exact || out->N > bound ) out->N = bound;
		out->exact = 0;
	}
}
/*
 		#] PadicApplyCaps :
 		#[ PadicReduceGeneral :

	Applies fit/cap rules to normalized out and reduces a finite unit modulo p^(N-v).
	With caps nonzero, this is a new conversion or arithmetic result: an exact
	integer unit stays exact if its base-p digit count d satisfies v+d <= A
	and d <= R for the configured caps. Other exact results become finite.
	With caps zero, an existing padic_ function keeps its stored precision.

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
	if ( out->exact && fmpq_is_zero(out->unit) ) return;
	if ( caps && out->exact && fmpz_is_one(fmpq_denref(out->unit)) ) {
		// The sign consumes no digits in the exact-fit test.
		fmpz_abs(pauxprime,fmpq_numref(out->unit));
		digits = fmpz_flog(pauxprime,PadicContext->p)+1;
		// A relative-only context does not need the potentially huge v+d sum.
		top = 0;
		if ( PadicSettings->has_absolute ) PadicAddExponent(&top,out->v,digits);
		if ( (!PadicSettings->has_absolute || top <= PadicSettings->absolute)
		 && (!PadicSettings->has_relative || digits <= PadicSettings->relative) ) return;
	}
	if ( caps ) PadicApplyCaps(out);
	if ( out->exact ) return;
	if ( fmpq_is_zero(out->unit) || out->v >= out->N ) {
		fmpq_zero(out->unit); out->v = out->N;
		return;
	}
	PadicSubExponent(&width,out->N,out->v);
	/* No modulus allocation is needed for an already bounded positive unit. */
	if ( fmpz_is_one(fmpq_denref(out->unit)) && fmpz_sgn(fmpq_numref(out->unit)) > 0
	 && (ulong)width >= fmpz_bits(fmpq_numref(out->unit)) ) return;
	modulus = CachedPadicModulus(BHEAD width);
	if ( !modulus ) PadicError(PADIC_SIZE);
	if ( !fmpz_is_one(fmpq_denref(out->unit)) ) {
		// Normalization removed p factors, so the denominator is invertible.
		if ( fmpz_cmp_ui(fmpq_denref(out->unit),WORD_MAX_VALUE) <= 0 ) {
			ulong d = fmpz_get_ui(fmpq_denref(out->unit));
			ulong r = fmpz_fdiv_ui(fmpq_numref(out->unit),d);
			/* Canonicalisation made d coprime to p, hence to modulus.
			   Choose c so numerator+c*modulus is exactly divisible by d.
			   The final existing modulus handles both signs and arbitrary size. */
			ulong c = r ? d-n_mulmod2(r,n_invmod(fmpz_fdiv_ui(modulus,d),d),d) : 0;
			fmpz_addmul_ui(fmpq_numref(out->unit),modulus,c);
			fmpz_divexact_ui(fmpq_numref(out->unit),fmpq_numref(out->unit),d);
		}
		else {
			fmpz_invmod(pauxprime,fmpq_denref(out->unit),modulus);
			fmpz_mul(fmpq_numref(out->unit),fmpq_numref(out->unit),pauxprime);
		}
		fmpz_one(fmpq_denref(out->unit));
	}
	fmpz_mod(fmpq_numref(out->unit),fmpq_numref(out->unit),modulus);
	/* The normalized numerator and denominator are coprime to p. Taking
	   the residue preserves this, so only a zero result needs its v set. */
	if ( fmpq_is_zero(out->unit) ) out->v = out->N;
}
/*
 		#] PadicReduceGeneral :
 		#[ PadicReduce :

	Reduces exact or finite scratch value out using the active prime.
	With caps zero, stored precision and exactness are preserved. With caps
	nonzero, a new result uses the active fit/cap rules. The unit may be rational.
	The context must be active; stored inputs must have passed the prime check.

	A positive finite integer unit below p^(N-v) and not divisible by p is
	already reduced. For a new result, coprimality first proves that v will not
	change; caps can then be applied before checking the reduced range.
	Bounds on p^(N-v) often avoid constructing the modulus. Exact values,
	rational units, large primes and inconclusive checks use general reduction.
	Zero retention or removal remains the caller's decision.

	Exponent overflow or an exceeded temporary storage bound emits the
	corresponding diagnostic and terminates the run. The caller can use out
	directly when this function returns, including during rational reconstruction.
*/
static inline void PadicReduce(PHEAD PADIC_VALUE *out, int caps)
{
	const fmpz *unit = fmpq_numref(out->unit);
	ulong p, k, bits, pbits, base, delta, lower, shift, top;
	slong N = out->N, v = out->v;
	int inrange, canonical = 0;
	if ( out->exact || (!caps && (N <= v || (ulong)N-(ulong)v
		> (ulong)(FLINT_BITS == 64 ? INT64_MAX : INT32_MAX)))
	 || !fmpz_is_one(fmpq_denref(out->unit)) )
		goto Reduce;
#if defined(COEFF_IS_MPZ) && !defined(WINDOWS) && FLINT_BITS > BITSINWORD
	/* FLINT stores small values directly; only large units need a sign query. */
	if ( (COEFF_IS_MPZ(*unit) ? fmpz_sgn(unit) : *unit) <= 0
	 || COEFF_IS_MPZ(*PadicContext->p) || (ulong)*PadicContext->p > (ulong)WORD_MAX_VALUE )
		goto Reduce;
	p = (ulong)*PadicContext->p;
#else
	if ( fmpz_sgn(unit) <= 0 || fmpz_cmp_ui(PadicContext->p,WORD_MAX_VALUE) > 0 )
		goto Reduce;
	p = fmpz_get_ui(PadicContext->p);
#endif
	if ( caps ) {
		ulong residue;
		/* Cancellation can raise v. Apply caps here only when v is final. */
#if defined(COEFF_IS_MPZ) && !defined(WINDOWS) && FLINT_BITS > BITSINWORD
		/* A small FLINT integer stores its positive value directly. */
		residue = !COEFF_IS_MPZ(*unit) ? (ulong)*unit % p : fmpz_fdiv_ui(unit,p);
#else
		residue = fmpz_fdiv_ui(unit,p);
#endif
		if ( residue == 0 ) goto Reduce;
		canonical = 1;
		PadicApplyCaps(out);
		caps = 0; // A later fallback must not apply the caps again.
		N = out->N;
		if ( N <= v ) {
			fmpq_zero(out->unit); out->v = N;
			return;
		}
		if ( (ulong)N-(ulong)v > (ulong)(FLINT_BITS == 64 ? INT64_MAX : INT32_MAX) )
			goto Reduce;
	}
	k = (ulong)N-(ulong)v;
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
			if ( bits < top ) inrange = 1;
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
	if ( inrange && (canonical || fmpz_fdiv_ui(unit,p) != 0) ) return;
Reduce:
	if ( !canonical ) PadicCanonicalise(out);
	PadicReduceGeneral(BHEAD out,caps);
}
/*
 		#] PadicReduce :
 		#[ PadicAdd :

	Adds normalized exact or finite values x and y into distinct scratch out.
	The sum uses the smaller finite input bound; exact operands contribute no
	error bound. Valuations are aligned by shifting units, not whole values.
	An exact result is tested for fit only after the sum is reduced.

	Distant high terms can be omitted once they cannot affect the capped
	residue or an exact cancellation. For example, 342-343 must first reduce
	to exact -1 even when the original operands exceed the current cap.

	Exponent or storage failures emit the corresponding diagnostic and terminate.
	A successful sum, including zero, is left for the caller's retention policy.
*/
static void PadicAdd(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x, const PADIC_VALUE *y)
{
	const PADIC_VALUE *low = x, *high = y;
	slong gap, limit, digits;
	const fmpz *power;
	if ( x->exact && fmpq_is_zero(x->unit) ) {
		PadicCopy(out,y); PadicReduce(BHEAD out,1); return;
	}
	if ( y->exact && fmpq_is_zero(y->unit) ) {
		PadicCopy(out,x); PadicReduce(BHEAD out,1); return;
	}
	if ( low->v > high->v ) { low = y; high = x; }
	out->v = low->v; 
	out->exact = x->exact && y->exact;
	out->N = x->exact ? y->N : (y->exact ? x->N : FLINT_MIN(x->N,y->N));
	PadicSubExponent(&gap,high->v,low->v);
	/* With unequal valuations the lower nonzero unit cannot cancel. Cap before
	   shifting a distant high unit, avoiding huge exact powers just to fail fit. */
	if ( !out->exact && gap && high->v >= out->N ) {
		fmpq_set(out->unit,low->unit);
		PadicReduce(BHEAD out,1); return;
	}
	if ( gap && !fmpq_is_zero(low->unit) ) {
		fmpq_set(out->unit,low->unit);
		PadicApplyCaps(out);
		if ( out->N <= low->v ) { PadicReduce(BHEAD out,0); return; }
		PadicSubExponent(&limit,out->N,low->v);
		if ( !x->exact || !y->exact ) {
			if ( gap >= limit ) { PadicReduce(BHEAD out,0); return; }
		}
		else {
			/* Cross-denominator bit counts bound the lower unit's magnitude.
			   If it could nearly cancel the shifted unit, compute the exact sum
			   before testing fit (for example 342-343 is exact -1 at A2). */
			digits = (slong)(fmpz_bits(fmpq_numref(low->unit))
				+fmpz_bits(fmpq_denref(high->unit)));
			if ( gap > limit && gap > digits ) { PadicReduce(BHEAD out,0); return; }
			out->exact = 1;
		}
	}
	fmpq_set(out->unit,high->unit);
	if ( gap && !fmpq_is_zero(high->unit) ) {
		power = CachedPadicModulus(BHEAD gap);
		if ( !power ) PadicError(PADIC_SIZE);
		fmpz_mul(fmpq_numref(out->unit),fmpq_numref(out->unit),power);
	}
	fmpq_add(out->unit,out->unit,low->unit);
	PadicReduce(BHEAD out,1);
}
/*
 		#] PadicAdd :
 		#[ PadicMul :

	Multiplies normalized values x and y into distinct scratch value out.
	The operands use rational units and separate powers of p. Their valuations
	add; finite operands justify the bound min(Nx+vy, Ny+vx).
	An exact operand contributes no finite error bound. Zero balls use their
	valuation lower bounds, while either exact-zero operand makes an exact zero.

	Active caps apply after the product and its justified bound are known.
	Exponent or storage failures terminate through PadicError; the caller packs
	the result and decides whether a finite zero ball is retained.
*/
static void PadicMul(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y)
{
	slong other;
	out->exact = x->exact && y->exact;
	out->N = 0;
	if ( (x->exact && fmpq_is_zero(x->unit))
	 || (y->exact && fmpq_is_zero(y->unit)) ) {
		fmpq_zero(out->unit); 
		out->exact = 1; 
		out->v = 0;
		return;
	}
	PadicAddExponent(&out->v,x->v,y->v);
	// Only finite operands contribute a bound on the unknown digits.
	if ( !x->exact ) PadicAddExponent(&out->N,x->N,y->v);
	if ( !y->exact ) {
		PadicAddExponent(&other,y->N,x->v);
		if ( x->exact || other < out->N ) out->N = other;
	}
	fmpq_mul(out->unit,x->unit,y->unit);
	PadicReduce(BHEAD out,1);
}
/*
 		#] PadicMul :
 		#[ PadicDiv :

	Divides normalized value x by y into distinct scratch value out.
	The operands use rational units and separate powers of p. Their valuations
	subtract; finite operands justify the bound min(Nx-vy, Ny+vx-2*vy).
	An exact operand contributes no finite error bound.

	The divisor is checked before handling an exact-zero numerator: an exact
	zero divisor is division by zero, while a finite zero ball has insufficient
	precision for division. Exact quotients are reduced before deciding whether
	their denominator and unit fit the exact class or require active caps.

	Divisor, exponent or storage failures terminate through PadicError.
	The caller packs the result and applies the finite-zero retention policy.
*/
static void PadicDiv(PHEAD PADIC_VALUE *out, const PADIC_VALUE *x,
	const PADIC_VALUE *y)
{
	slong bound, other;
	if ( fmpq_is_zero(y->unit) )
		PadicError(y->exact ? PADIC_DIVZERO : PADIC_UNCERTAIN);
	out->exact = x->exact && y->exact;
	out->N = 0;
	if ( x->exact && fmpq_is_zero(x->unit) ) {
		fmpq_zero(out->unit); 
		out->exact = 1; 
		out->v = 0;
		return;
	}
	PadicSubExponent(&out->v,x->v,y->v);
	// Only finite operands contribute a bound on the unknown digits.
	if ( !x->exact ) PadicSubExponent(&out->N,x->N,y->v);
	if ( !y->exact ) {
		PadicSubExponent(&other,y->N,y->v);
		PadicSubExponent(&bound,x->v,y->v);
		PadicAddExponent(&other,other,bound);
		if ( x->exact || other < out->N ) out->N = other;
	}
	fmpq_div(out->unit,x->unit,y->unit);
	PadicReduce(BHEAD out,1);
}
/*
 		#] PadicDiv :
 		#[ PadicPackedUnitReduced :

	Proves that positive packed limbs represent a unit below p^k and coprime
	to p. The caller supplies a WORD-sized prime and k=N-v for WORD-sized N,v.
	ULONG has twice the limb width on the supported layouts, so bit bounds,
	shifts and the remainder recurrence fit without importing a FLINT integer.
	A failed or inconclusive proof returns 0; it never changes the input.
*/
static int PadicPackedUnitReduced(const UWORD *limbs, WORD count, ULONG p, ULONG k)
{
#if BITSINLONG == 2*BITSINWORD && FLINT_BITS >= BITSINLONG
	ULONG bits, pbits, base, delta, lower, shift, top, rem = 0;
	LONG i, offset;
	int inrange;
	bits = (ULONG)(count-1)*BITSINWORD+FLINT_BIT_COUNT(limbs[count-1]);
	pbits = FLINT_BIT_COUNT(p)-1;
	/* Here k <= UWORD_MAX and pbits < BITSINWORD, so the product fits. */
	inrange = k >= bits || k*pbits >= bits;
	if ( !inrange ) {
		/* Bernoulli's bound near a power of two avoids constructing p^k. */
		pbits = FLINT_BIT_COUNT(p-1);
		base = (ULONG)1 << pbits;
		delta = base-p;
		if ( delta == 0 || k <= (base-1)/delta ) {
			lower = base-k*delta;
			shift = pbits*(k-1);
			top = shift+FLINT_BIT_COUNT(lower);
			if ( bits < top ) inrange = 1;
			else if ( bits == top ) {
				i = (LONG)(shift/BITSINWORD); offset = (LONG)(shift%BITSINWORD);
				top = (ULONG)limbs[i] >> offset;
				if ( offset && i+1 < count )
					top |= (ULONG)limbs[i+1] << (BITSINWORD-offset);
				inrange = top < lower;
			}
		}
	}
	if ( !inrange ) return(0);
	/* rem < p <= WORD_MAX_VALUE leaves room for the next unsigned limb. */
	for ( i = count-1; i >= 0; i-- ) rem = ((rem << BITSINWORD)+limbs[i]) % p;
	return(rem != 0);
#else
	(void)limbs; (void)count; (void)p; (void)k;
	return(0);
#endif
}
/*
 		#] PadicPackedUnitReduced :
 		#[ PadicPackedFiniteReduced :

	Recognizes only finite native carriers whose positive unit and headers
	already have the encoding PackPadic would produce. A successful proof lets
	ReducePadic copy the value without decoding it. All other states, encodings,
	size limits or inconclusive bounds use the existing reduction/packing path.
	fun must be structurally valid; the caller still owns the active-prime check.
*/
static int PadicPackedFiniteReduced(const WORD *fun)
{
	const WORD *arg = fun+FUNHEAD;
	const UWORD *limbs;
	UWORD small;
	WORD count;
	LONG i;
	ULONG p, k;
	if ( fun[1] < FUNHEAD+8
	 || (ULONG)fun[1]+4 > (ULONG)(AM.MaxTer/(LONG)sizeof(WORD)) ) return(0);
	/* These fixed fields also exclude the exact three-argument encoding. */
	if ( arg[0] != -SNUMBER || arg[1] <= 1
	 || arg[2] != -SNUMBER || arg[4] != -SNUMBER || arg[5] <= arg[3] ) return(0);
	p = (ULONG)arg[1]; k = (ULONG)arg[5]-(ULONG)arg[3];
	arg += 6;
	if ( arg[0] == -SNUMBER ) {
		if ( fun[1] != FUNHEAD+8 || arg[1] <= 0 ) return(0);
		small = (UWORD)arg[1]; limbs = &small; count = 1;
	}
	else {
		if ( fun[1] < FUNHEAD+6+ARGHEAD+PADICLIMBHEAD+5
		 || arg[0] != fun[1]-FUNHEAD-6 || arg[ARGHEAD] != arg[0]-ARGHEAD
		 || !TestPadicLimbTerm(arg+ARGHEAD) ) return(0);
		for ( i = 1; i < ARGHEAD; i++ ) if ( arg[i] != 0 ) return(0);
		count = arg[ARGHEAD+PADICLIMBHEAD];
		if ( count <= 0 ) return(0);
		limbs = (const UWORD *)(arg+ARGHEAD+1+PADICLIMBHEAD);
		/* A compact value fitting a positive WORD must be repacked as SNUMBER. */
		if ( count == 1 && limbs[0] <= (UWORD)WORD_MAX_VALUE ) return(0);
	}
	return(PadicPackedUnitReduced(limbs,count,p,k));
}
/*
 		#] PadicPackedFiniteReduced :
 		#[ ReducePadic :

	Reduces one validated padic_ function and packs the result into out.
	Stored precision and exactness are preserved. The active mode determines
	whether a finite zero ball is removed. The context must be active.

	Return value:
	- 0 with a packed result in out,
	- 1 if the term is removed.
	Reduction and packing failures terminate through PadicError.
*/
int ReducePadic(PHEAD WORD *out, WORD *fun)
{
	if ( PadicPackedFiniteReduced(fun) ) {
		WORD *t = out, *arg = fun+FUNHEAD;
		LONG count = fun[1]-FUNHEAD;
		CheckPadicPrime(fun);
		/* Rebuild the function header just as PackPadic does. The canonical
		   arguments need only a copy; distinct buffers and out==fun are safe. */
		*t++ = PADICFUN; *t++ = fun[1]; FILLFUN(t);
		NCOPY(t,arg,count);
		return(0);
	}
	UnpackPadic(paux1,fun);
	PadicReduce(BHEAD paux1,0);
	return(PadicResult(out,paux1));
}
/*
 		#] ReducePadic :
 		#[ AddRatToPadic :

	Adds the ordinary FORM rational in formrat to the padic_ function infun.
	nrat is the signed length of the FORM coefficient encoding.
	The rational stays exact in scratch through addition. The finite bound of
	the input padic_ function still limits the result; addition cannot recover
	lost digits.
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
	FormRatToFmpq(pauxq1,formrat,nrat);
	PadicSetRational(paux2,pauxq1);
	PadicAdd(BHEAD paux3,paux1,paux2);
	return(PadicResult(outfun,paux3));
}
/*
 		#] AddRatToPadic :
 		#[ PadicFiniteSmallScale :

	Fuses a normalized finite p-adic unit with a small canonical fraction.
	The output is distinct from in and q and owns its FLINT integer. Declining
	leaves all three values and the worker's modulus cache unchanged.
	All arithmetic scratch and cache storage remains worker-private.
*/
static int PadicFiniteSmallScale(PHEAD PADIC_VALUE *out,
	const PADIC_VALUE *in, const fmpq_t q)
{
	const slong hi = FLINT_BITS == 64 ? INT64_MAX : INT32_MAX;
	slong signed_a, width;
	ulong a, d, p, r, c, unsigned_width;
	const fmpz *modulus;
	if ( in->exact || in->v >= in->N || fmpz_sgn(fmpq_numref(in->unit)) <= 0
	 || !fmpz_is_one(fmpq_denref(in->unit)) ) return(0);
	/* The initial PadicReduce(in,0) established 0 < u < p^(N-v) and p does
	   not divide u. A canonical p-unit fraction cannot change its valuation. */
	if ( fmpq_is_zero(q) || fmpz_cmp_ui(PadicContext->p,WORD_MAX_VALUE) > 0
	 || fmpz_cmp_si(fmpq_numref(q),-WORD_MAX_VALUE) < 0
	 || fmpz_cmp_ui(fmpq_numref(q),WORD_MAX_VALUE) > 0
	 || fmpz_cmp_ui(fmpq_denref(q),2) < 0
	 || fmpz_cmp_ui(fmpq_denref(q),WORD_MAX_VALUE) > 0 ) return(0);
	signed_a = fmpz_get_si(fmpq_numref(q));
	a = signed_a < 0 ? (ulong)(-signed_a) : (ulong)signed_a;
	d = fmpz_get_ui(fmpq_denref(q));
	p = fmpz_get_ui(PadicContext->p);
	if ( a % p == 0 || d % p == 0 ) return(0);
	unsigned_width = (ulong)in->N-(ulong)in->v;
	if ( unsigned_width > (ulong)hi ) return(0);
	width = (slong)unsigned_width;
	/* Preserve mandatory v+R range checks even if the stored bound is below
	   the relative cap. Overflow or changed caps must use the existing path. */
	if ( (PadicSettings->has_absolute && in->N > PadicSettings->absolute)
	 || (PadicSettings->has_relative && (in->v > hi-PadicSettings->relative
		|| unsigned_width > (ulong)PadicSettings->relative)) ) return(0);
	/* If d divides u, legacy rational cancellation can remove the denominator
	   and avoid allocating a modulus. Reuse an existing power in that case;
	   otherwise decline before any allocation. If d does not divide u, the
	   reduced denominator is >1 because gcd(a,d)=1, so legacy reduction must
	   request this same checked power. No new size failure is introduced. */
	if ( PadicAux->modulus_exponent != width
	 && fmpz_fdiv_ui(fmpq_numref(in->unit),d) == 0 ) {
		return(0);
	}
	modulus = CachedPadicModulus(BHEAD width);
	if ( !modulus ) return(0);
	out->v = in->v; out->N = in->N; out->exact = 0;
	fmpz_mul_si(fmpq_numref(out->unit),fmpq_numref(in->unit),signed_a);
	/* gcd(d,p)=1 makes M=p^width invertible modulo d. Choose c in [0,d)
	   with n+c*M divisible by d, obtaining the same residue as n/d modulo M
	   without preparing another PADIC_VALUE or a general rational product. */
	r = fmpz_fdiv_ui(fmpq_numref(out->unit),d);
	c = r ? d-n_mulmod2(r,n_invmod(fmpz_fdiv_ui(modulus,d),d),d) : 0;
	fmpz_addmul_ui(fmpq_numref(out->unit),modulus,c);
	fmpz_divexact_ui(fmpq_numref(out->unit),fmpq_numref(out->unit),d);
	fmpz_one(fmpq_denref(out->unit));
	fmpz_mod(fmpq_numref(out->unit),fmpq_numref(out->unit),modulus);
	/* In fact p does not divide a*u/d, so this residue cannot vanish.
	   Retaining the normal finite-zero convention is harmless defensively. */
	if ( fmpq_is_zero(out->unit) ) out->v = out->N;
	return(1);
}
/*
 		#] PadicFiniteSmallScale :
 		#[ MulRatToPadic :

	Multiplies the padic_ function infun by the ordinary FORM rational in formrat.
	nrat is the signed length of the FORM coefficient encoding.
	Normalize uses this for a term with both coefficient forms. The rational
	stays exact through reduction; its valuation shifts the input error bound.
	The context must be active and input padic_ functions must be valid.
	New results use the active caps and mode.

	Return value:
	- 0 with a packed exact, finite nonzero or retained zero-ball result,
	- 1 if exact zero or a discarded finite zero removes the term.
	Reduction, arithmetic and packing failures terminate through PadicError.
*/
int MulRatToPadic(PHEAD WORD *outfun, WORD *infun, UWORD *formrat, WORD nrat)
{
	UnpackPadic(paux1,infun);
	PadicReduce(BHEAD paux1,0);
	FormRatToFmpq(pauxq1,formrat,nrat);
	if ( PadicFiniteSmallScale(BHEAD paux3,paux1,pauxq1) )
		return(PadicResult(outfun,paux3));
	PadicSetRational(paux2,pauxq1);
	PadicMul(BHEAD paux3,paux1,paux2);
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

	The rational is multiplied into the numerator without applying precision caps 
	or packing an intermediate padic_. Division can then cancel factors before
	the result is capped. For example, q=5, numerator=6 and
	denominator=3 give exact 10 before caps, without first approximating 5/3.
	This also preserves digits needed when q has negative p-adic valuation.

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
	FormRatToFmpq(pauxq1,formrat,nrat);
	if ( numerator ) {
		UnpackPadic(paux1,numerator);
		PadicReduce(BHEAD paux1,0);
		// Separate q into its power of p and rational unit, without capping it.
		PadicSetRational(paux3,pauxq1);
		if ( fmpq_is_zero(paux3->unit) ) {
			// Exact zero removes any uncertainty in the numerator.
			fmpq_zero(paux1->unit); paux1->exact = 1;
			paux1->v = paux1->N = 0;
		}
		else {
			PadicAddExponent(&paux1->v,paux1->v,paux3->v);
			// Exact scaling by p^w shifts a finite error bound by the same w.
			if ( !paux1->exact ) PadicAddExponent(&paux1->N,paux1->N,paux3->v);
			fmpq_mul(paux1->unit,paux1->unit,paux3->unit);
		}
	}
	// Without a padic_ function numerator, q itself is the exact numerator.
	else PadicSetRational(paux1,pauxq1);
	/* Check the divisor even for a zero numerator. Divide before applying
	   caps; PadicResult then packs the successful quotient. */
	UnpackPadic(paux2,denominator);
	PadicReduce(BHEAD paux2,0);
	PadicDiv(BHEAD paux3,paux1,paux2);
	return(PadicResult(outfun,paux3));
}
/*
 		#] DivPadicWithRat :
		#[ InvPadic :

	Computes 1/fun and writes the result into outfun.
	This is division with an exact numerator 1. A finite input of valuation v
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
	// Use an exact numerator 1, without introducing an intermediate bound.
	fmpq_one(paux1->unit); paux1->v = paux1->N = 0; paux1->exact = 1;
	PadicDiv(BHEAD paux3,paux1,paux2);
	return(PadicResult(outfun,paux3));
}
/*
		#] InvPadic :
  	#] Rekenen :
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
	WORD *arg;
	WORD nu, nmod, npower, nred, i;
	slong v, N, modexp;
	int retval = -1;

	if ( TestPadic(fun) == 0 ) return(-1);
	UnpackPadic(paux1,fun);
	PadicReduce(BHEAD paux1,0);
	v = paux1->v; N = paux1->N;
	// Exact values bypass the lossy modular candidate reconstruction.
	if ( paux1->exact ) {
		WORD nnum, nden, length;
		ulong exponent = v < 0 ? (ulong)0-(ulong)v : (ulong)v;
		if ( !PadicPowerFits(exponent,AM.MaxTal) ) return(-1);
		fmpq_set(pauxq1,paux1->unit);
		fmpz_pow_ui(pauxprime,PadicContext->p,exponent);
		if ( v < 0 ) fmpz_mul(fmpq_denref(pauxq1),fmpq_denref(pauxq1),pauxprime);
		else fmpz_mul(fmpq_numref(pauxq1),fmpq_numref(pauxq1),pauxprime);
		nnum = (WORD)((fmpz_bits(fmpq_numref(pauxq1))+BITSINWORD-1)/BITSINWORD);
		nden = (WORD)((fmpz_bits(fmpq_denref(pauxq1))+BITSINWORD-1)/BITSINWORD);
		length = MaX(nnum,nden);
		if ( length > AM.MaxTal ) return(-1);
		for ( i = 0; i < 2*length; i++ ) out[i] = 0;
		/* Integer extraction makes the numerator positive; its return value
		   preserves the sign needed by the rational coefficient. */
		nnum = GetPadicInteger(fmpq_numref(pauxq1),(WORD *)out);
		GetPadicInteger(fmpq_denref(pauxq1),(WORD *)(out+length));
		*nratout = (WORD)(nnum < 0 ? -(2*length+1) : 2*length+1);
		out[2*length] = (UWORD)ABS(*nratout);
		return(0);
	}
	arg = fun+FUNHEAD;
	NEXTARG(arg); NEXTARG(arg); NEXTARG(arg);
	if ( *arg == -SNUMBER && arg[1] == 0 ) {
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
	 || !PadicPowerFits(v < 0 ? (ulong)0-(ulong)v : (ulong)v,AM.MaxTal) ) return(-1);

	fmpz_init(modulus);
	fmpz_init(ppower);
	u = NumberMalloc("ReconstructPadic");
	mod = NumberMalloc("ReconstructPadic");
	formpower = NumberMalloc("ReconstructPadic");

	if ( *arg == -SNUMBER ) {
		nu = (arg[1] < 0) ? -1 : 1;
		u[0] = WordAbs(arg[1]);
	}
	else if ( arg[ARGHEAD] == ABS(arg[*arg-1])+1 ) {
		nu = (WORD)((ABS(arg[*arg-1])-1)/2);
		while ( nu && arg[ARGHEAD+nu] == 0 ) nu--;
		if ( arg[*arg-1] < 0 ) nu = -nu;
		if ( ABS(nu) > AM.MaxTal ) goto ClearAndReturn;
		for ( i = 0; i < ABS(nu); i++ ) u[i] = (UWORD)arg[ARGHEAD+1+i];
	}
	else {
		nu = arg[ARGHEAD+PADICLIMBHEAD];
		if ( ABS(nu) > AM.MaxTal ) goto ClearAndReturn;
		for ( i = 0; i < ABS(nu); i++ ) u[i] = (UWORD)arg[ARGHEAD+1+PADICLIMBHEAD+i];
	}

	/* mod = modulus = p^(N-v). */
	fmpz_pow_ui(modulus,PadicContext->p,(ulong)modexp);
	if ( (fmpz_bits(modulus)+BITSINWORD-1)/BITSINWORD > (ulong)AM.MaxTal ) goto ClearAndReturn;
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
		for ( i = 0; i < ABS(nrem); i++ ) u[i] = remainder[i];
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

		if ( MakeRational((WORD)u[0],(WORD)mod[0],&num,&den) ) goto ClearAndReturn;
		if ( sign < 0 ) num = -num;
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
	SetPadicInteger(fmpq_numref(pauxq1),out,nred);
	SetPadicInteger(fmpq_denref(pauxq1),out+ABS(nred),ABS(nred));
	fmpq_canonicalise(pauxq1);
	if ( fmpz_divisible(fmpq_denref(pauxq1),PadicContext->p) ) goto ClearAndReturn;
	fmpz_mul(ppower,fmpq_denref(pauxq1),fmpq_numref(paux1->unit));
	fmpz_sub(ppower,ppower,fmpq_numref(pauxq1));
	if ( !fmpz_divisible(ppower,modulus) ) goto ClearAndReturn;

	/*
		The reconstruction above returns only the rational unit. Now apply the
		p-adic valuation with FORM's rational arithmetic so the coefficient is
		normalized in the same way as makerational_ output.
	*/
	if ( v > 0 ) {
		fmpz_pow_ui(ppower,PadicContext->p,(ulong)v);
		npower = flint_fmpz_get_form(ppower,(WORD *)formpower);
		if ( Mully(BHEAD out,&nred,formpower,npower) ) goto ClearAndReturn;
	}
	else if ( v < 0 ) {
		fmpz_pow_ui(ppower,PadicContext->p,(ulong)(-v));
		npower = flint_fmpz_get_form(ppower,(WORD *)formpower);
		if ( Divvy(BHEAD out,&nred,formpower,npower) ) goto ClearAndReturn;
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
	if ( AO.padicspace && size <= (size_t)AO.padicsize ) return;
	if ( AO.padicspace ) M_free(AO.padicspace,"padicspace");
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

	if ( ncoeffs < 1 ) ncoeffs = 1;
	if ( digits_p == 0 ) digits_p = 1;
	while ( maxexp >= 10 ) {
		maxexp /= 10;
		digits_exp++;
	}

	{
		size_t per = 2*digits_p+digits_exp+5, suffix = 2*digits_p+digits_exp+32;
		if ( per > (size_t)LONG_MAX_VALUE || suffix > (size_t)LONG_MAX_VALUE
		 || (size_t)ncoeffs > ((size_t)LONG_MAX_VALUE-suffix)/per ) return(PADIC_SIZE);
		AO.padicncoeffs = ncoeffs;
		EnsurePadicPrintBuffer((size_t)ncoeffs*per+suffix);
	}
	return(0);
}
/*
 		#] AllocatePadicPrintBuffer :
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
	char *prime, *unit, *series;
	LONG count;
	slong width;
	int status;
	size_t size;
	if ( !PadicActive || !TestPadic(fun) ) return(0);
	UnpackPadic(paux1,fun);
	PadicReduce(BHEAD paux1,0);
	if ( !paux1->exact ) PadicSubExponent(&width,paux1->N,paux1->v);
	prime = fmpz_get_str(NULL,10,PadicContext->p);
	if ( paux1->exact ) {
		unit = fmpz_get_str(NULL,10,fmpq_numref(paux1->unit));
		size = strlen(prime)+strlen(unit)+80;
		EnsurePadicPrintBuffer(size);
		if ( paux1->v == 0 ) snprintf((char *)AO.padicspace,size,"(%s)",unit);
		else snprintf((char *)AO.padicspace,size,"(%s*%s^(%lld))",unit,prime,(long long)paux1->v);
		flint_free(unit);
	}
	else {
		// Trailing unknown digits do not require space for the entire cap.
		count = fmpq_is_zero(paux1->unit) ? 1
			: (LONG)fmpz_flog(fmpq_numref(paux1->unit),PadicContext->p)+1;
		status = AllocatePadicPrintBuffer(count,PadicContext->p,LONG_MAX_VALUE);
		if ( status ) { flint_free(prime); PadicError(status); }
		padic_prec(PadicAux->display) = paux1->N;
		padic_val(PadicAux->display) = fmpq_is_zero(paux1->unit) ? 0 : paux1->v;
		fmpz_set(padic_unit(PadicAux->display),fmpq_numref(paux1->unit));
		series = padic_get_str(NULL,PadicAux->display,PadicContext);
		if ( !series ) { flint_free(prime); return(0); }
		if ( fmpq_is_zero(paux1->unit) )
			snprintf((char *)AO.padicspace,(size_t)AO.padicsize,"(O(%s^%lld))",prime,(long long)paux1->N);
		else snprintf((char *)AO.padicspace,(size_t)AO.padicsize,"(%s+O(%s^%lld))",series,prime,(long long)paux1->N);
		flint_free(series);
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
	while ( *s == ' ' || *s == ',' || *s == '\t' ) s++;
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
	while ( *s == ' ' || *s == ',' || *s == '\t' ) s++;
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

	while ( *s == ' ' || *s == ',' || *s == '\t' ) s++;
	t = SkipAName(s);
	if ( t == 0 ) goto syntaxerror;
	c = *t; *t = 0;
	type = GetName(AC.varnames,s,&numfun,NOAUTO);
	*t = c;
	if ( type != CFUNCTION || functions[numfun].spec != 0
	  || numfun + FUNCTION == PADICFUN ) goto syntaxerror;
	while ( *t == ' ' || *t == ',' || *t == '\t' ) t++;
	if ( *t ) goto syntaxerror;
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

	if ( !PadicActive ) return(1);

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

	FormRatToFmpq(pauxq1,(UWORD *)tstop,ncoef);
	PadicSetRational(paux1,pauxq1);
	PadicReduce(BHEAD paux1,1);
	// Include the existing monomial and the new outer coefficient.
	length = PadicPackedSize(paux1);
	if ( length < 0 || tstop-term+length+3 > AM.MaxTer/(LONG)sizeof(WORD) ) PadicError(PADIC_SIZE);
	if ( PadicResult(tstop,paux1) ) return(0);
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

	if ( !PadicActive ) return(1);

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
		 && nsize == 3 && tstop[0] == 1 && tstop[1] == 1 ) break;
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
	Each syntactically valid padic_ function becomes an ordinary function f with the 
	same fields:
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
		if ( *t == PADICFUN && TestPadic(t) ) break;
	}
	if ( t == stop ) return(Generator(BHEAD term,level));
	first = t;
	if ( AT.WorkPointer < term+*term ) AT.WorkPointer = term+*term;
	newterm = AT.WorkPointer; out = newterm+1;
	t = term+1; len = first-t;
	NCOPY(out,t,len);
	while ( t < stop ) {
		if ( t == first || (*t == PADICFUN && TestPadic(t)) ) {
			WORD *arg = t+FUNHEAD, *fun = out;
			/* The last argument is the unit in both forms of the padic_ function. */
			while ( arg < t+t[1] ) {
				WORD *next = arg;
				NEXTARG(next);
				if ( next == t+t[1] ) break;
				arg = next;
			}
			len = arg-t; NCOPY(out,t,len);
			if ( *t == -SNUMBER ) {
				len = 2; NCOPY(out,t,len);
			}
			else if ( t[ARGHEAD] == ABS(t[*t-1])+1 ) {
				len = *t; NCOPY(out,t,len);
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
			len = t[1]; NCOPY(out,t,len);
		}
	}
	len = term+*term-stop; NCOPY(out,stop,len);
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

	if ( !PadicActive ) return(0);

	s1 = *ps1;
	s2 = *ps2;
	coef1 = s1 + *s1; size1 = coef1[-1]; coef1 -= ABS(size1);
	coef2 = s2 + *s2; size2 = coef2[-1]; coef2 -= ABS(size2);

	/* Compare1 validated the final object as the p-adic coefficient. */
	if ( AT.SortPadicMode == 3 ) {
		/* Both coefficients are normalized padic_ records. */
		fun1 = s1+1; while ( fun1+fun1[1] < coef1 ) fun1 += fun1[1];
		fun2 = s2+1; while ( fun2+fun2[1] < coef2 ) fun2 += fun2[1];
	}
	else if ( AT.SortPadicMode == 1 ) {
		/* First coefficient is padic_, second is rational. */
		fun1 = s1+1; while ( fun1+fun1[1] < coef1 ) fun1 += fun1[1];
		fun2 = coef2;
	}
	else if ( AT.SortPadicMode == 2 ) {
		/* Second coefficient is padic_, first is rational. */
		fun2 = s2+1; while ( fun2+fun2[1] < coef2 ) fun2 += fun2[1];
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
	if ( AT.SortPadicMode == 3 ) padicret = AddPadic(BHEAD fun3,fun1,fun2);
	else if ( AT.SortPadicMode == 1 )
		padicret = AddRatToPadic(BHEAD fun3,fun1,(UWORD *)coef2,size2);
	else padicret = AddRatToPadic(BHEAD fun3,fun2,(UWORD *)coef1,size1);
	if ( padicret ) {
		TermFree(fun3,"AddWithPadic");
		/* Exact zero and discarded zero balls remove both terms. */
		*ps1 = *ps2 = 0;
		AT.SortPadicMode = 0;
		return(0);
	}

	if ( AT.SortPadicMode == 3 ) {
		/* Prefer overwriting an existing padic_ record in-place if it fits. */
		if ( fun1[1] == fun3[1] ) {
Over1:
			i = fun3[1]; t1 = fun1; t2 = fun3; NCOPY(t1,t2,i);
			*t1++ = 1; *t1++ = 1; *t1++ = 3;
			*s1 = t1-s1; goto Finished;
		}
		else if ( fun2[1] == fun3[1] ) {
Over2:
			i = fun3[1]; t1 = fun2; t2 = fun3; NCOPY(t1,t2,i);
			*t1++ = 1; *t1++ = 1; *t1++ = 3;
			*s2 = t1-s2; *ps1 = s2; goto Finished;
		}
		else if ( fun1[1] >= fun3[1] ) goto Over1;
		else if ( fun2[1] >= fun3[1] ) goto Over2;
	}
	else if ( AT.SortPadicMode == 1 ) {
		if ( fun1[1] >= fun3[1] ) goto Over1;
		else if ( fun3[1]+3 <= ABS(size2) ) goto Over2;
	}
	else if ( AT.SortPadicMode == 2 ) {
		if ( fun2[1] >= fun3[1] ) goto Over2;
		else if ( fun3[1]+3 <= ABS(size1) ) goto Over1;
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
	for ( i = 0; i < jj; i++ ) *t1++ = s1[i];
	i = fun3[1]; s1 = fun3; NCOPY(t1,s1,i);
	*t1++ = 1; *t1++ = 1; *t1++ = 3;
	*ps1 = S->sFill;
	**ps1 = t1-*ps1;
	S->sFill = t1;

Finished:
	*ps2 = 0;
	TermFree(fun3,"AddWithPadic");
	AT.SortPadicMode = 0;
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

	if ( !PadicActive ) return(0);

	coef1 = term1+*term1; size1 = coef1[-1]; coef1 -= ABS(size1);
	coef2 = term2+*term2; size2 = coef2[-1]; coef2 -= ABS(size2);
	/* Compare1 validated the final object as the p-adic coefficient. */
	if ( AT.SortPadicMode == 3 ) {
		fun1 = term1+1; while ( fun1+fun1[1] < coef1 ) fun1 += fun1[1];
		fun2 = term2+1; while ( fun2+fun2[1] < coef2 ) fun2 += fun2[1];
	}
	else if ( AT.SortPadicMode == 1 ) {
		fun1 = term1+1; while ( fun1+fun1[1] < coef1 ) fun1 += fun1[1];
		fun2 = coef2;
	}
	else if ( AT.SortPadicMode == 2 ) {
		fun2 = term2+1; while ( fun2+fun2[1] < coef2 ) fun2 += fun2[1];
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
	if ( AT.SortPadicMode == 3 ) padicret = AddPadic(BHEAD fun3,fun1,fun2);
	else if ( AT.SortPadicMode == 1 )
		padicret = AddRatToPadic(BHEAD fun3,fun1,(UWORD *)coef2,size2);
	else padicret = AddRatToPadic(BHEAD fun3,fun2,(UWORD *)coef1,size1);
	if ( padicret ) {
		TermFree(fun3,"MergeWithPadic");
		AT.SortPadicMode = 0;
		return(0);
	}
	if ( AT.SortPadicMode == 3 ) {
		if ( fun1[1] + ABS(size1) == fun3[1] + 3 ) {
OnTopOf1:
			/* The new (padic_ + 1/1) fits exactly on top of the old suffix. */
			t1 = fun3; t2 = fun1;
			for ( i = 0; i < fun3[1]; i++ ) *t2++ = *t1++;
			*t2++ = 1; *t2++ = 1; *t2++ = 3;
			retval = 1;
		}
		else if ( fun1[1] + ABS(size1) > fun3[1] + 3 ) {
Shift1:
			/* There is slack in term1; shift the tail down and rewrite in place. */
			t2 = term1 + *term1; tt = t2;
			*--t2 = 3; *--t2 = 1; *--t2 = 1;
			t1 = fun3 + fun3[1];
			for ( i = 0; i < fun3[1]; i++ ) *--t2 = *--t1;
			t1 = fun1;
			while ( t1 > term1 ) *--t2 = *--t1;
			*t2 = tt-t2; term1 = t2;
			retval = 1;
		}
		else {
			jj = fun3[1]-fun1[1]+3-ABS(size1);
Over1:
			/* term1 needs to grow: move the start pointer back by jj words. */
			t2 = term1-jj; t1 = term1;
			while ( t1 < fun1 ) *t2++ = *t1++;
			term1 -= jj;
			*term1 += jj;
			for ( i = 0; i < fun3[1]; i++ ) *t2++ = fun3[i];
			*t2++ = 1; *t2++ = 1; *t2++ = 3;
			retval = 1;
		}
	}
	else if ( AT.SortPadicMode == 1 ) {
		if ( fun1[1] + ABS(size1) == fun3[1] + 3 ) goto OnTopOf1;
		else if ( fun1[1] + ABS(size1) > fun3[1] + 3 ) goto Shift1;
		else {
			jj = fun3[1]-fun1[1]+3-ABS(size1);
			goto Over1;
		}
	}
	else {
		if ( fun3[1] + 3 == ABS(size1) ) goto OnTopOf1;
		else if ( fun3[1] + 3 < ABS(size1) ) goto Shift1;
		else {
			jj = fun3[1]+3-ABS(size1);
			goto Over1;
		}
	}
	*interm1 = term1;
	TermFree(fun3,"MergeWithPadic");
	AT.SortPadicMode = 0;
	return(retval);
}
/*
 		#] MergeWithPadic :
  	#] Sorting :
*/
