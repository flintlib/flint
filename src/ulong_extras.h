/*
    Copyright (C) 2006, 2007, 2008, 2009, 2016 William Hart
    Copyright (C) 2008 Peter Shrimpton
    Copyright (C) 2009 Tom Boothby
    Copyright (C) 2010 Fredrik Johansson
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef ULONG_EXTRAS_H
#define ULONG_EXTRAS_H

#ifdef ULONG_EXTRAS_INLINES_C
#define ULONG_EXTRAS_INLINE
#else
#define ULONG_EXTRAS_INLINE static inline
#endif

#include "limb_types.h"
#include "longlong.h"
#include "flint-mparam.h"  /* FLINT_PREINVERT_LIMB_USE_NATIVE */

#ifdef __cplusplus
extern "C" {
#endif

/* Randomisation *************************************************************/

ulong n_randlimb(flint_rand_t state);
ulong n_urandint(flint_rand_t state, ulong limit);
ulong n_randbits(flint_rand_t state, unsigned int bits);
ulong n_randprime(flint_rand_t state, ulong bits, int proved);
ulong n_randprime_mod(flint_rand_t state, ulong bits, ulong r, ulong m, int proved);

ulong n_randtest_bits(flint_rand_t state, int bits);
ulong n_randtest(flint_rand_t state);
ulong n_randtest_not_zero(flint_rand_t state);
ulong n_randtest_prime(flint_rand_t state, int proved);

ULONG_EXTRAS_INLINE ulong n_mulhi(ulong a, ulong b)
{
/* Experimental: see if the compiler generates better code than inline assembly */
#if FLINT_BITS == 64 && defined(__GNUC__)
    return ((__uint128_t) a * (__uint128_t) b) >> 64;
#else
    ulong hi, lo;
    umul_ppmm(hi, lo, a, b);
    return hi;
#endif
}

#if FLINT64
ULONG_EXTRAS_INLINE ulong _n_randlimb(flint_rand_t state)
{
    state->__randval = (state->__randval*UWORD(13282407956253574709) + UWORD(286824421));
    state->__randval2 = (state->__randval2*UWORD(7557322358563246341) + UWORD(286824421));

    return (state->__randval>>32) + ((state->__randval2>>32) << 32);
}
#else
ULONG_EXTRAS_INLINE ulong _n_randlimb(flint_rand_t state)
{
    state->__randval = (state->__randval*UWORD(1543932465) +  UWORD(1626832771));
    state->__randval2 = (state->__randval2*UWORD(2495927737) +  UWORD(1626832771));

    return (state->__randval>>16) + ((state->__randval2>>16) << 16);
}
#endif

ULONG_EXTRAS_INLINE ulong _n_randint(flint_rand_t state, ulong limit)
{
    if ((limit & (limit - 1)) == 0)
        return _n_randlimb(state) & (limit - 1);
    else
        return n_mulhi(_n_randlimb(state), limit);
}

/* Basic arithmetic **********************************************************/

ulong n_revbin(ulong in, ulong bits);

int n_divides(ulong * q, ulong n, ulong p);

/* Check d | n for odd d using Granlund-Montgomery, given
   inv1 = 1/d mod 2^FLINT_BITS, inv2 = floor(UWORD_MAX / d) */
ULONG_EXTRAS_INLINE int n_divisible_odd_gm(ulong n, ulong inv1, ulong inv2)
{
    return n * inv1 <= inv2;
}

ulong n_divrem2_precomp(ulong * q, ulong a, ulong n, double npre);
ulong n_divrem2_preinv(ulong * q, ulong a, ulong n, ulong ninv);
ulong n_div2_preinv(ulong a, ulong n, ulong ninv);

ULONG_EXTRAS_INLINE ulong
n_divrem_norm(ulong * q, ulong a, ulong n)
{
    ulong q0 = (a >= n);
    *q = q0;
    return a - (n & (-q0));
}

/*
   Barrett step of NMOD_RED (doc: algorithms/arithmetic/barrett#nmod), with
   the constant m = 2^(FLINT_BITS - 1) + floor(ninv / 2) derived from the
   inverse of n: for norm >= 1, the quotient estimate
   floor(a m / 2^(2 FLINT_BITS - 1 - norm)) is at most one too small.
*/
ULONG_EXTRAS_INLINE ulong
n_divrem_preinv_unnorm(ulong * q, ulong a, ulong n, ulong ninv, unsigned int norm)
{
    const ulong m = (ninv >> 1) | (UWORD(1) << (FLINT_BITS - 1));
    ulong q0, r;
    FLINT_ASSERT(norm >= 1);
    q0 = n_mulhi(a, m) >> (FLINT_BITS - 1 - norm);
    r = a - q0 * n;
    if (r >= n)
    {
        q0++;
        r -= n;
    }
    *q = q0;
    return r;
}

ULONG_EXTRAS_INLINE ulong
n_divrem_preinv(ulong * q, ulong a, ulong n, ulong ninv, unsigned int norm)
{
    if (norm == 0)
        return n_divrem_norm(q, a, n);
    else
        return n_divrem_preinv_unnorm(q, a, n, ninv, norm);
}

ulong n_factorial_mod2_preinv(ulong n, ulong p, ulong pinv);
ulong n_factorial_fast_mod2_preinv(ulong n, ulong p, ulong pinv);

ulong n_sqrt(ulong a);
ulong n_sqrtrem(ulong * r, ulong a);
int n_is_square(ulong x);
int n_is_squarefree(ulong n);

double n_cbrt_estimate(double a);
ulong n_cbrt(ulong a);
ulong n_cbrt_binary_search(ulong x);
ulong n_cbrt_chebyshev_approx(ulong n);
ulong n_cbrtrem(ulong* remainder, ulong n);

ulong n_pow(ulong n, ulong exp);
ulong _n_pow_check(ulong n, ulong exp);
ulong n_root(ulong n, ulong root);
ulong n_rootrem(ulong* remainder, ulong n, ulong root);
int n_is_perfect_power235(ulong n);
int n_is_perfect_power(ulong * root, ulong n);

int n_sizeinbase(ulong n, int base);
slong n_nonzero_sizeinbase10(ulong n);

ulong n_flog(ulong n, ulong b);
ulong n_clog(ulong n, ulong b);
ulong n_clog_2exp(ulong n, ulong b);

#ifndef __GMP_H__
#ifdef _MSC_VER
# define DECLSPEC_IMPORT __declspec(dllimport)
#else
# define DECLSPEC_IMPORT
#endif
DECLSPEC_IMPORT ulong __gmpn_gcd_11(ulong, ulong);
DECLSPEC_IMPORT ulong __gmpn_gcd_1(nn_srcptr, long int, ulong);
#undef DECLSPEC_IMPORT
#endif

ULONG_EXTRAS_INLINE
ulong n_gcd(ulong x, ulong y)
{
    if (x != 0 && y != 0)
    {
#ifdef FLINT_WANT_GMP_INTERNALS
        ulong mx, my, res;
        mx = flint_ctz(x);
        my = flint_ctz(y);
        x >>= mx;
        y >>= my;
        res = (x != 1 && y != 1) ? __gmpn_gcd_11(x, y) : 1;
        res <<= FLINT_MIN(mx, my);
        return res;
#else
        return __gmpn_gcd_1(&x, 1, y);
#endif
    }
    else
        return x + y;
}

ulong n_xgcd(ulong * a, ulong * b, ulong x, ulong y);
ulong n_gcdinv(ulong * a, ulong x, ulong y);
ulong n_CRT(ulong r1, ulong m1, ulong r2, ulong m2);

/* Checked arithmetic ********************************************************/

ULONG_EXTRAS_INLINE int n_mul_checked(ulong * a, ulong b, ulong c)
{
#if defined(__GNUC__)
    return __builtin_mul_overflow(b, c, a);
#else
	ulong ahi, alo;
	umul_ppmm(ahi, alo, b, c);
	*a = alo;
	return 0 != ahi;
#endif
}

ULONG_EXTRAS_INLINE int n_add_checked(ulong * a, ulong b, ulong c)
{
#if defined(__GNUC__)
    return __builtin_add_overflow(b, c, a);
#else
    int of = b + c < b;
    *a = b + c;
    return of;
#endif
}

ULONG_EXTRAS_INLINE int n_sub_checked(ulong * a, ulong b, ulong c)
{
#if defined(__GNUC__)
    return __builtin_sub_overflow(b, c, a);
#else
    int of = b < c;
    *a = b - c;
    return of;
#endif
}

/* Modular arithmetic ********************************************************/

ULONG_EXTRAS_INLINE double n_precompute_inverse(ulong n) { return (double) 1 / (double) n; }

ulong n_preinvert_limb(ulong n);
ulong n_preinvert_limb_prenorm(ulong n);

/* deprecated -- originally defined in longlong.h */
#define invert_limb(dinv, d) do { (dinv) = n_preinvert_limb_prenorm(d); } while (0)

ulong n_mod_precomp(ulong a, ulong n, double ninv);
ulong n_mod2_precomp(ulong a, ulong n, double ninv);
ulong n_mod2_preinv(ulong a, ulong n, ulong ninv);
ulong n_mod2_preinv_lazy(ulong a, ulong n, ulong ninv);

ulong n_ll_mod_preinv(ulong a_hi, ulong a_lo, ulong n, ulong ninv);
ulong n_lll_mod_preinv(ulong a_hi, ulong a_mi, ulong a_lo, ulong n, ulong ninv);

/* Barrett reduction of 2 or 3 words by n < 2^(FLINT_BITS - 1),
 * see doc: algorithms/arithmetic/barrett#two-words  */
ULONG_EXTRAS_INLINE void
n_ll_barrett_precomp_preinv(ulong * qhi, ulong * qlo, ulong * b1, ulong * b2,
                            ulong n, ulong ninv)
{
    unsigned int norm = flint_clz(n);
    ulong d = n << norm, q, r;

    FLINT_ASSERT(n >= 2);

    udiv_qrnnd_preinv(q, r, UWORD(1) << norm, UWORD(0), d, ninv);
    *qhi = q;
    *b1 = r >> norm;
    udiv_qrnnd_preinv(q, r, r, UWORD(0), d, ninv);
    *qlo = q;
    *b2 = r >> norm;
}

ULONG_EXTRAS_INLINE ulong
n_ll_mod_barrett(ulong hi, ulong lo, ulong n, ulong qhi, ulong qlo)
{
    ulong c2, c1, c0;

    FLINT_ASSERT(n < (UWORD(1) << (FLINT_BITS - 1)));

    FLINT_MPN_MUL_3P2X2(c2, c1, c0, qhi, qlo, hi, lo);
    (void) c1;
    (void) c0;
    lo -= c2 * n;
    return (lo >= n) ? lo - n : lo;
}

ULONG_EXTRAS_INLINE ulong
n_lll_mod_barrett(ulong y2, ulong y1, ulong y0, ulong n, ulong qhi, ulong qlo,
                  ulong b1, ulong b2)
{
    ulong h, l, t1, t0;

    umul_ppmm(h, l, y2, b2);
    umul_ppmm(t1, t0, y1, b1);
    add_ssaaaa(h, l, h, l, t1, t0);
    add_ssaaaa(h, l, h, l, UWORD(0), y0);
    return n_ll_mod_barrett(h, l, n, qhi, qlo);
}

/* Division by an invariant word d >= 1 with a multiplier of one word (Granlund-Montgomery,
 * in the variant of Robison), see doc: ulong_extras#div-precomp */
typedef struct
{
    ulong m;
    unsigned int e;
    unsigned int c;
}
n_div_precomp_struct;

typedef n_div_precomp_struct n_div_precomp_t[1];

/* from dinv = n_preinvert_limb(d), without a division: for d not a power
   of two, floor(2^(FLINT_BITS + e) / d) = (dinv >> 1) | 2^(FLINT_BITS - 1),
   the constant of NMOD_RED (see doc: algorithms/arithmetic/barrett#nmod),
   and the remainder of that division is -q d mod 2^FLINT_BITS */
ULONG_EXTRAS_INLINE void
n_div_precomp_init_preinv(n_div_precomp_t pre, ulong d, ulong dinv)
{
    pre->e = FLINT_BIT_COUNT(d) - 1;

    if ((d & (d - 1)) == 0)
    {
        pre->m = 0;
        pre->c = 0;
    }
    else
    {
        ulong q = (dinv >> 1) | (UWORD(1) << (FLINT_BITS - 1));
        ulong r = -(q * d);

        if (d - r < (UWORD(1) << pre->e))
        {
            pre->m = q + 1;
            pre->c = 0;
        }
        else
        {
            pre->m = q;
            pre->c = 1;
        }
    }
}

ULONG_EXTRAS_INLINE void
n_div_precomp_init(n_div_precomp_t pre, ulong d)
{
#if !FLINT_PREINVERT_LIMB_USE_NATIVE
    /* n_preinvert_limb avoids the two-word division here (slow, or C code
       on arm64): from the inverse, not needed for a power of two */
    n_div_precomp_init_preinv(pre, d, (d & (d - 1)) ? n_preinvert_limb(d) : 0);
#else
    pre->e = FLINT_BIT_COUNT(d) - 1;

    if ((d & (d - 1)) == 0)
    {
        pre->m = 0;
        pre->c = 0;
    }
    else
    {
        ulong q, r;
        udiv_qrnnd(q, r, UWORD(1) << pre->e, 0, d);
        if (d - r < (UWORD(1) << pre->e))
        {
            pre->m = q + 1;
            pre->c = 0;
        }
        else
        {
            pre->m = q;
            pre->c = 1;
        }
    }
#endif
}

ULONG_EXTRAS_INLINE ulong
n_div_precomp_m0(ulong x, const n_div_precomp_t pre)
{
    return x >> pre->e;
}

ULONG_EXTRAS_INLINE ulong
n_div_precomp_c0(ulong x, const n_div_precomp_t pre)
{
    return n_mulhi(x, pre->m) >> pre->e;
}

ULONG_EXTRAS_INLINE ulong n_incsat(ulong x)
{
    ulong t = x + 1;
    return (t > x) ? t : x;
}

/* Assumes x != UWORD_MAX */
ULONG_EXTRAS_INLINE ulong
n_div_precomp_c1_bounded(ulong x, const n_div_precomp_t pre)
{
    return n_mulhi(x + 1, pre->m) >> pre->e;
}

ULONG_EXTRAS_INLINE ulong
n_div_precomp_c1(ulong x, const n_div_precomp_t pre)
{
    return n_mulhi(n_incsat(x), pre->m) >> pre->e;
}

ULONG_EXTRAS_INLINE ulong
n_div_precomp(ulong x, const n_div_precomp_t pre)
{
    if (pre->m == 0)
        return x >> pre->e;
    else if (pre->c == 0)
        return n_mulhi(x, pre->m) >> pre->e;
    else
        return n_mulhi(n_incsat(x), pre->m) >> pre->e;
}

ULONG_EXTRAS_INLINE ulong
n_div_precomp_bounded(ulong x, const n_div_precomp_t pre)
{
    if (pre->m == 0)
        return x >> pre->e;
    else if (pre->c == 0)
        return n_mulhi(x, pre->m) >> pre->e;
    else
        return n_mulhi(x + 1, pre->m) >> pre->e;
}

ULONG_EXTRAS_INLINE ulong
n_rem_precomp_m0(ulong x, ulong FLINT_UNUSED(d), const n_div_precomp_t pre)
{
    return x & ((UWORD(1) << pre->e) - 1);
}

ULONG_EXTRAS_INLINE ulong
n_rem_precomp_c0(ulong x, ulong d, const n_div_precomp_t pre)
{
    return x - d * n_div_precomp_c0(x, pre);
}

ULONG_EXTRAS_INLINE ulong
n_rem_precomp_c1(ulong x, ulong d, const n_div_precomp_t pre)
{
    return x - d * n_div_precomp_c1(x, pre);
}

ULONG_EXTRAS_INLINE ulong
n_rem_precomp_bounded(ulong x, ulong d, const n_div_precomp_t pre)
{
    return x - d * n_div_precomp_bounded(x, pre);
}

ULONG_EXTRAS_INLINE ulong
n_rem_precomp_c1_bounded(ulong x, ulong d, const n_div_precomp_t pre)
{
    return x - d * n_div_precomp_c1_bounded(x, pre);
}

ULONG_EXTRAS_INLINE ulong
n_rem_precomp(ulong x, ulong d, const n_div_precomp_t pre)
{
    return x - d * n_div_precomp(x, pre);
}

ULONG_EXTRAS_INLINE ulong
n_divrem_precomp_m0(ulong * r, ulong x, ulong d, const n_div_precomp_t pre)
{
    ulong q = n_div_precomp_m0(x, pre);
    *r = x - d * q;
    return q;
}

ULONG_EXTRAS_INLINE ulong
n_divrem_precomp_c0(ulong * r, ulong x, ulong d, const n_div_precomp_t pre)
{
    ulong q = n_div_precomp_c0(x, pre);
    *r = x - d * q;
    return q;
}

ULONG_EXTRAS_INLINE ulong
n_divrem_precomp_c1(ulong * r, ulong x, ulong d, const n_div_precomp_t pre)
{
    ulong q = n_div_precomp_c1(x, pre);
    *r = x - d * q;
    return q;
}

ULONG_EXTRAS_INLINE ulong
n_divrem_precomp_c1_bounded(ulong * r, ulong x, ulong d, const n_div_precomp_t pre)
{
    ulong q = n_div_precomp_c1_bounded(x, pre);
    *r = x - d * q;
    return q;
}

ULONG_EXTRAS_INLINE ulong
n_divrem_precomp(ulong * r, ulong x, ulong d, const n_div_precomp_t pre)
{
    ulong q = n_div_precomp(x, pre);
    *r = x - d * q;
    return q;
}

ULONG_EXTRAS_INLINE ulong
n_divrem_precomp_bounded(ulong * r, ulong x, ulong d, const n_div_precomp_t pre)
{
    ulong q = n_div_precomp_bounded(x, pre);
    *r = x - d * q;
    return q;
}

ulong n_mulmod_precomp(ulong a, ulong b, ulong n, double ninv);
ulong n_mulmod_preinv(ulong a, ulong b, ulong n, ulong ninv, ulong norm);

ULONG_EXTRAS_INLINE
ulong n_mulmod2_preinv(ulong a, ulong b, ulong n, ulong ninv)
{
    ulong p1, p2;

    FLINT_ASSERT(n != 0);

    umul_ppmm(p1, p2, a, b);
    return n_ll_mod_preinv(p1, p2, n, ninv);
}

ULONG_EXTRAS_INLINE
ulong n_mulmod2(ulong a, ulong b, ulong n)
{
    ulong p1, p2, ninv;

    FLINT_ASSERT(n != 0);

    ninv = n_preinvert_limb(n);
    umul_ppmm(p1, p2, a, b);
    return n_ll_mod_preinv(p1, p2, n, ninv);
}

ulong n_powmod_ui_precomp(ulong a, ulong exp, ulong n, double npre);
ulong n_powmod_ui_preinv(ulong a, ulong exp, ulong n, ulong ninv, ulong norm);
ulong n_powmod_precomp(ulong a, slong exp, ulong n, double npre);

ULONG_EXTRAS_INLINE
ulong n_powmod(ulong a, slong exp, ulong n)
{
   double npre = n_precompute_inverse(n);

   return n_powmod_precomp(a, exp, n, npre);
}

ulong n_powmod2_fmpz_preinv(ulong a, const fmpz_t exp, ulong n, ulong ninv);
ulong n_powmod2_preinv(ulong a, slong exp, ulong n, ulong ninv);
ulong n_powmod2_ui_preinv(ulong a, ulong exp, ulong n, ulong ninv);

ULONG_EXTRAS_INLINE
ulong n_powmod2(ulong a, slong exp, ulong n)
{
   ulong ninv;

   FLINT_ASSERT(n != 0);

   ninv = n_preinvert_limb(n);

   return n_powmod2_preinv(a, exp, n, ninv);
}

ULONG_EXTRAS_INLINE
ulong n_addmod(ulong x, ulong y, ulong n)
{
    FLINT_ASSERT(x < n);
    FLINT_ASSERT(y < n);
    FLINT_ASSERT(n != 0);

    return (n - y > x ? x + y : x + y - n);
}

ULONG_EXTRAS_INLINE
ulong n_submod(ulong x, ulong y, ulong n)
{
    FLINT_ASSERT(x < n);
    FLINT_ASSERT(y < n);
    FLINT_ASSERT(n != 0);

    return (y > x ? x - y + n : x - y);
}

ULONG_EXTRAS_INLINE
ulong n_negmod(ulong x, ulong n)
{
    FLINT_ASSERT(x < n);
    FLINT_ASSERT(n != 0);

    return n_submod(0, x, n);
}

ulong n_sqrtmod(ulong a, ulong p);
slong n_sqrtmod_2pow(ulong ** sqrt, ulong a, slong exp);
slong n_sqrtmod_primepow(ulong ** sqrt, ulong a, ulong p, slong exp);
slong n_sqrtmodn(ulong ** sqrt, ulong a, n_factor_t * fac);

ULONG_EXTRAS_INLINE
ulong n_invmod(ulong x, ulong y)
{
   ulong r, g;

   g = n_gcdinv(&r, x, y);
   if (g != 1)
      flint_throw(FLINT_IMPINV, "Cannot invert modulo %wd*%wd\n", g, y/g);

   return r;
}

/* a^(-1) mod B for odd a by Hurchalla's method (arXiv:2204.04342),
   starting from an 8-bit inverse read from a table: one Newton step less
   than the table-free start (3 a) ^ 2, which costs about one cycle of
   latency (the load) but saves two multiplications */
FLINT_DLL extern const unsigned char flint_binvert_limb_tab[128];

ULONG_EXTRAS_INLINE
ulong n_binvert(ulong a)
{
    ulong r, y;

    r = flint_binvert_limb_tab[(a / 2) & 0x7F];     /* 8 bits */
    y = 1 - a * r;
    r = r * (1 + y);                                /* 16 bits */
    y *= y;
    r = r * (1 + y);                                /* 32 bits */
#if FLINT_BITS == 64
    y *= y;
    r = r * (1 + y);                                /* 64 bits */
#endif
    return r;
}

ULONG_EXTRAS_INLINE
ulong n_barrett_precomp(ulong n)
{
    ulong q, r;
    FLINT_ASSERT(n >= 2);
    udiv_qrnnd(q, r, UWORD(1), UWORD(0), n);
    return q;
}

/* floor((2^FLINT_BITS - 1) / n) from the inverse of n, without a division:
   floor(m / 2^(FLINT_BITS - 1 - norm)) with m as in n_divrem_preinv_unnorm */
ULONG_EXTRAS_INLINE
ulong n_barrett_precomp_preinv(ulong n, ulong ninv)
{
    FLINT_ASSERT(n != 0);
    return ((ninv >> 1) | (UWORD(1) << (FLINT_BITS - 1))) >> (FLINT_BITS - 1 - flint_clz(n));
}

ULONG_EXTRAS_INLINE
ulong n_mod_barrett_lazy(ulong x, ulong n, ulong npre)
{
    return x - n_mulhi(x, npre) * n;
}

ULONG_EXTRAS_INLINE
ulong n_mod_barrett(ulong x, ulong n, ulong npre)
{
    ulong y = n_mod_barrett_lazy(x, n, npre);
    if (y >= n)
        y -= n;
    return y;
}

ULONG_EXTRAS_INLINE
ulong n_lemire_precomp(ulong n)
{
    return UWORD_MAX / n + 1;
}

/* n_lemire_precomp(n) from the inverse of n, without a division */
ULONG_EXTRAS_INLINE
ulong n_lemire_precomp_preinv(ulong n, ulong ninv)
{
    return n_barrett_precomp_preinv(n, ninv) + 1;
}

ULONG_EXTRAS_INLINE
ulong n_mod_lemire(ulong x, ulong n, ulong npre)
{
    return n_mulhi(n, x * npre);
}

/* Double-limb arithmetic. */

void n_ll_small_preinv(nn_ptr minv, nn_srcptr m);
void n_ll_small_powmod_triple(nn_ptr res1, nn_ptr res2, nn_ptr res3, ulong b1,
    ulong b2, ulong b3, nn_srcptr exp, nn_srcptr m, nn_srcptr minv);
void n_ll_small_2_powmod(nn_ptr res, nn_srcptr exp, nn_srcptr m, nn_srcptr minv);

/* Modular multiplication with fixed operand **********************************/

ULONG_EXTRAS_INLINE
ulong n_mulmod_precomp_shoup(ulong a, ulong n)
{
    ulong a_precomp, r;
    udiv_qrnnd(a_precomp, r, a, UWORD(0), n);
    return a_precomp;
}

ULONG_EXTRAS_INLINE
ulong n_mulmod_shoup(ulong a, ulong b, ulong a_precomp, ulong n)
{
    ulong res, p_hi = n_mulhi(a_precomp, b);

    res = a * b - p_hi * n;

    if (res >= n)
        res -= n;

    return res;
}

ULONG_EXTRAS_INLINE
void n_mulmod_precomp_shoup_quo_rem(ulong * a_pr_quo, ulong * a_pr_rem, ulong a, ulong n)
{
    udiv_qrnnd(*a_pr_quo, *a_pr_rem, a, UWORD(0), n);
}

ULONG_EXTRAS_INLINE
ulong n_mulmod_precomp_shoup_preinv(ulong a, ulong n, ulong ninv)
{
    ulong a_precomp, r;
    unsigned int norm = flint_clz(n);
    FLINT_ASSERT(a < n);
    /* a B / n == (a 2^norm) B / (n 2^norm): normalised divisor,  */
    /* and high word is below it (since a < n)                    */
    udiv_qrnnd_preinv(a_precomp, r, a << norm, UWORD(0), n << norm, ninv);
    (void) r;
    return a_precomp;
}

ULONG_EXTRAS_INLINE
void n_mulmod_precomp_shoup_quo_rem_preinv(ulong * a_pr_quo, ulong * a_pr_rem,
                                           ulong a, ulong n, ulong ninv)
{
    ulong r;
    unsigned int norm = flint_clz(n);
    FLINT_ASSERT(a < n);
    udiv_qrnnd_preinv(*a_pr_quo, r, a << norm, UWORD(0), n << norm, ninv);
    *a_pr_rem = r >> norm;
}

ULONG_EXTRAS_INLINE
ulong n_mulmod_precomp_shoup_rem_from_quo(ulong a_pr_quo, ulong n)
{
    return - a_pr_quo * n;
}

ULONG_EXTRAS_INLINE
void n_mulmod_and_precomp_shoup(ulong * ab, ulong * ab_precomp,
                                ulong a, ulong b,
                                ulong a_pr_quo, ulong a_pr_rem, ulong b_precomp,
                                ulong n)
{
    ulong p_hi, p_lo;

    umul_ppmm(p_hi, *ab_precomp, a_pr_quo, b);
    *ab = a * b - p_hi * n;
    if (*ab >= n)
        *ab -= n;

    umul_ppmm(p_hi, p_lo, b_precomp, a_pr_rem);
    p_lo = b * a_pr_rem - p_hi * n;
    *ab_precomp += p_hi;
    if (p_lo >= n)
        *ab_precomp += 1;
}


/* Primitive roots and discrete logarithms ***********************************/

ulong n_quadratic_nonresidue(ulong n);
ulong n_primitive_root_prime_prefactor(ulong p, n_factor_t * factors);
ulong n_primitive_root_prime(ulong p);

ulong n_discrete_log_bsgs(ulong b, ulong a, ulong n);

/* Special functions *********************************************************/

int n_jacobi(slong x, ulong y);
int n_jacobi_unsigned(ulong x, ulong y);
int _n_jacobi_unsigned(ulong x, ulong y, unsigned int r);

int n_moebius_mu(ulong n);
void n_moebius_mu_vec(int * mu, ulong len);

ulong n_euler_phi(ulong n);

/* Primality *****************************************************************/

#define FLINT_NUM_PRIMES_SMALL 172
#define FLINT_PRIMES_SMALL_CUTOFF 1030
#define FLINT_PSEUDOSQUARES_CUTOFF 1000
#define FLINT_PRIMES_TAB_DEFAULT_CUTOFF 1000000
#define FLINT_PRIME_PI_ODD_LOOKUP_CUTOFF 311
#define FLINT_SIEVE_SIZE 65536

#if FLINT64
# define UWORD_MAX_PRIME UWORD(18446744073709551557)
#else
# define UWORD_MAX_PRIME UWORD(4294967291)
#endif

FLINT_DLL extern const unsigned int flint_primes_small[];

extern FLINT_TLS_PREFIX ulong * _flint_primes[FLINT_BITS];
extern FLINT_TLS_PREFIX double * _flint_prime_inverses[FLINT_BITS];
extern FLINT_TLS_PREFIX slong _flint_primes_used;

void n_primes_init(n_primes_t iter);
void n_primes_clear(n_primes_t iter);

void n_primes_extend_small(n_primes_t iter, ulong bound);
void n_primes_sieve_range(n_primes_t iter, ulong a, ulong b);
void n_primes_jump_after(n_primes_t iter, ulong n);

ulong n_primes_next(n_primes_t iter);

void n_compute_primes(ulong num_primes);
void n_cleanup_primes(void);

const ulong * n_primes_arr_readonly(ulong n);
const double * n_prime_inverses_arr_readonly(ulong n);

int n_is_probabprime(ulong n);
int n_is_probabprime_fermat(ulong n, ulong i);
int n_is_probabprime_fibonacci(ulong n);
int n_is_probabprime_lucas(ulong n);
int n_is_probabprime_BPSW(ulong n);

int n_is_strong_probabprime_precomp(ulong n, double npre, ulong a, ulong d);
int n_is_strong_probabprime2_preinv(ulong n, ulong ninv, ulong a, ulong d);

int n_is_prime(ulong n);
int n_is_prime_odd_no_trial(ulong n);
int n_is_prime_pseudosquare(ulong n);
int n_is_prime_pocklington(ulong n, ulong iterations);

ulong n_nth_prime(ulong n);
void n_nth_prime_bounds(ulong *lo, ulong *hi, ulong n);

ulong n_prime_pi(ulong n);
void n_prime_pi_bounds(ulong *lo, ulong *hi, ulong n);

ulong n_nextprime(ulong n, int FLINT_UNUSED(proved));

int n_ll_is_prime(ulong nhi, ulong nlo);
int n_ll_is_prime_miller(ulong nhi, ulong nlo);
int n_ll_is_prime_sw(ulong nhi, ulong nlo);
int n_ll_is_strong_probabprime2(ulong nhi, ulong nlo);
int n_ll_is_strong_probabprime(ulong nhi, ulong nlo, ulong ahi, ulong alo);
int n_ll_sqrtmod(nn_ptr r, ulong ahi, ulong alo, ulong nhi, ulong nlo);

/* Factorisation *************************************************************/

#define FLINT_FACTOR_TRIAL_PRIMES_BEFORE_PRIMALITY_TEST 64

/* This happens to be exactly the 16-bit primes. */
#define FLINT_FACTOR_TRIAL_PRIMES 6542
/* First omitted prime p. Factors < p^2 after trial division are guaranteed
   to be prime. */
#define FLINT_FACTOR_TRIAL_PRIMES_PRIME UWORD(65537)
#if FLINT_BITS == 64
#define FLINT_FACTOR_TRIAL_CUTOFF (FLINT_FACTOR_TRIAL_PRIMES_PRIME * FLINT_FACTOR_TRIAL_PRIMES_PRIME)
#else
#define FLINT_FACTOR_TRIAL_CUTOFF UWORD_MAX
#endif

#define FLINT_FACTOR_SQUFOF_ITERS 50000
#define FLINT_FACTOR_ONE_LINE_MAX (UWORD(1)<<50)
#define FLINT_FACTOR_ONE_LINE_ITERS 40000
#define FLINT_FACTOR_POLLARD_BRENT_MIN (UWORD(1)<<38)
#define FLINT_FACTOR_POLLARD_BRENT_ITERS 32768

ULONG_EXTRAS_INLINE void n_factor_init(n_factor_t * factors) { factors->num = 0; }

ulong n_factor_evaluate(const n_factor_t * fac);

void n_factor(n_factor_t * factors, ulong n, int FLINT_UNUSED(proved));

void n_factor_insert(n_factor_t * factors, ulong p, ulong exp);

ulong n_factor_trial_range(n_factor_t * factors, ulong n, ulong start, ulong num_primes);
ulong n_factor_trial_partial(n_factor_t * factors, ulong n, ulong * prod, ulong num_primes, ulong limit);
ulong n_factor_trial(n_factor_t * factors, ulong n, ulong num_primes);
ulong n_factor_partial(n_factor_t * factors, ulong n, ulong limit, int proved);

ulong n_factor_power235(ulong *exp, ulong n);
ulong n_factor_one_line(ulong n, ulong iters);
ulong n_factor_lehman(ulong n);

ulong n_ll_factor_SQUFOF(ulong nhi, ulong nlo, ulong iters);
int n_ll_factor_rho(nn_ptr factor, ulong nhi, ulong nlo, ulong max_tries, ulong max_iters);
int n_ll_factor_ecm(nn_ptr factor, ulong nhi, ulong nlo, ulong curves, ulong B1, ulong B2, flint_rand_t state);
ulong n_factor_SQUFOF(ulong n, ulong iters);

ulong n_factor_pp1(ulong n, ulong B1, ulong c);
ulong n_factor_pp1_wrapper(ulong n);

int n_factor_pollard_brent_single(ulong *factor, ulong n, ulong ai, ulong xi, ulong max_iters);
int n_factor_pollard_brent(ulong *factor, flint_rand_t state, ulong n_in, ulong max_tries, ulong max_iters);

int n_remove(ulong * n, ulong p);
int n_remove2_precomp(ulong * n, ulong p, double ppre);

/* ECM functions *************************************************************/

typedef struct
{
    ulong x, z;        /* the coordinates */
    ulong a24;         /* value (a + 2)/4 */
    ulong ninv;
    ulong normbits;
    ulong one;

    unsigned char *GCD_table; /* checks whether baby step int is
                                 coprime to Primorial or not */
    unsigned char **prime_table;
}
n_ecm_s;

typedef n_ecm_s n_ecm_t[1];

void n_factor_ecm_double(ulong *x, ulong *z, ulong x0, ulong z0, ulong n, n_ecm_t n_ecm_inf);
void n_factor_ecm_add(ulong *x, ulong *z, ulong x1, ulong z1, ulong x2, ulong z2, ulong x0, ulong z0, ulong n, n_ecm_t n_ecm_inf);
void n_factor_ecm_mul_montgomery_ladder(ulong *x, ulong *z, ulong x0, ulong z0, ulong k, ulong n, n_ecm_t n_ecm_inf);
int n_factor_ecm_select_curve(ulong *f, ulong sig, ulong n, n_ecm_t n_ecm_inf);

int n_factor_ecm(ulong *f, ulong curves, ulong B1, ulong B2, flint_rand_t state, ulong n);
int n_factor_ecm_stage_I(ulong *f, const ulong *prime_array, ulong num, ulong B1, ulong n, n_ecm_t n_ecm_inf);
int n_factor_ecm_stage_II(ulong *f, ulong B1, ulong B2, ulong P, ulong n, n_ecm_t n_ecm_inf);

#ifdef __cplusplus
}
#endif

#endif
