/*
    Copyright (C) 2012 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef BERNOULLI_H
#define BERNOULLI_H

#include <math.h>
#include "arith.h"
#include "arb_types.h"

#ifdef __cplusplus
extern "C" {
#endif

extern slong FLINT_TLS_PREFIX bernoulli_cache_num;

extern FLINT_TLS_PREFIX fmpq * bernoulli_cache;

void bernoulli_cache_compute(slong n);
void bernoulli_cache_clear(void);

/*
Crude bound for the bits in d(n) = denom(B_n).
By von Staudt-Clausen, d(n) = prod_{p-1 | n} p
    <= prod_{k | n} 2k
    <= n^{sigma_0(n)}.

We get a more accurate estimate taking the square root of this.
Further, at least for sufficiently large n,
sigma_0(n) < exp(1.066 log(n) / log(log(n))).
*/
FLINT_FORCE_INLINE slong bernoulli_denom_size(slong n)
{
    return 0.5 * 1.4427 * log(n) * pow(n, 1.066 / log(log(n)));
}

FLINT_FORCE_INLINE slong bernoulli_zeta_terms(ulong s, slong prec)
{
    slong N;
    N = pow(2.0, (prec + 1.0) / (s - 1.0));
    N += ((N % 2) == 0);
    return N;
}

FLINT_FORCE_INLINE slong bernoulli_power_prec(slong i, ulong s1, slong wp)
{
    slong p = wp - s1 * log(i) * 1.44269504088896341;
    return FLINT_MAX(p, 10);
}

/* we should technically add O(log(n)) guard bits, but this is unnecessary
   in practice since the denominator estimate is quite a bit larger
   than the true denominators
 */
FLINT_FORCE_INLINE slong bernoulli_global_prec(ulong nmax)
{
    return arith_bernoulli_number_size(nmax) + bernoulli_denom_size(nmax);
}


/* avoid potential numerical problems for very small n */
#define BERNOULLI_REV_MIN 32

/* the largest index of the reverse iterator */
#if FLINT_BITS == 64
#define BERNOULLI_REV_NMAX (UWORD(1) << 30)
#else
#define BERNOULLI_REV_NMAX (UWORD(1) << 24)
#endif

typedef struct
{
    ulong n;            /* the index of the next number */
    void * data;        /* the state (see rev.c), NULL for n < 32 */
}
bernoulli_rev_struct;

typedef bernoulli_rev_struct bernoulli_rev_t[1];

void bernoulli_rev_init(bernoulli_rev_t iter, ulong nmax);

void bernoulli_rev_next(fmpz_t numer, fmpz_t denom, bernoulli_rev_t iter);

void bernoulli_rev_clear(bernoulli_rev_t iter);

void bernoulli_fmpq_vec_no_cache(fmpq * res, ulong a, slong num);

/* cache limit for functions that read long ranges of Bernoulli numbers */

FLINT_DLL extern slong bernoulli_cache_max_num;

/* descending reads: from the cache below the limit, otherwise generated
   on the fly by a reverse iterator */

#define BERNOULLI_CACHED_REV_WINDOW 8

typedef struct
{
    slong cache_num;        /* indices < cache_num are read from the cache */
    ulong nmax;             /* the largest index that can be read */
    int have_rev;
    bernoulli_rev_t rev;
    fmpq buf[BERNOULLI_CACHED_REV_WINDOW];
    fmpq zero;
}
bernoulli_cached_rev_struct;

typedef bernoulli_cached_rev_struct bernoulli_cached_rev_t[1];

void bernoulli_cached_rev_init(bernoulli_cached_rev_t B, ulong nmax);
const fmpq * bernoulli_cached_rev_get(bernoulli_cached_rev_t B, ulong n);
void bernoulli_cached_rev_clear(bernoulli_cached_rev_t B);

#define BERNOULLI_ENSURE_CACHED(n) \
  do { \
    slong __n = (n); \
    if (__n >= bernoulli_cache_num) \
        bernoulli_cache_compute(__n + 1); \
  } while (0); \

slong bernoulli_bound_2exp_si(ulong n);

ulong bernoulli_mod_p_harvey(ulong k, ulong p);

void _bernoulli_fmpq_ui_multi_mod(fmpz_t num, fmpz_t den, ulong n, double alpha);
void _bernoulli_fmpq_ui_zeta(fmpz_t num, fmpz_t den, ulong n);
void _bernoulli_fmpq_ui(fmpz_t num, fmpz_t den, ulong n);
void bernoulli_fmpq_ui(fmpq_t b, ulong n);

#ifdef __cplusplus
}
#endif

#endif
