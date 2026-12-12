/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <gmp.h>
#include "longlong.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "ecpp/impl.h"

/*
    Trial division of many candidate group orders m = N + 1 - t by all odd
    primes below a bound B. The primes are grouped into "chunks" whose
    product fits in a word; the residues of N + 1 and of t modulo the chunk
    products are computed with one pass over the limbs each, and
    divisibility by the individual primes is tested by multiplying with the
    inverse of p modulo 2^FLINT_BITS.
*/

void
ecpp_sieve_init(ecpp_sieve_t S, ulong B)
{
    n_primes_t it;
    ulong p, prod;
    slong np = 0, nc = 0, alloc = 64, calloc = 16;

    S->B = B;
    S->primes = flint_malloc(alloc * sizeof(ulong));
    S->pinv = flint_malloc(alloc * sizeof(ulong));
    S->plim = flint_malloc(alloc * sizeof(ulong));
    S->chunk = flint_malloc(calloc * sizeof(ulong));
    S->chunk_inv = flint_malloc(calloc * sizeof(ulong));
    S->chunk_norm = flint_malloc(calloc * sizeof(int));
    S->chunk_start = flint_malloc((calloc + 1) * sizeof(slong));

    n_primes_init(it);
    n_primes_next(it);  /* skip 2 */

    prod = 1;
    S->chunk_start[0] = 0;

    while ((p = n_primes_next(it)) < B)
    {
        ulong hi, lo;

        if (np == alloc)
        {
            alloc *= 2;
            S->primes = flint_realloc(S->primes, alloc * sizeof(ulong));
            S->pinv = flint_realloc(S->pinv, alloc * sizeof(ulong));
            S->plim = flint_realloc(S->plim, alloc * sizeof(ulong));
        }

        umul_ppmm(hi, lo, prod, p);
        if (hi != 0)
        {
            /* close the current chunk */
            if (nc + 1 >= calloc)
            {
                calloc *= 2;
                S->chunk = flint_realloc(S->chunk, calloc * sizeof(ulong));
                S->chunk_inv = flint_realloc(S->chunk_inv, calloc * sizeof(ulong));
                S->chunk_norm = flint_realloc(S->chunk_norm, calloc * sizeof(int));
                S->chunk_start = flint_realloc(S->chunk_start, (calloc + 1) * sizeof(slong));
            }
            S->chunk_norm[nc] = flint_clz(prod);
            S->chunk[nc] = prod << S->chunk_norm[nc];
            S->chunk_inv[nc] = n_preinvert_limb(S->chunk[nc]);
            nc++;
            S->chunk_start[nc] = np;
            prod = p;
        }
        else
        {
            prod = lo;
        }

        S->primes[np] = p;
        S->pinv[np] = n_binvert(p);
        S->plim[np] = UWORD_MAX / p;
        np++;
    }

    if (prod != 1)
    {
        if (nc + 1 >= calloc)
        {
            calloc *= 2;
            S->chunk = flint_realloc(S->chunk, calloc * sizeof(ulong));
            S->chunk_inv = flint_realloc(S->chunk_inv, calloc * sizeof(ulong));
            S->chunk_norm = flint_realloc(S->chunk_norm, calloc * sizeof(int));
            S->chunk_start = flint_realloc(S->chunk_start, (calloc + 1) * sizeof(slong));
        }
        S->chunk_norm[nc] = flint_clz(prod);
        S->chunk[nc] = prod << S->chunk_norm[nc];
        S->chunk_inv[nc] = n_preinvert_limb(S->chunk[nc]);
        nc++;
        S->chunk_start[nc] = np;
    }

    n_primes_clear(it);
    S->nprimes = np;
    S->nchunks = nc;
}

void
ecpp_sieve_clear(ecpp_sieve_t S)
{
    flint_free(S->primes);
    flint_free(S->pinv);
    flint_free(S->plim);
    flint_free(S->chunk);
    flint_free(S->chunk_inv);
    flint_free(S->chunk_norm);
    flint_free(S->chunk_start);
}

/* res[j] = x mod (chunk product j), x >= 0 */
void
ecpp_sieve_residues(ulong * res, const fmpz_t x, const ecpp_sieve_t S)
{
    ecpp_sieve_residues_range(res, x, S, 0, S->nchunks);
}

/* res[j] = x mod (chunk product j) for c0 <= j < c1 */
void
ecpp_sieve_residues_range(ulong * res, const fmpz_t x, const ecpp_sieve_t S, slong c0, slong c1)
{
    slong j, i, n;
    nn_srcptr xd;
    ulong tmp;

    if (!COEFF_IS_MPZ(*x))
    {
        tmp = *x;
        xd = &tmp;
        n = (tmp != 0);
    }
    else
    {
        xd = COEFF_TO_PTR(*x)->_mp_d;
        n = COEFF_TO_PTR(*x)->_mp_size;
    }

    if (n == 0)
    {
        for (j = c0; j < c1; j++)
            res[j] = 0;
        return;
    }

    /* four independent chains at a time for instruction level parallelism;
       the input is shifted by the per chunk normalization on the fly */
    for (j = c0; j + 4 <= c1; j += 4)
    {
        ulong d0 = S->chunk[j], d1 = S->chunk[j + 1], d2 = S->chunk[j + 2], d3 = S->chunk[j + 3];
        ulong i0 = S->chunk_inv[j], i1 = S->chunk_inv[j + 1], i2 = S->chunk_inv[j + 2], i3 = S->chunk_inv[j + 3];
        int n0 = S->chunk_norm[j], n1 = S->chunk_norm[j + 1], n2 = S->chunk_norm[j + 2], n3 = S->chunk_norm[j + 3];
        ulong r0, r1, r2, r3, q0, q1, q2, q3, l0, l1, l2, l3, hi, lo;

        /* x >> (FLINT_BITS - k) written as (x >> 1) >> (FLINT_BITS - 1 - k),
           which is also valid for k = 0 */
        hi = xd[n - 1];
        r0 = (hi >> 1) >> (FLINT_BITS - 1 - n0);
        r1 = (hi >> 1) >> (FLINT_BITS - 1 - n1);
        r2 = (hi >> 1) >> (FLINT_BITS - 1 - n2);
        r3 = (hi >> 1) >> (FLINT_BITS - 1 - n3);
        for (i = n - 1; i >= 0; i--)
        {
            hi = xd[i];
            lo = (i > 0) ? xd[i - 1] >> 1 : 0;
            l0 = (hi << n0) | (lo >> (FLINT_BITS - 1 - n0));
            l1 = (hi << n1) | (lo >> (FLINT_BITS - 1 - n1));
            l2 = (hi << n2) | (lo >> (FLINT_BITS - 1 - n2));
            l3 = (hi << n3) | (lo >> (FLINT_BITS - 1 - n3));
            udiv_qrnnd_preinv(q0, r0, r0, l0, d0, i0);
            udiv_qrnnd_preinv(q1, r1, r1, l1, d1, i1);
            udiv_qrnnd_preinv(q2, r2, r2, l2, d2, i2);
            udiv_qrnnd_preinv(q3, r3, r3, l3, d3, i3);
        }
        (void) q0; (void) q1; (void) q2; (void) q3;
        res[j] = r0 >> n0;
        res[j + 1] = r1 >> n1;
        res[j + 2] = r2 >> n2;
        res[j + 3] = r3 >> n3;
    }

    for ( ; j < c1; j++)
    {
        ulong d = S->chunk[j], dinv = S->chunk_inv[j], r, q, lo;
        int norm = S->chunk_norm[j];

        if (norm == 0)
        {
            r = 0;
            for (i = n - 1; i >= 0; i--)
                udiv_qrnnd_preinv(q, r, r, xd[i], d, dinv);
        }
        else
        {
            r = xd[n - 1] >> (FLINT_BITS - norm);
            for (i = n - 1; i > 0; i--)
            {
                lo = (xd[i] << norm) | (xd[i - 1] >> (FLINT_BITS - norm));
                udiv_qrnnd_preinv(q, r, r, lo, d, dinv);
            }
            lo = xd[0] << norm;
            udiv_qrnnd_preinv(q, r, r, lo, d, dinv);
        }

        (void) q;
        res[j] = r >> norm;
    }
}

/*
    Given the residues of m modulo the chunk products, divide out all the
    sieving primes from m (in place) and store the product of the removed
    factors (including powers of 2) in s.
*/
void
ecpp_sieve_remove(fmpz_t m, fmpz_t s, const ulong * mres, const ecpp_sieve_t S)
{
    fmpz_one(s);
    ecpp_sieve_remove_range(m, s, mres, S, 0, S->nchunks);
}

/* as above for the chunks c0 <= j < c1 (powers of 2 removed if c0 = 0);
   s is multiplied by the removed factors */
void
ecpp_sieve_remove_range(fmpz_t m, fmpz_t s, const ulong * mres, const ecpp_sieve_t S, slong c0, slong c1)
{
    slong j, i, e;

    if (c0 == 0)
    {
        e = fmpz_val2(m);
        if (e > 0)
        {
            fmpz_fdiv_q_2exp(m, m, e);
            fmpz_mul_2exp(s, s, e);
        }
    }

    for (j = c0; j < c1; j++)
    {
        ulong r = mres[j];

        for (i = S->chunk_start[j]; i < S->chunk_start[j + 1]; i++)
        {
            if (r * S->pinv[i] <= S->plim[i])
            {
                ulong p = S->primes[i];
                while (fmpz_divisible_ui(m, p))
                {
                    fmpz_divexact_ui(m, m, p);
                    fmpz_mul_ui(s, s, p);
                }
            }
        }
    }
}

/* res = (a - b) mod chunk products, entrywise */
void
ecpp_sieve_sub(ulong * res, const ulong * a, const ulong * b, const ecpp_sieve_t S)
{
    ecpp_sieve_sub_range(res, a, b, S, 0, S->nchunks);
}

void
ecpp_sieve_sub_range(ulong * res, const ulong * a, const ulong * b, const ecpp_sieve_t S, slong c0, slong c1)
{
    slong j;
    for (j = c0; j < c1; j++)
    {
        ulong d = S->chunk[j] >> S->chunk_norm[j];
        res[j] = (a[j] >= b[j]) ? a[j] - b[j] : a[j] + (d - b[j]);
    }
}

void
ecpp_sieve_add(ulong * res, const ulong * a, const ulong * b, const ecpp_sieve_t S)
{
    ecpp_sieve_add_range(res, a, b, S, 0, S->nchunks);
}

void
ecpp_sieve_add_range(ulong * res, const ulong * a, const ulong * b, const ecpp_sieve_t S, slong c0, slong c1)
{
    slong j;
    for (j = c0; j < c1; j++)
    {
        ulong d = S->chunk[j] >> S->chunk_norm[j];
        res[j] = (a[j] >= d - b[j]) ? a[j] - (d - b[j]) : a[j] + b[j];
    }
}

/* number of chunks containing only primes below B1 */
slong
ecpp_sieve_chunks_below(const ecpp_sieve_t S, ulong B1)
{
    slong j;
    for (j = 0; j < S->nchunks; j++)
        if (S->primes[S->chunk_start[j + 1] - 1] >= B1)
            break;
    return j;
}
