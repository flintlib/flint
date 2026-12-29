/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "fft_small.h"

/* The number of primes chosen for len products of entries in [0, n]: the
   product of the primes exceeds len n^2, and one prime less would not reach
   len n^2 (1 + 2^-15)^2, nor len 2^(2b) if the bound used is this one. */
static void
check_plan_bound(ulong len, ulong n, const fmpz * prods, mpn_ctx_t R)
{
    fft_small_plan_t P;
    nmod_t mod;
    fmpz_t c, d;
    int ok;

    nmod_init(&mod, n);
    fmpz_init_set_ui(c, n);
    fmpz_init(d);
    fmpz_mul(c, c, c);
    fmpz_mul_ui(c, c, len);

    P->R = R;
    ok = _fft_small_plan_set_bound_reduced(P, len, mod);
    ok = ok && P->np >= 1 && P->np <= 4 && P->bound_c == len
            && P->bound_e == 2 * NMOD_BITS(mod);
    /* n = 1: only products equal to 0 modulo n */
    ok = ok && (n == 1 || fmpz_cmp(prods + P->np, c) > 0);

    if (ok && P->np > 1)
    {
        if (FLINT_BIT_COUNT(len) <= 32)
        {
            /* prods[np - 1] 2^30 < c (2^15 + 1)^2 */
            fmpz_mul_ui(c, c, UWORD(32769) * UWORD(32769));
            fmpz_mul_2exp(d, prods + P->np - 1, 30);
        }
        else
        {
            fmpz_set_ui(c, len);
            fmpz_mul_2exp(c, c, 2 * NMOD_BITS(mod));
            fmpz_set(d, prods + P->np - 1);
        }

        ok = fmpz_cmp(d, c) < 0;
    }

    if (!ok)
        flint_throw(FLINT_TEST_FAIL, "bound: n = %wu, len = %wu, np = %wu\n",
                    n, len, P->np);

    fmpz_clear(c);
    fmpz_clear(d);
}

/* The product of 1 + x + ... + x^(an-1) and 1 + x + ... + x^(bn-1), times c^2,
   for c = n - 1 or c = n: the largest coefficients. */
static void
check_plan_product(ulong an, ulong bn, ulong n, int full, mpn_ctx_t R)
{
    ulong zn = an + bn - 1, i;
    nmod_t mod;
    nn_ptr a, z;

    nmod_init(&mod, n);
    a = _nmod_vec_init(n_max(an, bn));
    z = _nmod_vec_init(zn);

    for (i = 0; i < n_max(an, bn); i++)
        a[i] = n - !full;

    for (int tr = 0; tr <= 1; tr++)
    {
        ulong len = tr ? bn : zn;

        /* z[i] is the sum of cnt products, equal to 1 or 0 modulo n */
        if (tr)
            _nmod_poly_mul_tr_mpn_ctx(z, len, a, an, a, n_max(an, bn), mod, R);
        else
            _nmod_poly_mul_mid_mpn_ctx(z, 0, len, a, an, a, bn, mod, R);

        for (i = 0; i < len; i++)
        {
            ulong cnt = tr ? n_min(an, n_max(an, bn) - i)
                           : n_min(n_min(an, bn), n_min(i + 1, zn - i));

            if (z[i] != (full ? 0 : cnt % n))
                flint_throw(FLINT_TEST_FAIL, "%s: n = %wu, entries %wu, "
                    "an = %wu, bn = %wu, i = %wu, got %wu\n",
                    tr ? "transposed" : "product", n, a[0], an, bn, i, z[i]);
        }
    }

    _nmod_vec_clear(a);
    _nmod_vec_clear(z);
}

/* K products of the same kind, accumulated in transform space */
static void
check_plan_sum(ulong K, ulong an, ulong n, mpn_ctx_t R)
{
    ulong zn = 2 * an - 1, i;
    nmod_t mod;
    nn_ptr a, z;
    fft_small_plan_t P;
    fft_small_op_t A, Z;

    nmod_init(&mod, n);
    a = _nmod_vec_init(an);
    z = _nmod_vec_init(zn);

    for (i = 0; i < an; i++)
        a[i] = n - 1;

    if (!fft_small_plan_init_nmod(P, R, 0, zn, zn, _fft_small_len_trunc(an),
                                  K * an, 0, mod, 0))
        flint_throw(FLINT_TEST_FAIL, "no plan: n = %wu, an = %wu, K = %wu\n",
                    n, an, K);

    fft_small_op_init(A, P);
    fft_small_op_init(Z, P);
    fft_small_fft_nmod(A, a, an, _fft_small_op_trunc(an, P), mod, P);
    fft_small_op_mul(Z, A, A, P);
    for (i = 1; i < K; i++)
        fft_small_op_addmul(Z, A, A, P);
    fft_small_ifft(Z, P);
    fft_small_export_nmod(z, Z, mod, P);

    for (i = 0; i < zn; i++)
        if (z[i] != nmod_set_ui(K * n_min(i + 1, zn - i), mod))
            flint_throw(FLINT_TEST_FAIL, "sum: n = %wu, an = %wu, K = %wu, "
                        "i = %wu, got %wu\n", n, an, K, i, z[i]);

    fft_small_op_clear(A);
    fft_small_op_clear(Z);
    fft_small_plan_clear(P);
    _nmod_vec_clear(a);
    _nmod_vec_clear(z);
}

TEST_FUNCTION_START(_fft_small_plan_set_bound_reduced, state)
{
    mpn_ctx_t R;
    fmpz prods[5];
    fmpz_t q;
    ulong b, k, i;

    mpn_ctx_init(R, UWORD(0x0003f00000000001));

    fmpz_init(q);
    fmpz_init_set_ui(prods + 0, 1);
    for (k = 1; k <= 4; k++)
    {
        fmpz_init(prods + k);
        fmpz_mul_ui(prods + k, prods + k - 1, R->ffts[k - 1].mod.n);
    }

    for (b = 1; b <= FLINT_BITS; b++)
    {
        ulong lo = UWORD(1) << (b - 1), hi = lo + (lo - 1);
        ulong ns[8];

        /* just above 2^(b-1), just below 2^b, and random */
        ns[0] = lo;
        ns[1] = n_min(lo + 1, hi);
        ns[2] = n_min(lo + 1 + n_randint(state, 1000), hi);
        ns[3] = lo + n_randint(state, lo);
        ns[4] = lo + n_randint(state, lo);
        ns[5] = n_max(hi - n_randint(state, 1000) % lo, lo);
        ns[6] = n_max(hi - 1, lo);
        ns[7] = hi;

        for (i = 0; i < 8; i++)
        {
            ulong n = ns[i], j;

            for (j = 0; j < FLINT_BITS; j++)
            {
                check_plan_bound(UWORD(1) << j, n, prods, R);
                check_plan_bound(UWORD_MAX >> j, n, prods, R);
            }

            for (j = 0; j < 100 * flint_test_multiplier(); j++)
                check_plan_bound(n_randtest_not_zero(state), n, prods, R);

            for (k = 1; k <= 3; k++)
            {
                /* around the longest length for k primes, for the exact
                   bound and for the one used */
                ulong s = (b > 16) ? b - 16 : 0, t = ((n - 1) >> s) + 1, len;

                fmpz_fdiv_q_ui(q, prods + k, n);
                fmpz_fdiv_q_ui(q, q, n);
                if (fmpz_sgn(q) == 0 || !fmpz_abs_fits_ui(q))
                    continue;

                len = fmpz_get_ui(q);
                for (j = 0; j < 10; j++)
                {
                    check_plan_bound(len + j - n_min(len + j - 1, 5), n, prods, R);
                    check_plan_bound(n_max(len >> j, 1), n, prods, R);
                    check_plan_bound(n_max(len - (len >> (14 + j)), 1), n, prods, R);
                }

                fmpz_fdiv_q_2exp(q, prods + k, 2 * s);
                fmpz_fdiv_q_ui(q, q, t * t);
                if (fmpz_sgn(q) == 0)
                    continue;

                len = fmpz_get_ui(q);
                for (j = 0; j < 10; j++)
                    check_plan_bound(len + j - n_min(len + j - 1, 5), n, prods, R);

                /* products of these lengths */
                if (len >= 2 && len <= 20000)
                {
                    nmod_t mod;
                    fft_small_plan_t P;

                    nmod_init(&mod, n);
                    P->R = R;
                    if (!_fft_small_plan_set_bound_reduced(P, len, mod)
                        || P->np != k
                        || !_fft_small_plan_set_bound_reduced(P, len + 1, mod)
                        || P->np != k + 1)
                        TEST_FUNCTION_FAIL("not a change of the number of "
                            "primes: n = %wu, len = %wu, k = %wu\n", n, len, k);

                    flint_set_num_threads(1 + n_randint(state, 3));

                    for (j = 0; j < 4; j++)
                    {
                        check_plan_product(len + j / 2, len + j / 2, n, j % 2, R);
                        check_plan_product(len + j / 2, len + n_randint(state, 1000),
                                      n, j % 2, R);
                    }

                    if (len >= 3)
                    {
                        check_plan_sum(3, len / 3, n, R);
                        check_plan_sum(3, len / 3 + 1, n, R);
                    }
                }
                else if (k == 3 && len <= UWORD(1) << 24)
                {
                    check_plan_sum(len / 2000, 2000, n, R);
                    check_plan_sum(len / 2000 + 1, 2000, n, R);
                }
            }
        }
    }

    /* entries equal to n where the largest coefficient, len n^2, is just above
       2^128 or n 2^64, but len (n - 1)^2 is not: the conversions out choose
       their reduction modulo n by comparing it with these */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        ulong len = 5 + n_randint(state, 2000);

        fmpz_one(q);
        fmpz_mul_2exp(q, q, 128);
        fmpz_cdiv_q_ui(q, q, len);
        fmpz_sub_ui(q, q, 1);
        fmpz_sqrt(q, q);
        check_plan_product(len, len, fmpz_get_ui(q) + 1, 1, R);
        check_plan_product(len, len, UWORD_MAX / len + 1, 1, R);
    }

    fmpz_clear(q);
    for (k = 0; k <= 4; k++)
        fmpz_clear(prods + k);

    mpn_ctx_clear(R);

    TEST_FUNCTION_END(state);
}
