/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "fft_small.h"

/* z[j] = sum_i r[i] v[i + j] for 0 <= j < zn, as the range
   [rn - 1, rn - 1 + zn) of rev(r) * v[0 .. rn + zn - 1) */
static void _mul_tr_precomp_ref(ulong* z, ulong zn, const ulong* r, ulong rn,
                                const ulong* v, nmod_t mod)
{
    ulong vn = rn + zn - 1;
    ulong* rr = _nmod_vec_init(rn);
    ulong* full = _nmod_vec_init(rn + vn - 1);

    _nmod_poly_reverse(rr, r, rn, rn);
    _nmod_poly_mul_KS(full, v, vn, rr, rn, mod);
    _nmod_vec_set(z, full + rn - 1, zn);

    _nmod_vec_clear(rr);
    _nmod_vec_clear(full);
}

/*
    One v, made into M by _mul_precomp_init_tr, then several transposed
    products with it: operands r of any length rn with rn + zn - 1 <= vn,
    at most len_bound of them nonzero (zeros in front, as for a reversed
    operand), against the reference; a shape with rn + zn - 1 > vn must
    be refused. M is only read, so the products can come in any order.
*/
static void test_one_tr_precomp(ulong vn, ulong len_bound, ulong direct_len, nmod_t mod,
                     mpn_ctx_t R, flint_rand_t state, const char* where)
{
    mul_precomp_struct M[1];
    ulong* v = _nmod_vec_init(vn);
    ulong* z = _nmod_vec_init(vn + 1);
    ulong* zref = _nmod_vec_init(vn);
    ulong* r = _nmod_vec_init(vn + 1);
    slong rep;

    _nmod_vec_randtest(v, state, vn, mod);

    if (!_mul_precomp_init_tr(M, v, vn, len_bound, direct_len, mod, R))
    {
        /* only too large a transform is declined */
        goto cleanup;
    }

    for (rep = 0; rep < 6; rep++)
    {
        ulong rn, zn, lead;

        rn = 1 + n_randint(state, vn);
        zn = 1 + n_randint(state, vn - rn + 1);
        FLINT_ASSERT(rn + zn - 1 <= vn);

        /* the last len_bound coefficients of r may be nonzero */
        lead = rn > len_bound ? rn - len_bound : 0;
        _nmod_vec_zero(r, lead);
        _nmod_vec_randtest(r + lead, state, rn - lead, mod);

        z[zn] = 31337;

        if (!_nmod_poly_mul_tr_precomp(z, zn, r, rn, M, mod, R))
        {
            flint_printf("FAIL: %s\nmul_tr_precomp declined a valid shape\n", where);
            flint_printf("vn=%wu, rn=%wu, zn=%wu, len_bound=%wu\nmod: %wu\n",
                         vn, rn, zn, len_bound, mod.n);
            fflush(stdout);
            flint_abort();
        }

        _mul_tr_precomp_ref(zref, zn, r, rn, v, mod);

        if (!_nmod_vec_equal(z, zref, zn) || z[zn] != 31337)
        {
            flint_printf("FAIL: %s\nmul_tr_precomp error\n", where);
            flint_printf("vn=%wu, rn=%wu, zn=%wu, len_bound=%wu\nmod: %wu\n",
                         vn, rn, zn, len_bound, mod.n);
            fflush(stdout);
            flint_abort();
        }
    }

    /* rn + zn - 1 = vn + 1 is refused, without writing z */
    {
        ulong rn = 1 + n_randint(state, vn);
        ulong zn = vn + 2 - rn;

        _nmod_vec_zero(r, rn);
        r[rn - 1] = 1;
        z[0] = 31337;

        if (_nmod_poly_mul_tr_precomp(z, zn, r, rn, M, mod, R) || z[0] != 31337)
        {
            flint_printf("FAIL: %s\nmul_tr_precomp accepted rn + zn - 1 > vn\n", where);
            flint_printf("vn=%wu, rn=%wu, zn=%wu\nmod: %wu\n", vn, rn, zn, mod.n);
            fflush(stdout);
            flint_abort();
        }
    }

    _mul_precomp_clear(M);

cleanup:
    _nmod_vec_clear(v);
    _nmod_vec_clear(z);
    _nmod_vec_clear(zref);
    _nmod_vec_clear(r);
}

TEST_FUNCTION_START(_nmod_poly_mul_tr_precomp, state)
{
    mpn_ctx_t R;
    nmod_t mod;

    mpn_ctx_init(R, UWORD(0x0003f00000000001));

    /* small lengths, every len_bound */
    {
        ulong nn[3] = {UWORD(2), UWORD(4611686018427387847),
                       UWORD(18446744073709551557)};

        for (int k = 0; k < 3; k++)
        {
            nmod_init(&mod, nn[k]);

            for (ulong vn = 1; vn <= 24; vn++)
                for (ulong lb = 1; lb <= vn; lb++)
                    test_one_tr_precomp(vn, lb, vn, mod, R, state, "small");
        }
    }

    /* random lengths and moduli, across the block and depth boundaries */
    for (slong reps = 0; reps < 40 * flint_test_multiplier(); reps++)
    {
        flint_bitcnt_t bits = 2 + n_randint(state, FLINT_BITS - 1);
        ulong n = n_randtest_bits(state, bits);
        ulong vn, lb;

        n = FLINT_MAX(n, UWORD(2));
        nmod_init(&mod, n);

        vn = 1 + n_randint(state, n_randint(state, 8) ? 1500 : 6000);
        lb = n_randint(state, 2) ? vn : 1 + n_randint(state, vn);

        test_one_tr_precomp(vn, lb, vn, mod, R, state, "random");
    }

    /* the single-prime branch and the direct fft branch, as used by the
       geometric progressions (direct_len = vn) */
    {
        nmod_init(&mod, UWORD(0x0003f00000000001));
        test_one_tr_precomp(2001, 700, 2001, mod, R, state, "fft prime");

        nmod_init(&mod, UWORD(7340033));  /* 7*2^20 + 1 */
        for (slong reps = 0; reps < 3; reps++)
        {
            flint_set_num_threads(1 + reps);
            test_one_tr_precomp(3400 + 53*reps, 1700, 3400 + 53*reps, mod, R, state, "direct fft");
        }
        test_one_tr_precomp(3400, 1700, 50, mod, R, state, "direct fft gate not met");

        flint_set_num_threads(1);
    }

    mpn_ctx_clear(R);

    TEST_FUNCTION_END(state);
}
