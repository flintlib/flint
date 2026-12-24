/*
    Copyright (C) 2026 Fredrik Johansson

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

/* Accumulate K products in transform space (as a bilinear application
   like matrix multiplication would) and compare the exported window
   against classical multiplications. Inflating prod_bits beyond the
   2*modbits an ordinary multiplication needs also drives the plan onto
   5 to 8 primes, exercising the template-generated nmod chinese
   remaindering. prod_bits = 0 is the bound of an ordinary multiplication. */
TEST_FUNCTION_START(fft_small_op_nmod, state)
{
    mpn_ctx_t R;

    mpn_ctx_init(R, UWORD(0x0003f00000000001));

    for (slong iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        int large = n_randint(state, 8) == 0;
        ulong K = 1 + n_randint(state, large ? 2 : 5);
        /* the occasional large iterations cross the internal threading
           thresholds of fft_small_fft_nmod, fft_small_ifft and
           fft_small_export_nmod */
        ulong an = large ? 1500 + n_randint(state, 3500)
                         : 1 + n_randint(state, 700);
        ulong bn = large ? 1500 + n_randint(state, 3500)
                         : 1 + n_randint(state, 700);
        ulong zn;
        /* equal lengths every few iterations so the square op actually
           runs; this must precede every use of bn */
        if (iter % 3 == 0)
            bn = an;
        zn = an + bn - 1;
        ulong zl = n_randint(state, zn);
        ulong zh = zl + 1 + n_randint(state, zn - zl);
        /* the block-rounded lengths serve as conservative pre-plan
           bounds; the operative truncations are re-derived from the
           plan's granularity right after init */
        ulong atrunc = n_round_up(an, BLK_SZ);
        ulong btrunc = n_round_up(bn, BLK_SZ);
        ulong extra_bits = n_randint(state, 300);
        ulong modbits = 2 + n_randint(state, 63);
        ulong prod_bits;
        ulong i, k;
        int use_sqr, use_sub, use_add;
        fft_small_plan_t P;
        fft_small_op_t A, B, Z, T;
        ulong *a, *b, *z, *ref, *t, *ta;

        if (iter % 8 == 0)
            flint_set_num_threads(1 + n_randint(state, 8));

        nmod_init(&mod, n_randbits(state, modbits));

        if (n_randint(state, 4) == 0)
            extra_bits = prod_bits = 0;
        else
            prod_bits = 2*modbits + extra_bits;

        /* z = sum_k a_k * b_k needs len_bound = K*min(an, bn); inflate
           prod_bits to force more primes than 2*modbits would need */
        if (!fft_small_plan_init_nmod(P, R, zl, zh, zn,
                        FLINT_MAX(atrunc, btrunc), K*FLINT_MIN(an, bn),
                        prod_bits, mod, 0))
        {
            continue;   /* bound needs more than MPN_CTX_NCRTS primes */
        }

        atrunc = _fft_small_op_trunc(an, P);
        btrunc = _fft_small_op_trunc(bn, P);

        a = FLINT_ARRAY_ALLOC(K*an, ulong);
        b = FLINT_ARRAY_ALLOC(K*bn, ulong);
        z = FLINT_ARRAY_ALLOC(zh - zl, ulong);
        ref = FLINT_ARRAY_ALLOC(zn, ulong);
        t = FLINT_ARRAY_ALLOC(zn, ulong);
        ta = FLINT_ARRAY_ALLOC(an, ulong);

        use_sqr = (an == bn) && n_randint(state, 2) == 0;
        /* an extra pair with subtracted product keeps the true
           coefficients nonnegative, which the unsigned nmod export
           requires */
        use_sub = (K >= 2) && n_randint(state, 3) == 0;
        /* sometimes fold a_1 into a_0 with a pointwise add instead of a
           separate product; the sums are unreduced, so this needs a bit
           of bound headroom */
        use_add = !use_sqr && !use_sub && (K >= 2) && extra_bits >= 2 &&
                  n_randint(state, 3) == 0;

        for (k = 0; k < K; k++)
        {
            _nmod_vec_randtest(a + k*an, state, an, mod);
            if (use_sqr)
                flint_mpn_copyi(b + k*bn, a + k*an, bn);
            else
                _nmod_vec_randtest(b + k*bn, state, bn, mod);
        }

        fft_small_op_init(A, P);
        fft_small_op_init(B, P);
        fft_small_op_init(Z, P);
        fft_small_op_init(T, P);

        /* transform space: Z = sum_k A_k B_k (with the use_* variations) */
        for (k = 0; k < K; k++)
        {
            fft_small_fft_nmod(A, a + k*an, an, atrunc, mod, P);

            if (use_add && k == 0)
            {
                /* A = A_0 + A_1 pointwise, then skip k == 1 */
                fft_small_fft_nmod(T, a + 1*an, an, atrunc, mod, P);
                fft_small_op_add(A, A, T, P);
            }

            if (use_sqr)
            {
                if (k == 0)
                    fft_small_op_sqr(Z, A, P);
                else
                {
                    fft_small_op_sqr(T, A, P);
                    fft_small_op_add(Z, Z, T, P);
                }
            }
            else
            {
                fft_small_fft_nmod(B, b + k*bn, bn, btrunc, mod, P);

                if (k == 0)
                    fft_small_op_mul(Z, A, B, P);
                else
                    fft_small_op_addmul(Z, A, B, P);
            }

            if (use_add && k == 0)
                k++;   /* a_1 was already folded in */
        }

        if (use_sub)
        {
            /* subtract the last product again: Z += A_{K-1} B_{K-1}
               was done above, now Z -= A_{K-1} B_{K-1} */
            fft_small_fft_nmod(A, a + (K-1)*an, an, atrunc, mod, P);
            fft_small_fft_nmod(B, b + (K-1)*bn, bn, btrunc, mod, P);
            fft_small_op_submul(Z, A, B, P);
        }

        fft_small_ifft(Z, P);
        fft_small_export_nmod(z, Z, mod, P);

        /* reference via classical multiplication */
        _nmod_vec_zero(ref, zn);
        for (k = 0; k < K; k++)
        {
            if (use_sub && k == K - 1)
                continue;

            if (use_add && k == 0)
            {
                _nmod_vec_add(ta, a + 0*an, a + 1*an, an, mod);
                if (an >= bn)
                    _nmod_poly_mul(t, ta, an, b + 0*bn, bn, mod);
                else
                    _nmod_poly_mul(t, b + 0*bn, bn, ta, an, mod);
            }
            else if (an >= bn)
                _nmod_poly_mul(t, a + k*an, an, b + k*bn, bn, mod);
            else
                _nmod_poly_mul(t, b + k*bn, bn, a + k*an, an, mod);

            _nmod_vec_add(ref, ref, t, zn, mod);

            if (use_add && k == 0)
                k++;
        }

        for (i = zl; i < zh; i++)
        {
            if (z[i - zl] != ref[i])
            {
                TEST_FUNCTION_FAIL(
                        "i = %wu, zl = %wu, zh = %wu, zn = %wu\n"
                        "an = %wu, bn = %wu, K = %wu\n"
                        "np = %wu, depth = %wu, ztrunc = %wu\n"
                        "modulus = %wu, extra_bits = %wu\n"
                        "use_sqr = %d, use_sub = %d, use_add = %d\n"
                        "got %wu, expected %wu\n",
                        i, zl, zh, zn, an, bn, K,
                        P->np, P->depth, P->ztrunc,
                        mod.n, extra_bits,
                        use_sqr, use_sub, use_add,
                        z[i - zl], ref[i]);
            }
        }

        fft_small_op_clear(A);
        fft_small_op_clear(B);
        fft_small_op_clear(Z);
        fft_small_op_clear(T);
        fft_small_plan_clear(P);

        flint_free(a);
        flint_free(b);
        flint_free(z);
        flint_free(ref);
        flint_free(t);
        flint_free(ta);
    }

    /* (A_0 + A_1) B with all coefficients n - 1: len_bound counts one
       product per term, and prod_bits has one bit more for the sum. The
       coefficients can then have three words while len_bound * n^2 has two */
    for (slong iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        ulong modbits = (n_randint(state, 4) == 0) ? 2 + n_randint(state, 63)
                                                   : 58 + n_randint(state, 7);
        ulong an = 1 + n_randint(state, 300);
        ulong zn = 2*an - 1;
        ulong atrunc, i;
        fft_small_plan_t P;
        fft_small_op_t A, B, Z, T;
        ulong *a, *z;

        nmod_init(&mod, n_randbits(state, modbits));

        if (!fft_small_plan_init_nmod(P, R, 0, zn, zn, n_round_up(an, BLK_SZ),
                                      an, 2*modbits + 1, mod, 0))
            TEST_FUNCTION_FAIL("plan refused: n = %wu, an = %wu\n", mod.n, an);

        atrunc = _fft_small_op_trunc(an, P);
        a = FLINT_ARRAY_ALLOC(an, ulong);
        z = FLINT_ARRAY_ALLOC(zn, ulong);
        for (i = 0; i < an; i++)
            a[i] = mod.n - 1;

        fft_small_op_init(A, P);
        fft_small_op_init(B, P);
        fft_small_op_init(Z, P);
        fft_small_op_init(T, P);

        fft_small_fft_nmod(A, a, an, atrunc, mod, P);
        fft_small_fft_nmod(T, a, an, atrunc, mod, P);
        fft_small_op_add(A, A, T, P);
        fft_small_fft_nmod(B, a, an, atrunc, mod, P);
        fft_small_op_mul(Z, A, B, P);
        fft_small_ifft(Z, P);
        fft_small_export_nmod(z, Z, mod, P);

        /* (n - 1)^2 = 1 modulo n */
        for (i = 0; i < zn; i++)
            if (z[i] != nmod_set_ui(2*n_min(i + 1, zn - i), mod))
                TEST_FUNCTION_FAIL("sum of operands: n = %wu, an = %wu, np = %wu, "
                                   "i = %wu, got %wu\n", mod.n, an, P->np, i, z[i]);

        fft_small_op_clear(A);
        fft_small_op_clear(B);
        fft_small_op_clear(Z);
        fft_small_op_clear(T);
        fft_small_plan_clear(P);
        flint_free(a);
        flint_free(z);
    }

    /* the transposed product, as documented with fft_small_ifft_tr_nmod:
       z[j] = sum_i b[i] v[i + j] for 0 <= j < an, which is the range
       [bn - 1, bn - 1 + an) of rev(b)*v */
    for (slong iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        int large = n_randint(state, 8) == 0;
        ulong an = 1 + n_randint(state, large ? 5000 : 700);
        ulong bn = 1 + n_randint(state, large ? 5000 : 700);
        ulong pn = an + bn - 1;
        ulong vn = 1 + n_randint(state, pn);
        ulong atrunc, btrunc, i;
        fft_small_plan_t P;
        fft_small_op_t X, B;
        ulong *b, *br, *v, *z, *ref;

        if (iter % 8 == 0)
            flint_set_num_threads(1 + n_randint(state, 8));

        nmod_init(&mod, n_randbits(state, 2 + n_randint(state, 49)));

        if (!fft_small_plan_init_nmod(P, R, 0, an, pn,
                        FLINT_MAX(_fft_small_len_trunc(an), _fft_small_len_trunc(bn)),
                        bn, 0, mod, 0))
        {
            continue;
        }

        atrunc = FLINT_MIN(_fft_small_op_trunc(an, P), P->ztrunc);
        btrunc = FLINT_MIN(_fft_small_op_trunc(bn, P), P->ztrunc);

        b = FLINT_ARRAY_ALLOC(bn, ulong);
        br = FLINT_ARRAY_ALLOC(bn, ulong);
        v = FLINT_ARRAY_ALLOC(pn, ulong);
        z = FLINT_ARRAY_ALLOC(an, ulong);
        ref = FLINT_ARRAY_ALLOC(pn + bn - 1, ulong);

        _nmod_vec_randtest(b, state, bn, mod);
        _nmod_vec_randtest(v, state, vn, mod);
        _nmod_vec_zero(v + vn, pn - vn);

        fft_small_op_init(X, P);
        fft_small_op_init(B, P);

        fft_small_fft_nmod(B, b, bn, btrunc, mod, P);
        fft_small_ifft_tr_nmod(X, v, vn, mod, P);
        fft_small_op_mul(X, X, B, P);
        fft_small_fft_tr(X, atrunc, P);
        fft_small_export_nmod_range(z, X, 0, an, mod, P);

        _nmod_poly_reverse(br, b, bn, bn);
        _nmod_poly_mul(ref, v, pn, br, bn, mod);

        for (i = 0; i < an; i++)
        {
            if (z[i] != ref[bn - 1 + i])
            {
                TEST_FUNCTION_FAIL(
                        "transposed: i = %wu, an = %wu, bn = %wu, vn = %wu\n"
                        "np = %wu, depth = %wu, ztrunc = %wu, modulus = %wu\n"
                        "got %wu, expected %wu\n",
                        i, an, bn, vn, P->np, P->depth, P->ztrunc, mod.n,
                        z[i], ref[bn - 1 + i]);
            }
        }

        fft_small_op_clear(X);
        fft_small_op_clear(B);
        fft_small_plan_clear(P);

        flint_free(b);
        flint_free(br);
        flint_free(v);
        flint_free(z);
        flint_free(ref);
    }

    mpn_ctx_clear(R);

    TEST_FUNCTION_END(state);
}
