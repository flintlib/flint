/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "mpn_extras.h"
#include "fmpz.h"
#include "ecpp/impl.h"

/* arithmetic modulo N agrees with fmpz arithmetic */
TEST_FUNCTION_START(ecpp_fp, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        ecpp_fp_ctx_t ctx;
        fmpz_t N, x, y, z, w;
        ulong a[2600 / FLINT_BITS + 2], b[2600 / FLINT_BITS + 2], r[2600 / FLINT_BITS + 2];
        int op;

        fmpz_init(N); fmpz_init(x); fmpz_init(y); fmpz_init(z); fmpz_init(w);

        if (iter % 5 == 1)
        {
            /* two limbs, close to 2^(2 FLINT_BITS) (carries in the
               Montgomery reduction) */
            fmpz_one(N);
            fmpz_mul_2exp(N, N, 2 * FLINT_BITS);
            fmpz_sub_ui(N, N, 1 + n_randint(state, 1000));
        }
        else
            fmpz_randtest_unsigned(N, state, 2 + n_randint(state, (iter % 10 == 0) ? 2500 : 300));
        if (fmpz_cmp_ui(N, 2) < 0)
            fmpz_set_ui(N, 2);

        ecpp_fp_ctx_init(ctx, N);
        fmpz_randtest(x, state, 2 * fmpz_bits(N) + 10);
        fmpz_randtest(y, state, 2 * fmpz_bits(N) + 10);
        if (n_randint(state, 4) == 0)
            fmpz_sub_ui(x, N, 1);
        ecpp_fp_set_fmpz(a, x, ctx);
        ecpp_fp_set_fmpz(b, y, ctx);

        op = n_randint(state, 7);
        switch (op)
        {
            case 0: ecpp_fp_mul(r, a, b, ctx); fmpz_mul(z, x, y); break;
            case 1: ecpp_fp_sqr(r, a, ctx); fmpz_mul(z, x, x); break;
            case 2: ecpp_fp_add(r, a, b, ctx); fmpz_add(z, x, y); break;
            case 3: ecpp_fp_sub(r, a, b, ctx); fmpz_sub(z, x, y); break;
            case 4: ecpp_fp_neg(r, a, ctx); fmpz_neg(z, x); break;
            case 5: ecpp_fp_dbl(r, a, ctx); fmpz_add(z, x, x); break;
            default:
                /* aliasing */
                flint_mpn_copyi(r, a, ctx->n);
                ecpp_fp_mul(r, r, b, ctx); fmpz_mul(z, x, y); break;
        }

        fmpz_mod(z, z, N);
        ecpp_fp_get_fmpz(w, r, ctx);

        if (!fmpz_equal(z, w) || mpn_cmp(r, ctx->mod, ctx->n) >= 0 ||
            (ecpp_fp_is_zero(r, ctx) != fmpz_is_zero(z)))
            TEST_FUNCTION_FAIL("op = %d, N = %{fmpz}, x = %{fmpz}, y = %{fmpz}, got %{fmpz}, expected %{fmpz}\n",
                op, N, x, y, w, z);

        ecpp_fp_ctx_clear(ctx);
        fmpz_clear(N); fmpz_clear(x); fmpz_clear(y); fmpz_clear(z); fmpz_clear(w);
    }

    TEST_FUNCTION_END(state);
}
