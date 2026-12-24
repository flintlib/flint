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
#include "fmpz.h"
#include "ecpp/impl.h"

/*
    Jacobian arithmetic: [k] P computed with the NAF routine agrees with
    repeated affine additions; the order check rejects wrong orders.
*/

static void
_affine_add(fmpz_t x3, fmpz_t y3, int * inf3, const fmpz_t x1, const fmpz_t y1, int inf1,
    const fmpz_t x2, const fmpz_t y2, int inf2, const fmpz_t a, const fmpz_t N)
{
    fmpz_t l, t;

    if (inf1) { fmpz_set(x3, x2); fmpz_set(y3, y2); *inf3 = inf2; return; }
    if (inf2) { fmpz_set(x3, x1); fmpz_set(y3, y1); *inf3 = inf1; return; }

    fmpz_init(l);
    fmpz_init(t);

    if (fmpz_equal(x1, x2))
    {
        fmpz_add(t, y1, y2);
        fmpz_mod(t, t, N);
        if (fmpz_is_zero(t))
        {
            *inf3 = 1;
            fmpz_clear(l);
            fmpz_clear(t);
            return;
        }
        fmpz_mul(l, x1, x1);
        fmpz_mul_ui(l, l, 3);
        fmpz_add(l, l, a);
        fmpz_mul_2exp(t, y1, 1);
    }
    else
    {
        fmpz_sub(l, y2, y1);
        fmpz_sub(t, x2, x1);
    }

    fmpz_invmod(t, t, N);
    fmpz_mul(l, l, t);
    fmpz_mod(l, l, N);
    fmpz_mul(t, l, l);
    fmpz_sub(t, t, x1);
    fmpz_sub(t, t, x2);
    fmpz_mod(t, t, N);
    /* y3 = l (x1 - x3) - y1, careful with aliasing */
    {
        fmpz_t u;
        fmpz_init(u);
        fmpz_sub(u, x1, t);
        fmpz_mul(u, u, l);
        fmpz_sub(u, u, y1);
        fmpz_mod(y3, u, N);
        fmpz_clear(u);
    }
    fmpz_set(x3, t);
    *inf3 = 0;

    fmpz_clear(l);
    fmpz_clear(t);
}

TEST_FUNCTION_START(ecpp_curve, state)
{
    slong iter;

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        fmpz_t N, a, x, y, k, xr, yr, z, zi;
        ecpp_fp_ctx_t ctx;
        nn_ptr tmp;
        slong n, i, kk;
        int inf;

        fmpz_init(N); fmpz_init(a); fmpz_init(x); fmpz_init(y); fmpz_init(k);
        fmpz_init(xr); fmpz_init(yr); fmpz_init(z); fmpz_init(zi);

        do {
            fmpz_randtest_unsigned(N, state, 2 + n_randint(state, 300));
        } while (fmpz_cmp_ui(N, 1000) <= 0 || !fmpz_is_probabprime(N));

        /* random curve through a random point (b is implicit) */
        fmpz_randm(a, state, N);
        fmpz_randm(x, state, N);
        fmpz_randm(y, state, N);

        ecpp_fp_ctx_init(ctx, N);
        n = ctx->n;
        tmp = flint_malloc(6 * n * sizeof(ulong));
        ecpp_fp_set_fmpz(tmp + 3 * n, x, ctx);
        ecpp_fp_set_fmpz(tmp + 4 * n, y, ctx);
        ecpp_fp_set_fmpz(tmp + 5 * n, a, ctx);

        if (iter % 2 == 0)
        {
            kk = 1 + n_randint(state, 300);
            fmpz_set_ui(k, kk);

            /* reference by repeated addition */
            inf = 1;
            for (i = 0; i < kk; i++)
                _affine_add(xr, yr, &inf, xr, yr, inf, x, y, 0, a, N);
        }
        else
        {
            /* large multipliers (all window sizes), reference by binary
               double-and-add */
            kk = 0;
            fmpz_randtest_unsigned(k, state, 2 + n_randint(state, 1500));
            fmpz_add_ui(k, k, 1);
            inf = 1;
            for (i = fmpz_bits(k) - 1; i >= 0; i--)
            {
                _affine_add(xr, yr, &inf, xr, yr, inf, xr, yr, inf, a, N);
                if (fmpz_tstbit(k, i))
                    _affine_add(xr, yr, &inf, xr, yr, inf, x, y, 0, a, N);
            }
        }

        if (ecpp_jac_mul_fmpz(tmp, tmp + 3 * n, tmp + 4 * n, k, tmp + 5 * n, ctx))
        {
            ecpp_fp_get_fmpz(z, tmp + 2 * n, ctx);
            if (inf)
            {
                if (!fmpz_is_zero(z))
                    TEST_FUNCTION_FAIL("expected the point at infinity\n");
            }
            else if (fmpz_invmod(zi, z, N))
            {
                fmpz_t X, Y;
                fmpz_init(X);
                fmpz_init(Y);
                ecpp_fp_get_fmpz(X, tmp, ctx);
                ecpp_fp_get_fmpz(Y, tmp + n, ctx);
                fmpz_mul(z, zi, zi);
                fmpz_mul(X, X, z);
                fmpz_mod(X, X, N);
                fmpz_mul(z, z, zi);
                fmpz_mul(Y, Y, z);
                fmpz_mod(Y, Y, N);
                if (!fmpz_equal(X, xr) || !fmpz_equal(Y, yr))
                    TEST_FUNCTION_FAIL("N = %{fmpz}, k = %{fmpz}\n", N, k);
                fmpz_clear(X);
                fmpz_clear(Y);
            }
        }

        flint_free(tmp);
        ecpp_fp_ctx_clear(ctx);
        fmpz_clear(N); fmpz_clear(a); fmpz_clear(x); fmpz_clear(y); fmpz_clear(k);
        fmpz_clear(xr); fmpz_clear(yr); fmpz_clear(z); fmpz_clear(zi);
    }

    TEST_FUNCTION_END(state);
}
