/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_poly.h"
#include "fmpz_mpoly.h"
#include "fmpq_mpoly.h"
#include "qqbar.h"

/* Entries drawn from a small pool, with repeats and negations, so that
   some of them are equal or opposite. */
static void
_qqbar_vec_randtest_pool_fmpq_is_zero(qqbar_ptr x, slong n, flint_rand_t state)
{
    slong i, pool_len, deg;
    qqbar_ptr pool;
    fmpz_poly_t p;

    fmpz_poly_init(p);
    do {
        fmpz_poly_randtest_irreducible(p, state, 3 + n_randint(state, 3), 4);
    } while (fmpz_poly_degree(p) < 1);

    deg = fmpz_poly_degree(p);
    pool_len = deg + 2;
    pool = _qqbar_vec_init(pool_len);

    qqbar_roots_fmpz_poly(pool, p, 0);
    qqbar_randtest(pool + deg, state, 1 + n_randint(state, 4), 4);
    qqbar_randtest(pool + deg + 1, state, 1 + n_randint(state, 4), 4);

    for (i = 0; i < n; i++)
    {
        qqbar_set(x + i, pool + n_randint(state, pool_len));
        if (n_randint(state, 3) == 0)
            qqbar_neg(x + i, x + i);
    }

    _qqbar_vec_clear(pool, pool_len);
    fmpz_poly_clear(p);
}

/* Sometimes multiplies f by x_i - x_j or x_i + x_j when x_i = x_j or
   x_i = -x_j, a factor that vanishes identically once merged. */
static void
_fmpq_mpoly_randtest_vanish_is_zero(fmpq_mpoly_t f, qqbar_srcptr x, slong n,
    flint_rand_t state, const fmpq_mpoly_ctx_t ctx)
{
    slong i, j;
    fmpq_mpoly_t a, b;
    qqbar_t y;

    if (n < 2 || n_randint(state, 3) != 0)
        return;

    i = n_randint(state, n);
    j = n_randint(state, n - 1);
    j += (j >= i);

    fmpq_mpoly_init(a, ctx);
    fmpq_mpoly_init(b, ctx);
    qqbar_init(y);

    fmpq_mpoly_gen(a, i, ctx);
    fmpq_mpoly_gen(b, j, ctx);
    qqbar_neg(y, x + j);

    if (qqbar_equal(x + i, x + j))
    {
        fmpq_mpoly_sub(a, a, b, ctx);
        fmpq_mpoly_mul(f, f, a, ctx);
    }
    else if (qqbar_equal(x + i, y))
    {
        fmpq_mpoly_add(a, a, b, ctx);
        fmpq_mpoly_mul(f, f, a, ctx);
    }

    fmpq_mpoly_clear(a, ctx);
    fmpq_mpoly_clear(b, ctx);
    qqbar_clear(y);
}

TEST_FUNCTION_START(qqbar_evaluate_fmpq_mpoly_is_zero_enclosure, state)
{
    slong iter, num_iter, num_compared;

    num_iter = 500 * flint_test_multiplier();
    num_compared = 0;

    for (iter = 0; iter < num_iter; iter++)
    {
        slong i, n, D, prec_max;
        fmpq_mpoly_ctx_t ctx;
        fmpq_mpoly_t f;
        qqbar_ptr x;
        qqbar_t E;
        int fail;
        truth_t r, rz;

        n = 1 + n_randint(state, 5);
        fmpq_mpoly_ctx_init(ctx, n, ORD_LEX);

        fmpq_mpoly_init(f, ctx);
        x = _qqbar_vec_init(n);
        qqbar_init(E);

        _qqbar_vec_randtest_pool_fmpq_is_zero(x, n, state);
        if (n_randint(state, 10) == 0)
            fmpq_mpoly_zero(f, ctx);
        else
            fmpq_mpoly_randtest_bound(f, state, 1 + n_randint(state, 8), 6,
                1 + n_randint(state, 3), ctx);
        _fmpq_mpoly_randtest_vanish_is_zero(f, x, n, state, ctx);

        D = 0;
        prec_max = 2 + n_randint(state, 1999);

        r = qqbar_evaluate_fmpq_mpoly_is_zero_enclosure(f, x, D, prec_max, ctx);
        rz = qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f->zpoly, x, D,
            prec_max, ctx->zctx);

        fail = 0;

        if (fmpq_mpoly_is_zero(f, ctx))
        {
            if (r != T_TRUE)
                fail = 1;
        }
        else if (r != rz)
        {
            fail = 2;
        }
        else if (qqbar_evaluate_fmpz_mpoly(E, f->zpoly, x, 100, 2000, ctx->zctx))
        {
            num_compared++;
            if ((qqbar_is_zero(E) && r == T_FALSE) ||
                (!qqbar_is_zero(E) && r == T_TRUE))
                fail = 3;
        }

        if (fail)
        {
            flint_printf("FAIL (%d)\n", fail);
            flint_printf("f = "); fmpq_mpoly_print_pretty(f, NULL, ctx); flint_printf("\n\n");
            for (i = 0; i < n; i++)
            {
                flint_printf("x%wd = ", i + 1); qqbar_print(x + i); flint_printf("\n\n");
            }
            flint_printf("E = "); qqbar_print(E); flint_printf("\n\n");
            flint_printf("prec_max = %wd, r = %d, rz = %d\n\n", prec_max,
                (int) r, (int) rz);
            flint_abort();
        }

        fmpq_mpoly_clear(f, ctx);
        fmpq_mpoly_ctx_clear(ctx);
        _qqbar_vec_clear(x, n);
        qqbar_clear(E);
    }

    /* the answers on a nonzero polynomial are compared only when
       exactification computes E: a generator whose values it rarely reaches
       would check almost nothing */
    if (5 * num_compared < 2 * num_iter)
        TEST_FUNCTION_FAIL("compared %wd iterations of %wd, expected at least 2/5\n",
            num_compared, num_iter);

    TEST_FUNCTION_END(state);
}
