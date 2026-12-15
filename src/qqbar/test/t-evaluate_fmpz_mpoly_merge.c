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
#include "qqbar.h"

/* Entries drawn from a small pool, with repeats and negations, so that
   some of them are equal or opposite. */
static void
_qqbar_vec_randtest_shared(qqbar_ptr x, slong n, flint_rand_t state)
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
_fmpz_mpoly_randtest_merged_zero(fmpz_mpoly_t f, qqbar_srcptr x, slong n,
    flint_rand_t state, const fmpz_mpoly_ctx_t ctx)
{
    slong i, j;
    fmpz_mpoly_t a, b;
    qqbar_t y;

    if (n < 2 || n_randint(state, 3) != 0)
        return;

    i = n_randint(state, n);
    j = n_randint(state, n - 1);
    j += (j >= i);

    fmpz_mpoly_init(a, ctx);
    fmpz_mpoly_init(b, ctx);
    qqbar_init(y);

    fmpz_mpoly_gen(a, i, ctx);
    fmpz_mpoly_gen(b, j, ctx);
    qqbar_neg(y, x + j);

    if (qqbar_equal(x + i, x + j))
    {
        fmpz_mpoly_sub(a, a, b, ctx);
        fmpz_mpoly_mul(f, f, a, ctx);
    }
    else if (qqbar_equal(x + i, y))
    {
        fmpz_mpoly_add(a, a, b, ctx);
        fmpz_mpoly_mul(f, f, a, ctx);
    }

    fmpz_mpoly_clear(a, ctx);
    fmpz_mpoly_clear(b, ctx);
    qqbar_clear(y);
}

TEST_FUNCTION_START(qqbar_evaluate_fmpz_mpoly_merge, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * flint_test_multiplier(); iter++)
    {
        slong i, j, n;
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t f, g, h;
        qqbar_ptr x;
        qqbar_t fx, gx, y;
        int * used;
        int s1, s2, fail;

        n = 1 + n_randint(state, 5);
        fmpz_mpoly_ctx_init(ctx, n, ORD_LEX);

        fmpz_mpoly_init(f, ctx);
        fmpz_mpoly_init(g, ctx);
        fmpz_mpoly_init(h, ctx);
        x = _qqbar_vec_init(n);
        qqbar_init(fx);
        qqbar_init(gx);
        qqbar_init(y);
        used = flint_malloc(n * sizeof(int));

        _qqbar_vec_randtest_shared(x, n, state);
        fmpz_mpoly_randtest_bound(f, state, 1 + n_randint(state, 8), 6,
            1 + n_randint(state, 3), ctx);
        _fmpz_mpoly_randtest_merged_zero(f, x, n, state, ctx);

        _qqbar_evaluate_fmpz_mpoly_merge(g, f, x, ctx);

        fail = 0;

        s1 = qqbar_evaluate_fmpz_mpoly(fx, f, x, 100, 2000, ctx);
        s2 = qqbar_evaluate_fmpz_mpoly(gx, g, x, 100, 2000, ctx);
        if (s1 && s2 && !qqbar_equal(fx, gx))
            fail = 1;

        fmpz_mpoly_used_vars(used, g, ctx);
        for (i = 0; i < n; i++)
        {
            for (j = 0; j < i; j++)
            {
                if (!used[i] || !used[j])
                    continue;
                qqbar_neg(y, x + j);
                if (qqbar_equal(x + i, x + j) || qqbar_equal(x + i, y))
                    fail = 2;
            }
        }

        fmpz_mpoly_set(h, f, ctx);
        _qqbar_evaluate_fmpz_mpoly_merge(h, h, x, ctx);
        if (!fmpz_mpoly_equal(h, g, ctx))
            fail = 3;

        if (fail)
        {
            flint_printf("FAIL (%d)\n", fail);
            flint_printf("f = "); fmpz_mpoly_print_pretty(f, NULL, ctx); flint_printf("\n\n");
            flint_printf("g = "); fmpz_mpoly_print_pretty(g, NULL, ctx); flint_printf("\n\n");
            flint_printf("h = "); fmpz_mpoly_print_pretty(h, NULL, ctx); flint_printf("\n\n");
            for (i = 0; i < n; i++)
            {
                flint_printf("x%wd = ", i + 1); qqbar_print(x + i); flint_printf("\n\n");
            }
            flint_printf("fx = "); qqbar_print(fx); flint_printf("\n\n");
            flint_printf("gx = "); qqbar_print(gx); flint_printf("\n\n");
            flint_abort();
        }

        fmpz_mpoly_clear(f, ctx);
        fmpz_mpoly_clear(g, ctx);
        fmpz_mpoly_clear(h, ctx);
        fmpz_mpoly_ctx_clear(ctx);
        _qqbar_vec_clear(x, n);
        qqbar_clear(fx);
        qqbar_clear(gx);
        qqbar_clear(y);
        flint_free(used);
    }

    /* the representative is the least index, the sign follows the entry:
       x1^3 x2 + x3 at (a, -a, a) is -x1^4 + x1 */
    {
        const char * vars[] = {"x1", "x2", "x3"};
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t f, g, h;
        qqbar_ptr x;

        fmpz_mpoly_ctx_init(ctx, 3, ORD_LEX);
        fmpz_mpoly_init(f, ctx);
        fmpz_mpoly_init(g, ctx);
        fmpz_mpoly_init(h, ctx);
        x = _qqbar_vec_init(3);

        qqbar_set_ui(x + 0, 2);
        qqbar_sqrt(x + 0, x + 0);
        qqbar_neg(x + 1, x + 0);
        qqbar_set(x + 2, x + 0);

        if (fmpz_mpoly_set_str_pretty(f, "x1^3*x2 + x3", vars, ctx) != 0
            || fmpz_mpoly_set_str_pretty(h, "-x1^4 + x1", vars, ctx) != 0)
        {
            flint_printf("FAIL: cannot parse the fixed polynomials\n");
            flint_abort();
        }

        _qqbar_evaluate_fmpz_mpoly_merge(g, f, x, ctx);

        if (!fmpz_mpoly_equal(g, h, ctx))
        {
            flint_printf("FAIL (fixed)\n");
            flint_printf("g = "); fmpz_mpoly_print_pretty(g, vars, ctx); flint_printf("\n\n");
            flint_abort();
        }

        fmpz_mpoly_clear(f, ctx);
        fmpz_mpoly_clear(g, ctx);
        fmpz_mpoly_clear(h, ctx);
        fmpz_mpoly_ctx_clear(ctx);
        _qqbar_vec_clear(x, 3);
    }

    TEST_FUNCTION_END(state);
}
