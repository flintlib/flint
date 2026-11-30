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
#include "arb.h"
#include "acb.h"
#include "qqbar.h"

/* Entries drawn from a small pool, with repeats and negations, so that
   some of them are equal or opposite. */
static void
_qqbar_vec_randtest_pool(qqbar_ptr x, slong n, flint_rand_t state)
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
_fmpz_mpoly_randtest_vanish(fmpz_mpoly_t f, qqbar_srcptr x, slong n,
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

/* 0 when |E| < 2^-b, that is when b is not a separation bound at E != 0 */
static int
_check_bound(const qqbar_t E, slong b)
{
    acb_t z;
    arb_t a;
    arf_t u;
    int ok;

    if (b >= 10000)
        return 1;

    acb_init(z);
    arb_init(a);
    arf_init(u);

    qqbar_get_acb(z, E, FLINT_MAX(b, 0) + 64);
    acb_abs(a, z, FLINT_MAX(b, 0) + 64);
    arb_get_ubound_arf(u, a, FLINT_MAX(b, 0) + 64);
    ok = (arf_cmp_2exp_si(u, -b) >= 0);

    acb_clear(z);
    arb_clear(a);
    arf_clear(u);

    return ok;
}

static void
_check_fixed(const char * name, const char * fstr, qqbar_srcptr x, slong n,
    slong D, slong expected, int exact)
{
    const char * vars[] = {"x1", "x2", "x3"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    slong b;

    fmpz_mpoly_ctx_init(ctx, n, ORD_LEX);
    fmpz_mpoly_init(f, ctx);

    if (fmpz_mpoly_set_str_pretty(f, fstr, vars, ctx) != 0)
    {
        flint_printf("FAIL: cannot parse %s\n", fstr);
        flint_abort();
    }

    b = _qqbar_evaluate_fmpz_mpoly_separation_bits(f, x, D, WORD_MAX, ctx);

    if (exact ? (b != expected) : (b > expected))
    {
        flint_printf("FAIL (%s)\n", name);
        flint_printf("f = %s, D = %wd\n", fstr, D);
        flint_printf("b = %wd, expected %s %wd\n", b, exact ? "=" : "<=", expected);
        flint_abort();
    }

    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
}

TEST_FUNCTION_START(qqbar_evaluate_fmpz_mpoly_separation_bits, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * flint_test_multiplier(); iter++)
    {
        slong i, j, n, D, b0, b1, b2, b3;
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t f, g;
        qqbar_ptr x;
        qqbar_t E;
        int * used;
        int fail;

        n = 1 + n_randint(state, 5);
        fmpz_mpoly_ctx_init(ctx, n, ORD_LEX);

        fmpz_mpoly_init(f, ctx);
        fmpz_mpoly_init(g, ctx);
        x = _qqbar_vec_init(n);
        qqbar_init(E);
        used = flint_malloc(n * sizeof(int));

        _qqbar_vec_randtest_pool(x, n, state);
        fmpz_mpoly_randtest_bound(f, state, 1 + n_randint(state, 8), 6,
            1 + n_randint(state, 3), ctx);
        _fmpz_mpoly_randtest_vanish(f, x, n, state, ctx);

        /* the product of the degrees of the distinct entries used */
        fmpz_mpoly_used_vars(used, f, ctx);
        D = 1;
        for (i = 0; i < n; i++)
        {
            if (!used[i])
                continue;
            for (j = 0; j < i; j++)
                if (used[j] && qqbar_equal(x + i, x + j))
                    break;
            if (j == i)
                D *= qqbar_degree(x + i);
        }

        b0 = qqbar_evaluate_fmpz_mpoly_separation_bits(f, x, 0, ctx);
        b1 = qqbar_evaluate_fmpz_mpoly_separation_bits(f, x, D, ctx);
        b2 = _qqbar_evaluate_fmpz_mpoly_separation_bits(f, x, 0, WORD_MAX, ctx);
        b3 = _qqbar_evaluate_fmpz_mpoly_separation_bits(f, x, 0, 0, ctx);

        _qqbar_evaluate_fmpz_mpoly_merge(g, f, x, ctx);

        fail = 0;

        if (fmpz_mpoly_is_zero(g, ctx))
        {
            if (b0 != -WORD_MAX || b1 != -WORD_MAX || b2 != -WORD_MAX || b3 != -WORD_MAX)
                fail = 1;
        }
        else if (b0 == -WORD_MAX || b1 == -WORD_MAX || b2 == -WORD_MAX || b3 == -WORD_MAX)
        {
            fail = 2;
        }
        else if (b2 > b0 || b0 > b3)
        {
            /* the public function lies between no limit and limit 0 */
            fail = 4;
        }
        else if (qqbar_evaluate_fmpz_mpoly(E, f, x, 100, 2000, ctx) && !qqbar_is_zero(E))
        {
            if (!_check_bound(E, b0) || !_check_bound(E, b1) || !_check_bound(E, b2))
                fail = 3;
        }

        if (fail)
        {
            flint_printf("FAIL (%d)\n", fail);
            flint_printf("f = "); fmpz_mpoly_print_pretty(f, NULL, ctx); flint_printf("\n\n");
            flint_printf("g = "); fmpz_mpoly_print_pretty(g, NULL, ctx); flint_printf("\n\n");
            for (i = 0; i < n; i++)
            {
                flint_printf("x%wd = ", i + 1); qqbar_print(x + i); flint_printf("\n\n");
            }
            flint_printf("E = "); qqbar_print(E); flint_printf("\n\n");
            flint_printf("D = %wd, b0 = %wd, b1 = %wd, b2 = %wd, b3 = %wd\n\n", D, b0, b1, b2, b3);
            flint_abort();
        }

        fmpz_mpoly_clear(f, ctx);
        fmpz_mpoly_clear(g, ctx);
        fmpz_mpoly_ctx_clear(ctx);
        _qqbar_vec_clear(x, n);
        qqbar_clear(E);
        flint_free(used);
    }

    /* fixed values, with the maximum over the assignments: at most the
       ceiling of the bound evaluated in floating point by the same
       formulas */
    {
        qqbar_ptr x = _qqbar_vec_init(3);

        qqbar_set_ui(x + 0, 2);
        qqbar_sqrt(x + 0, x + 0);
        qqbar_set_ui(x + 1, 3);
        qqbar_sqrt(x + 1, x + 1);
        qqbar_set_ui(x + 2, 6);
        qqbar_sqrt(x + 2, x + 2);

        _check_fixed("sqrt 2 sqrt 3 - sqrt 6", "x1*x2 - x3", x, 3, 4, 7, 0);
        _check_fixed("cubic in sqrt 2, sqrt 3, sqrt 6, content 8",
            "-40*x1^3 - 24*x1^2*x2 + 48*x1*x3 + 80*x1 - 48*x2", x, 3, 4, 14, 0);

        qqbar_set_ui(x + 1, 3);
        qqbar_sub(x + 1, x + 1, x + 0);
        _check_fixed("3 - sqrt 2 - (3 - sqrt 2)", "3 - x1 - x2", x, 2, 2, 2, 0);

        qqbar_neg(x + 1, x + 0);
        _check_fixed("sqrt 2 - sqrt 2", "x1 + x2", x, 2, 0, -WORD_MAX, 1);

        _check_fixed("constant", "5", x, 1, 0, -2, 1);

        _qqbar_vec_clear(x, 3);
    }

    TEST_FUNCTION_END(state);
}
