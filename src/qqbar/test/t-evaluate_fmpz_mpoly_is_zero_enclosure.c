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
_qqbar_vec_randtest_pool_is_zero(qqbar_ptr x, slong n, flint_rand_t state)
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
_fmpz_mpoly_randtest_vanish_is_zero(fmpz_mpoly_t f, qqbar_srcptr x, slong n,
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

static void
_check_fixed_is_zero(const char * name, const char * fstr, qqbar_srcptr x,
    slong n, slong D, slong prec_max, slong max_work, truth_t expected)
{
    const char * vars[] = {"x1", "x2", "x3"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    truth_t r;

    fmpz_mpoly_ctx_init(ctx, n, ORD_LEX);
    fmpz_mpoly_init(f, ctx);

    if (fmpz_mpoly_set_str_pretty(f, fstr, vars, ctx) != 0)
    {
        flint_printf("FAIL: cannot parse %s\n", fstr);
        flint_abort();
    }

    r = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, D, prec_max,
        max_work, ctx);

    if (r != expected)
    {
        flint_printf("FAIL (%s)\n", name);
        flint_printf("f = %s, D = %wd, prec_max = %wd, max_work = %wd\n",
            fstr, D, prec_max, max_work);
        flint_printf("answer %d, expected %d\n", (int) r, (int) expected);
        flint_abort();
    }

    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
}

TEST_FUNCTION_START(qqbar_evaluate_fmpz_mpoly_is_zero_enclosure, state)
{
    slong iter, num_iter, num_compared;

    num_iter = 1000 * flint_test_multiplier();
    num_compared = 0;

    for (iter = 0; iter < num_iter; iter++)
    {
        slong i, j, n, D, b, prec_max, max_work;
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t f;
        qqbar_ptr x;
        qqbar_t E;
        int * used;
        int fail, zero;
        truth_t r, r0, rw, rp;

        n = 1 + n_randint(state, 5);
        fmpz_mpoly_ctx_init(ctx, n, ORD_LEX);

        fmpz_mpoly_init(f, ctx);
        x = _qqbar_vec_init(n);
        qqbar_init(E);
        used = flint_malloc(n * sizeof(int));

        _qqbar_vec_randtest_pool_is_zero(x, n, state);
        fmpz_mpoly_randtest_bound(f, state, 1 + n_randint(state, 8), 6,
            1 + n_randint(state, 3), ctx);
        _fmpz_mpoly_randtest_vanish_is_zero(f, x, n, state, ctx);

        /* the product of the degrees of the distinct entries used, or 0 */
        D = 0;
        if (n_randint(state, 2))
        {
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
        }

        prec_max = 2 + n_randint(state, 1999);
        switch (n_randint(state, 3))
        {
            case 0: max_work = 0; break;
            case 1: max_work = 1 + n_randint(state, 50); break;
            default: max_work = WORD_MAX;
        }

        r = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, D, prec_max,
            max_work, ctx);
        r0 = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, D, prec_max,
            0, ctx);
        rw = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, D, prec_max,
            WORD_MAX, ctx);

        fail = 0;
        rp = T_UNKNOWN;
        b = WORD_MAX;

        /* a larger limit of work only completes the test */
        if ((r0 != T_UNKNOWN && (r != r0 || rw != r0)) ||
            (r != T_UNKNOWN && rw != r))
            fail = 1;

        if (!fail && qqbar_evaluate_fmpz_mpoly(E, f, x, 100, 2000, ctx))
        {
            num_compared++;
            zero = qqbar_is_zero(E);

            if ((zero && (r == T_FALSE || rw == T_FALSE)) ||
                (!zero && (r == T_TRUE || rw == T_TRUE)))
                fail = 2;

            b = qqbar_evaluate_fmpz_mpoly_separation_bits(f, x, D, ctx);
            if (!fail && b < 10000)
            {
                rp = qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, D,
                    FLINT_MAX(b, 0) + 128 + n_randint(state, 100), ctx);
                if (rp != (zero ? T_TRUE : T_FALSE))
                    fail = 3;
            }
        }

        if (fail)
        {
            flint_printf("FAIL (%d)\n", fail);
            flint_printf("f = "); fmpz_mpoly_print_pretty(f, NULL, ctx); flint_printf("\n\n");
            for (i = 0; i < n; i++)
            {
                flint_printf("x%wd = ", i + 1); qqbar_print(x + i); flint_printf("\n\n");
            }
            flint_printf("E = "); qqbar_print(E); flint_printf("\n\n");
            flint_printf("D = %wd, prec_max = %wd, max_work = %wd, b = %wd\n",
                D, prec_max, max_work, b);
            flint_printf("r = %d, r0 = %d, rw = %d, rp = %d\n\n",
                (int) r, (int) r0, (int) rw, (int) rp);
            flint_abort();
        }

        fmpz_mpoly_clear(f, ctx);
        fmpz_mpoly_ctx_clear(ctx);
        _qqbar_vec_clear(x, n);
        qqbar_clear(E);
        flint_free(used);
    }

    /* the answers are compared only when exactification computes E: a
       generator whose values it rarely reaches would check almost nothing */
    if (5 * num_compared < 2 * num_iter)
        TEST_FUNCTION_FAIL("compared %wd iterations of %wd, expected at least 2/5\n",
            num_compared, num_iter);

    /* zeros that merging does not decide */
    {
        qqbar_ptr x = _qqbar_vec_init(3);

        qqbar_set_ui(x + 0, 2);
        qqbar_sqrt(x + 0, x + 0);
        qqbar_set_ui(x + 1, 3);
        qqbar_sqrt(x + 1, x + 1);
        qqbar_set_ui(x + 2, 6);
        qqbar_sqrt(x + 2, x + 2);

        _check_fixed_is_zero("sqrt 2 sqrt 3 - sqrt 6", "x1*x2 - x3", x, 3, 4,
            1000, 0, T_TRUE);
        _check_fixed_is_zero("sqrt 2 sqrt 3 - sqrt 6, D = 0", "x1*x2 - x3", x, 3, 0,
            1000, WORD_MAX, T_TRUE);
        _check_fixed_is_zero("sqrt 2 sqrt 3 - sqrt 6, prec_max = 4", "x1*x2 - x3", x, 3, 4,
            4, 0, T_UNKNOWN);
        _check_fixed_is_zero("sqrt 2 sqrt 3 - sqrt 6 + 1", "x1*x2 - x3 + 1", x, 3, 4,
            16, 0, T_FALSE);
        _check_fixed_is_zero("cubic in sqrt 2, sqrt 3, sqrt 6",
            "-40*x1^3 - 24*x1^2*x2 + 48*x1*x3 + 80*x1 - 48*x2", x, 3, 4,
            1000, 0, T_TRUE);

        /* zeros whose first ball containing 0 is above 2^-b: the precision
           lands on the predicted one, directly or after a growth step */
        _check_fixed_is_zero("(sqrt 2 sqrt 3 - sqrt 6)^20", "(x1*x2 - x3)^20", x, 3, 4,
            1000, 0, T_TRUE);
        _check_fixed_is_zero("(sqrt 2 sqrt 3 - sqrt 6)(sqrt 2 + sqrt 3 + sqrt 6)^30",
            "(x1*x2 - x3)*(x1 + x2 + x3)^30", x, 3, 4, 1000, 0, T_TRUE);

        qqbar_set_ui(x + 1, 3);
        qqbar_sub(x + 1, x + 1, x + 0);
        _check_fixed_is_zero("3 - sqrt 2 - (3 - sqrt 2)", "3 - x1 - x2", x, 2, 2,
            1000, 0, T_TRUE);

        qqbar_neg(x + 1, x + 0);
        _check_fixed_is_zero("sqrt 2 - sqrt 2", "x1 + x2", x, 2, 0, 2, 0, T_TRUE);

        _check_fixed_is_zero("constant", "0", x, 1, 0, 2, 0, T_TRUE);
        _check_fixed_is_zero("constant", "5", x, 1, 0, 2, 0, T_FALSE);

        _qqbar_vec_clear(x, 3);
    }

    /* an entry of degree 12 defers the bound to the first ball containing 0
       at 256 bits or at prec_max if smaller: x1 = 2^(1/12), x2 = 2^(1/6) */
    {
        qqbar_ptr x = _qqbar_vec_init(2);
        slong D;

        qqbar_set_ui(x + 0, 2);
        qqbar_root_ui(x + 0, x + 0, 12);
        qqbar_set_ui(x + 1, 2);
        qqbar_root_ui(x + 1, x + 1, 6);

        for (D = 12; D >= 0; D -= 12)
        {
            /* the bound computed at the cap of 100 bits, below 256, where
               the ball is already below 2^-b */
            _check_fixed_is_zero("2^(1/12)^2 - 2^(1/6), prec_max = 100", "x1^2 - x2",
                x, 2, D, 100, 0, T_TRUE);
            /* the ball at 64 bits contains 0 and only leads to the pass at
               256 bits, where the bound is computed and the ball is below
               2^-b */
            _check_fixed_is_zero("2^(1/12)^2 - 2^(1/6), prec_max = 1000", "x1^2 - x2",
                x, 2, D, 1000, 0, T_TRUE);
            /* the bound computed at 256 bits is larger than 256: the
               passes go on, at most to the predicted precision */
            _check_fixed_is_zero("(2^(1/12)^2 - 2^(1/6))^20", "(x1^2 - x2)^20",
                x, 2, D, 1048576, 0, T_TRUE);
            /* the bound computed at the cap of 100 bits is larger than 100,
               so the ball at the cap does not decide */
            _check_fixed_is_zero("(2^(1/12)^2 - 2^(1/6))^20, prec_max = 100",
                "(x1^2 - x2)^20", x, 2, D, 100, 0, T_UNKNOWN);
        }

        _qqbar_vec_clear(x, 2);
    }

    TEST_FUNCTION_END(state);
}
