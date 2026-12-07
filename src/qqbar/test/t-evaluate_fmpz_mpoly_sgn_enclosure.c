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

/* Entries drawn from a small pool, with repeats, negations and complex
   conjugates, so that some of them are equal, opposite or conjugate. */
static void
_qqbar_vec_randtest_pool_sgn(qqbar_ptr x, slong n, flint_rand_t state)
{
    slong i, pool_len, deg;
    qqbar_ptr pool;
    fmpz_poly_t p;

    fmpz_poly_init(p);
    do {
        fmpz_poly_randtest_irreducible(p, state, 2 + n_randint(state, 4), 4);
    } while (fmpz_poly_degree(p) < 1);

    deg = fmpz_poly_degree(p);
    pool_len = deg + 2;
    pool = _qqbar_vec_init(pool_len);

    qqbar_roots_fmpz_poly(pool, p, 0);
    qqbar_randtest(pool + deg, state, 1 + n_randint(state, 3), 4);
    qqbar_randtest(pool + deg + 1, state, 1 + n_randint(state, 3), 4);

    for (i = 0; i < n; i++)
    {
        if (i > 0 && n_randint(state, 4) == 0)
            qqbar_conj(x + i, x + n_randint(state, i));
        else
            qqbar_set(x + i, pool + n_randint(state, pool_len));

        if (n_randint(state, 3) == 0)
            qqbar_neg(x + i, x + i);
    }

    _qqbar_vec_clear(pool, pool_len);
    fmpz_poly_clear(p);
}

/* The product of the degrees of the distinct numbers among the entries
   used by f and their conjugates, a bound of the degree of a field that
   holds them all, or 0 when it exceeds max_D. */
static slong
_degree_product_sgn(const fmpz_mpoly_t f, qqbar_srcptr x, slong n,
    slong max_D, const fmpz_mpoly_ctx_t ctx)
{
    slong i, j, len, D;
    qqbar_ptr y;
    int * used;

    used = flint_malloc(n * sizeof(int));
    y = _qqbar_vec_init(2 * n);
    fmpz_mpoly_used_vars(used, f, ctx);

    len = 0;
    for (i = 0; i < n; i++)
    {
        if (!used[i])
            continue;
        qqbar_set(y + len, x + i);
        qqbar_conj(y + len + 1, x + i);
        len += 2;
    }

    D = 1;
    for (i = 0; i < len && D != 0; i++)
    {
        for (j = 0; j < i; j++)
            if (qqbar_equal(y + i, y + j))
                break;
        if (j == i)
        {
            D *= qqbar_degree(y + i);
            if (D > max_D)
                D = 0;
        }
    }

    _qqbar_vec_clear(y, 2 * n);
    flint_free(used);
    return D;
}

static void
_check_fixed_sgn(const char * name, const char * fstr, qqbar_srcptr x,
    slong prec_max, int decided_re, int re, int decided_im, int im,
    truth_t real)
{
    const char * vars[] = {"x1", "x2"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    int dre, dim, sre, sim;
    truth_t r;

    fmpz_mpoly_ctx_init(ctx, 2, ORD_LEX);
    fmpz_mpoly_init(f, ctx);

    if (fmpz_mpoly_set_str_pretty(f, fstr, vars, ctx) != 0)
    {
        flint_printf("FAIL: cannot parse %s\n", fstr);
        flint_abort();
    }

    dre = qqbar_evaluate_fmpz_mpoly_sgn_re_enclosure(&sre, f, x, 0, prec_max, ctx);
    dim = qqbar_evaluate_fmpz_mpoly_sgn_im_enclosure(&sim, f, x, 0, prec_max, ctx);
    r = qqbar_evaluate_fmpz_mpoly_is_real_enclosure(f, x, 0, prec_max, ctx);

    if (dre != decided_re || dim != decided_im || sre != re || sim != im ||
        r != real)
    {
        flint_printf("FAIL (%s)\n", name);
        flint_printf("f = %s, prec_max = %wd\n", fstr, prec_max);
        flint_printf("sgn_re %d (decided %d), sgn_im %d (decided %d), is_real %d\n",
            sre, dre, sim, dim, (int) r);
        flint_printf("expected sgn_re %d (decided %d), sgn_im %d (decided %d), "
            "is_real %d\n", re, decided_re, im, decided_im, (int) real);
        flint_abort();
    }

    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
}

TEST_FUNCTION_START(qqbar_evaluate_fmpz_mpoly_sgn_enclosure, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong i, n, D, k;
        slong Ds[2];
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t f;
        qqbar_ptr x;
        qqbar_t E;
        int fail, dre, dim, sre, sim;
        truth_t r;

        n = 1 + n_randint(state, 4);
        fmpz_mpoly_ctx_init(ctx, n, ORD_LEX);

        fmpz_mpoly_init(f, ctx);
        x = _qqbar_vec_init(n);
        qqbar_init(E);

        _qqbar_vec_randtest_pool_sgn(x, n, state);
        fmpz_mpoly_randtest_bound(f, state, 1 + n_randint(state, 6), 6,
            1 + n_randint(state, 3), ctx);

        /* a larger D only raises the separation bound: up to this value
           the tests decide well within the cap on the precision */
        Ds[0] = 0;
        Ds[1] = _degree_product_sgn(f, x, n, 1000, ctx);

        fail = 0;
        dre = dim = sre = sim = 0;
        r = T_UNKNOWN;
        D = 0;

        if (qqbar_evaluate_fmpz_mpoly(E, f, x, 100, 2000, ctx))
        {
            for (k = 0; k < 2 && !fail; k++)
            {
                D = Ds[k];
                if (k == 1 && D == 0)
                    break;

                dre = qqbar_evaluate_fmpz_mpoly_sgn_re_enclosure(&sre, f, x, D,
                    1 << 20, ctx);
                dim = qqbar_evaluate_fmpz_mpoly_sgn_im_enclosure(&sim, f, x, D,
                    1 << 20, ctx);
                r = qqbar_evaluate_fmpz_mpoly_is_real_enclosure(f, x, D,
                    1 << 20, ctx);

                if (!dre || !dim || r == T_UNKNOWN)
                    fail = 1;
                else if (sre != qqbar_sgn_re(E) || sim != qqbar_sgn_im(E) ||
                    r != (qqbar_is_real(E) ? T_TRUE : T_FALSE))
                    fail = 2;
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
            flint_printf("D = %wd: sgn_re %d (decided %d), sgn_im %d (decided %d), "
                "is_real %d\n", D, sre, dre, sim, dim, (int) r);
            flint_printf("expected sgn_re %d, sgn_im %d, is_real %d\n\n",
                qqbar_sgn_re(E), qqbar_sgn_im(E), qqbar_is_real(E));
            flint_abort();
        }

        fmpz_mpoly_clear(f, ctx);
        fmpz_mpoly_ctx_clear(ctx);
        _qqbar_vec_clear(x, n);
        qqbar_clear(E);
    }

    /* x1 = i, x2 = sqrt 2 */
    {
        qqbar_ptr x = _qqbar_vec_init(2);

        qqbar_i(x + 0);
        qqbar_set_ui(x + 1, 2);
        qqbar_sqrt(x + 1, x + 1);

        _check_fixed_sgn("i - sqrt 2", "x1 - x2", x, 1000, 1, -1, 1, 1, T_FALSE);
        _check_fixed_sgn("i^2 + 1", "x1^2 + 1", x, 1000, 1, 0, 1, 0, T_TRUE);
        _check_fixed_sgn("i sqrt 2", "x1*x2", x, 1000, 1, 0, 1, 1, T_FALSE);
        _check_fixed_sgn("sqrt 2^2 - 3", "x2^2 - 3", x, 1000, 1, -1, 1, 0, T_TRUE);
        _check_fixed_sgn("constant", "5", x, 2, 1, 1, 1, 0, T_TRUE);

        /* 10^15 sqrt 2 - 1414213562373095 = 0.0488...: the ball of
           10^15 sqrt 2 at 10 bits has a radius of order 10^12, so the real
           part is not decided; the imaginary part merges to 0 */
        _check_fixed_sgn("10^15 sqrt 2 - 1414213562373095, prec_max = 10",
            "1000000000000000*x2 - 1414213562373095", x, 10, 0, 0, 1, 0, T_TRUE);
        _check_fixed_sgn("10^15 sqrt 2 - 1414213562373095, prec_max = 1000",
            "1000000000000000*x2 - 1414213562373095", x, 1000, 1, 1, 1, 0, T_TRUE);
        /* the same times i: conj(i) = -i merges the real part to 0 */
        _check_fixed_sgn("i (10^15 sqrt 2 - 1414213562373095), prec_max = 10",
            "x1*(1000000000000000*x2 - 1414213562373095)", x, 10, 1, 0, 0, 0,
            T_UNKNOWN);
        _check_fixed_sgn("i (10^15 sqrt 2 - 1414213562373095), prec_max = 1000",
            "x1*(1000000000000000*x2 - 1414213562373095)", x, 1000, 1, 0, 1, 1,
            T_FALSE);

        _qqbar_vec_clear(x, 2);
    }

    /* no variable: a constant is real */
    {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t f;
        int dre, dim, sre, sim;
        truth_t r;

        fmpz_mpoly_ctx_init(ctx, 0, ORD_LEX);
        fmpz_mpoly_init(f, ctx);
        fmpz_mpoly_set_si(f, -7, ctx);

        dre = qqbar_evaluate_fmpz_mpoly_sgn_re_enclosure(&sre, f, NULL, 0, 2, ctx);
        dim = qqbar_evaluate_fmpz_mpoly_sgn_im_enclosure(&sim, f, NULL, 0, 2, ctx);
        r = qqbar_evaluate_fmpz_mpoly_is_real_enclosure(f, NULL, 0, 2, ctx);

        if (!dre || !dim || sre != -1 || sim != 0 || r != T_TRUE)
        {
            flint_printf("FAIL (no variable)\n");
            flint_printf("sgn_re %d (decided %d), sgn_im %d (decided %d), is_real %d\n",
                sre, dre, sim, dim, (int) r);
            flint_abort();
        }

        fmpz_mpoly_clear(f, ctx);
        fmpz_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
