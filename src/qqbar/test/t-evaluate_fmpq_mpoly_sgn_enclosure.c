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
#include "fmpq_mpoly.h"
#include "qqbar.h"

/* Entries drawn from a small pool, with repeats, negations and complex
   conjugates, so that some of them are equal, opposite or conjugate. */
static void
_qqbar_vec_randtest_pool_fmpq_sgn(qqbar_ptr x, slong n, flint_rand_t state)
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

TEST_FUNCTION_START(qqbar_evaluate_fmpq_mpoly_sgn_enclosure, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong i, n;
        fmpq_mpoly_ctx_t ctx;
        fmpq_mpoly_t f;
        qqbar_ptr x;
        qqbar_t E, c;
        int fail, dre, dim, sre, sim;
        truth_t r;

        n = 1 + n_randint(state, 4);
        fmpq_mpoly_ctx_init(ctx, n, ORD_LEX);

        fmpq_mpoly_init(f, ctx);
        x = _qqbar_vec_init(n);
        qqbar_init(E);
        qqbar_init(c);

        _qqbar_vec_randtest_pool_fmpq_sgn(x, n, state);
        if (n_randint(state, 10) == 0)
            fmpq_mpoly_zero(f, ctx);
        else
            fmpq_mpoly_randtest_bound(f, state, 1 + n_randint(state, 6), 6,
                1 + n_randint(state, 3), ctx);

        dre = qqbar_evaluate_fmpq_mpoly_sgn_re_enclosure(&sre, f, x, 0,
            1 << 20, ctx);
        dim = qqbar_evaluate_fmpq_mpoly_sgn_im_enclosure(&sim, f, x, 0,
            1 << 20, ctx);
        r = qqbar_evaluate_fmpq_mpoly_is_real_enclosure(f, x, 0, 1 << 20, ctx);

        fail = 0;

        if (!dre || !dim || r == T_UNKNOWN)
        {
            fail = 1;
        }
        else if (fmpq_mpoly_is_zero(f, ctx))
        {
            if (sre != 0 || sim != 0 || r != T_TRUE)
                fail = 2;
        }
        else if (qqbar_evaluate_fmpz_mpoly(E, f->zpoly, x, 100, 2000, ctx->zctx))
        {
            /* E = content * value of zpoly */
            qqbar_set_fmpq(c, f->content);
            qqbar_mul(E, E, c);

            if (sre != qqbar_sgn_re(E) || sim != qqbar_sgn_im(E) ||
                r != (qqbar_is_real(E) ? T_TRUE : T_FALSE))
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
            flint_printf("sgn_re %d (decided %d), sgn_im %d (decided %d), is_real %d\n\n",
                sre, dre, sim, dim, (int) r);
            flint_abort();
        }

        fmpq_mpoly_clear(f, ctx);
        fmpq_mpoly_ctx_clear(ctx);
        _qqbar_vec_clear(x, n);
        qqbar_clear(E);
        qqbar_clear(c);
    }

    /* -(x1 - x2)/3 at x1 = i, x2 = sqrt 2 */
    {
        const char * vars[] = {"x1", "x2"};
        fmpq_mpoly_ctx_t ctx;
        fmpq_mpoly_t f;
        qqbar_ptr x;
        int dre, dim, sre, sim;
        truth_t r;

        fmpq_mpoly_ctx_init(ctx, 2, ORD_LEX);
        fmpq_mpoly_init(f, ctx);
        x = _qqbar_vec_init(2);

        qqbar_i(x + 0);
        qqbar_set_ui(x + 1, 2);
        qqbar_sqrt(x + 1, x + 1);

        if (fmpq_mpoly_set_str_pretty(f, "-(x1 - x2)/3", vars, ctx) != 0)
        {
            flint_printf("FAIL: cannot parse -(x1 - x2)/3\n");
            flint_abort();
        }

        dre = qqbar_evaluate_fmpq_mpoly_sgn_re_enclosure(&sre, f, x, 0, 1000, ctx);
        dim = qqbar_evaluate_fmpq_mpoly_sgn_im_enclosure(&sim, f, x, 0, 1000, ctx);
        r = qqbar_evaluate_fmpq_mpoly_is_real_enclosure(f, x, 0, 1000, ctx);

        if (!dre || !dim || sre != 1 || sim != -1 || r != T_FALSE)
        {
            flint_printf("FAIL (-(x1 - x2)/3)\n");
            flint_printf("sgn_re %d (decided %d), sgn_im %d (decided %d), is_real %d\n",
                sre, dre, sim, dim, (int) r);
            flint_abort();
        }

        fmpq_mpoly_zero(f, ctx);
        dre = qqbar_evaluate_fmpq_mpoly_sgn_re_enclosure(&sre, f, x, 0, 2, ctx);
        dim = qqbar_evaluate_fmpq_mpoly_sgn_im_enclosure(&sim, f, x, 0, 2, ctx);
        r = qqbar_evaluate_fmpq_mpoly_is_real_enclosure(f, x, 0, 2, ctx);

        if (!dre || !dim || sre != 0 || sim != 0 || r != T_TRUE)
        {
            flint_printf("FAIL (zero polynomial)\n");
            flint_printf("sgn_re %d (decided %d), sgn_im %d (decided %d), is_real %d\n",
                sre, dre, sim, dim, (int) r);
            flint_abort();
        }

        _qqbar_vec_clear(x, 2);
        fmpq_mpoly_clear(f, ctx);
        fmpq_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
