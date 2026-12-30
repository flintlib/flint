/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdio.h>
#include "test_helpers.h"
#include "fq_default_mat.h"

TEST_FUNCTION_START(fq_default_mat_inlines, state)
{
    slong i;

    for (i = 0; i < 10 * flint_test_multiplier(); i++)
    {
        fmpz_t p;
        slong deg;
        fq_default_ctx_t ctx;
        fq_default_t t;
        fq_default_mat_t a, b, c, d, e, f, g;
        slong n = n_randint(state, 4) + 1;

        fmpz_init(p);
        fmpz_randprime(p, state, n_randint(state, 2) ? 60 : 120, 1);
        deg = n_randint(state, 4) + 1;
        fq_default_ctx_init(ctx, p, deg, "a");

        fq_default_init(t, ctx);
        fq_default_mat_init(a, n, n, ctx);
        fq_default_mat_init(b, n, n, ctx);
        fq_default_mat_init(c, n, n, ctx);
        fq_default_mat_init(d, n, n, ctx);
        fq_default_mat_init(e, n, n, ctx);
        fq_default_mat_init(f, n, n, ctx);
        fq_default_mat_init(g, n, n, ctx);

        fq_default_mat_randtest(a, state, ctx);
        fq_default_mat_randtest(b, state, ctx);
        fq_default_mat_randtest(c, state, ctx);
        fq_default_mat_randtest(d, state, ctx);
        fq_default_mat_randtest(e, state, ctx);
        fq_default_mat_randtest(f, state, ctx);
        fq_default_mat_randtest(g, state, ctx);

        fq_default_mat_add(e, a, b, ctx);
        fq_default_mat_mul(d, e, c, ctx);
        fq_default_mat_mul(f, a, c, ctx);
        fq_default_mat_mul(g, b, c, ctx);
        fq_default_mat_add(e, f, g, ctx);
        FLINT_TEST(fq_default_mat_equal(d, e, ctx));

        fq_default_mat_sub(e, a, b, ctx);
        fq_default_mat_mul(d, e, c, ctx);
        fq_default_mat_mul(f, a, c, ctx);
        fq_default_mat_mul(g, b, c, ctx);
        fq_default_mat_sub(e, f, g, ctx);
        FLINT_TEST(fq_default_mat_equal(d, e, ctx));

        /* printing works for every type (assume tmpfile() is broken on
           windows) */
#if !defined(_MSC_VER) && !defined(__MINGW32__)
        {
            FILE * tmp = tmpfile();

            if (tmp != NULL)
            {
                fq_default_mat_fprint(tmp, a, ctx);
                fq_default_mat_fprint_pretty(tmp, a, ctx);
                fclose(tmp);
            }
        }
#endif

        fq_default_clear(t, ctx);
        fq_default_mat_clear(a, ctx);
        fq_default_mat_clear(b, ctx);
        fq_default_mat_clear(c, ctx);
        fq_default_mat_clear(d, ctx);
        fq_default_mat_clear(e, ctx);
        fq_default_mat_clear(f, ctx);
        fq_default_mat_clear(g, ctx);
        fq_default_ctx_clear(ctx);
        fmpz_clear(p);
    }

    /* submul with the output aliased with a factor, for every
       representation */
    for (i = 0; i < 5 * 10 * flint_test_multiplier(); i++)
    {
        fmpz_t p;
        fq_default_ctx_t ctx;
        fq_default_mat_t A, B, C, D, X;
        slong n = n_randint(state, 5) + 1;
        int type = 1 + (i % 5);

        fmpz_init_set_ui(p, 7);
        fq_default_ctx_init_type(ctx, p, type <= FQ_DEFAULT_FQ ? 2 : 1, "a", type);

        fq_default_mat_init(A, n, n, ctx);
        fq_default_mat_init(B, n, n, ctx);
        fq_default_mat_init(C, n, n, ctx);
        fq_default_mat_init(D, n, n, ctx);
        fq_default_mat_init(X, n, n, ctx);

        fq_default_mat_randtest(A, state, ctx);
        fq_default_mat_randtest(B, state, ctx);
        fq_default_mat_randtest(C, state, ctx);

        fq_default_mat_submul(D, C, A, B, ctx);

        fq_default_mat_set(X, A, ctx);
        fq_default_mat_submul(X, C, X, B, ctx);
        FLINT_TEST(fq_default_mat_equal(X, D, ctx));

        fq_default_mat_set(X, B, ctx);
        fq_default_mat_submul(X, C, A, X, ctx);
        FLINT_TEST(fq_default_mat_equal(X, D, ctx));

        fq_default_mat_set(X, C, ctx);
        fq_default_mat_submul(X, X, A, B, ctx);
        FLINT_TEST(fq_default_mat_equal(X, D, ctx));

        fq_default_mat_clear(A, ctx);
        fq_default_mat_clear(B, ctx);
        fq_default_mat_clear(C, ctx);
        fq_default_mat_clear(D, ctx);
        fq_default_mat_clear(X, ctx);
        fq_default_ctx_clear(ctx);
        fmpz_clear(p);
    }

    TEST_FUNCTION_END(state);
}
