/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpq.h"
#include "fmpq_poly.h"
#include "padic_poly.h"

TEST_FUNCTION_START(padic_poly_scalar_mul_padic, state)
{
    int i, result;

    /* Compare with the product in Q[x], with aliasing */
    for (i = 0; i < 2000 * flint_test_multiplier(); i++)
    {
        fmpz_t p;
        slong N, M;
        padic_ctx_t ctx;
        padic_poly_t a, b, d;
        padic_t c;
        fmpq_poly_t f;
        fmpq_t g;

        fmpz_init_set_ui(p, n_randint(state, 2) ? n_randtest_prime(state, 0) : 2);
        N = n_randint(state, 30) + 1;
        M = n_randint(state, 30) + 1;
        padic_ctx_init(ctx, p, 0, 40, PADIC_SERIES);

        padic_poly_init2(a, 0, N);
        padic_poly_init2(b, 0, M);
        padic_poly_init2(d, 0, M);
        padic_init2(c, n_randint(state, 30) + 1);
        fmpq_poly_init(f);
        fmpq_init(g);

        padic_poly_randtest(a, state, n_randint(state, 10), ctx);
        padic_randtest(c, state, ctx);

        if (n_randint(state, 2))
        {
            padic_poly_get_fmpq_poly(f, a, ctx);
            padic_poly_scalar_mul_padic(b, a, c, ctx);
        }
        else
        {
            padic_poly_set(b, a, ctx);
            padic_poly_get_fmpq_poly(f, b, ctx);
            padic_poly_scalar_mul_padic(b, b, c, ctx);
        }

        padic_get_fmpq(g, c, ctx);
        fmpq_poly_scalar_mul_fmpq(f, f, g);
        padic_poly_set_fmpq_poly(d, f, ctx);

        result = (padic_poly_equal(b, d) && padic_poly_is_reduced(b, ctx));
        if (!result)
        {
            flint_printf("FAIL:\n");
            flint_printf("a = "), padic_poly_debug(a), flint_printf("\n\n");
            flint_printf("c = "), padic_print(c, ctx), flint_printf("\n\n");
            flint_printf("b = "), padic_poly_debug(b), flint_printf("\n\n");
            flint_printf("d = "), padic_poly_debug(d), flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        padic_poly_clear(a);
        padic_poly_clear(b);
        padic_poly_clear(d);
        padic_clear(c);
        fmpq_poly_clear(f);
        fmpq_clear(g);

        padic_ctx_clear(ctx);
        fmpz_clear(p);
    }

    TEST_FUNCTION_END(state);
}
