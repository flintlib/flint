/*
    Copyright (C) 2026 Jay Christie

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_poly.h"
#include "fmpq_poly.h"
#include "ca.h"

TEST_FUNCTION_START(ca_fmpz_poly_evaluate, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        ca_ctx_t ctx;
        fmpz_poly_t f, g, h;
        fmpq_poly_t q;
        ca_t x, fx, gx, hx, y;

        ca_ctx_init(ctx);
        fmpz_poly_init(f);
        fmpz_poly_init(g);
        fmpz_poly_init(h);
        fmpq_poly_init(q);
        ca_init(x, ctx);
        ca_init(fx, ctx);
        ca_init(gx, ctx);
        ca_init(hx, ctx);
        ca_init(y, ctx);

        ca_randtest(x, state, 5, 5, ctx);
        ca_randtest(fx, state, 5, 5, ctx);
        ca_randtest(gx, state, 5, 5, ctx);
        ca_randtest(hx, state, 5, 5, ctx);

        fmpz_poly_randtest(f, state, n_randint(state, 5), 5);
        fmpz_poly_randtest(g, state, n_randint(state, 5), 5);
        fmpz_poly_add(h, f, g);

        /* f(x) + g(x) = (f + g)(x) */
        ca_fmpz_poly_evaluate(fx, f, x, ctx);
        ca_fmpz_poly_evaluate(gx, g, x, ctx);
        ca_fmpz_poly_evaluate(hx, h, x, ctx);
        ca_add(y, fx, gx, ctx);

        if (ca_check_equal(y, hx, ctx) == T_FALSE)
        {
            flint_printf("FAIL!\n");
            flint_printf("f = "); fmpz_poly_print(f); flint_printf("\n\n");
            flint_printf("g = "); fmpz_poly_print(g); flint_printf("\n\n");
            flint_printf("x = "); ca_print(x, ctx); flint_printf("\n\n");
            flint_printf("fx = "); ca_print(fx, ctx); flint_printf("\n\n");
            flint_printf("gx = "); ca_print(gx, ctx); flint_printf("\n\n");
            flint_printf("hx = "); ca_print(hx, ctx); flint_printf("\n\n");
            flint_abort();
        }

        /* compare with fmpq_poly, and aliasing */
        fmpq_poly_set_fmpz_poly(q, f);
        ca_fmpq_poly_evaluate(y, q, x, ctx);
        ca_fmpz_poly_evaluate(x, f, x, ctx);

        if (ca_check_equal(fx, y, ctx) == T_FALSE ||
            ca_check_equal(fx, x, ctx) == T_FALSE)
        {
            flint_printf("FAIL (fmpq_poly, aliasing)!\n");
            flint_printf("f = "); fmpz_poly_print(f); flint_printf("\n\n");
            flint_printf("fx = "); ca_print(fx, ctx); flint_printf("\n\n");
            flint_printf("y = "); ca_print(y, ctx); flint_printf("\n\n");
            flint_printf("x = "); ca_print(x, ctx); flint_printf("\n\n");
            flint_abort();
        }

        fmpz_poly_clear(f);
        fmpz_poly_clear(g);
        fmpz_poly_clear(h);
        fmpq_poly_clear(q);
        ca_clear(x, ctx);
        ca_clear(fx, ctx);
        ca_clear(gx, ctx);
        ca_clear(hx, ctx);
        ca_clear(y, ctx);
        ca_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
