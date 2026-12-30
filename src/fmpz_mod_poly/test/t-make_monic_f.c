/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_mod.h"
#include "fmpz_mod_poly.h"

TEST_FUNCTION_START(fmpz_mod_poly_make_monic_f, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        fmpz_mod_ctx_t ctx;
        fmpz_mod_poly_t a, b, c;
        fmpz_t n, f, g;

        fmpz_init(n);
        fmpz_init(f);
        fmpz_init(g);

        fmpz_randtest_unsigned(n, state, 2 + n_randint(state, 100));
        fmpz_add_ui(n, n, 2);
        fmpz_mod_ctx_init(ctx, n);

        fmpz_mod_poly_init(a, ctx);
        fmpz_mod_poly_init(b, ctx);
        fmpz_mod_poly_init(c, ctx);

        fmpz_mod_poly_randtest(a, state, n_randint(state, 10), ctx);
        fmpz_mod_poly_randtest(b, state, n_randint(state, 10), ctx);

        /* f with an old value */
        fmpz_randtest(f, state, 100);

        if (n_randint(state, 2))
        {
            fmpz_mod_poly_make_monic_f(f, b, a, ctx);
        }
        else
        {
            fmpz_mod_poly_set(b, a, ctx);
            fmpz_mod_poly_make_monic_f(f, b, b, ctx);
        }

        if (a->length == 0)
            fmpz_one(g);
        else
            fmpz_gcd(g, a->coeffs + a->length - 1, n);

        if (!fmpz_equal(f, g))
        {
            flint_printf("FAIL (factor)\n");
            flint_printf("n = "); fmpz_print(n); flint_printf("\n");
            flint_printf("a = "); fmpz_mod_poly_print(a, ctx); flint_printf("\n");
            flint_printf("f = "); fmpz_print(f); flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        if (fmpz_is_one(f))
        {
            if (a->length != 0)
            {
                fmpz_mod_poly_scalar_mul_fmpz(c, b, a->coeffs + a->length - 1, ctx);
            }

            if (!fmpz_mod_poly_equal(c, a, ctx) || !fmpz_mod_poly_is_canonical(b, ctx)
                || (b->length != 0 && !fmpz_is_one(b->coeffs + b->length - 1)))
            {
                flint_printf("FAIL (monic)\n");
                flint_printf("n = "); fmpz_print(n); flint_printf("\n");
                flint_printf("a = "); fmpz_mod_poly_print(a, ctx); flint_printf("\n");
                flint_printf("b = "); fmpz_mod_poly_print(b, ctx); flint_printf("\n");
                fflush(stdout);
                flint_abort();
            }
        }

        fmpz_mod_poly_clear(a, ctx);
        fmpz_mod_poly_clear(b, ctx);
        fmpz_mod_poly_clear(c, ctx);
        fmpz_mod_ctx_clear(ctx);

        fmpz_clear(n);
        fmpz_clear(f);
        fmpz_clear(g);
    }

    TEST_FUNCTION_END(state);
}
