/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "gr_vec.h"
#include "gr_poly.h"

TEST_FUNCTION_START(gr_poly_compose_divconquer, state)
{
    slong iter;

    for (iter = 0; iter < 1000; iter++)
    {
        int status;
        gr_ctx_t ctx;
        gr_poly_t F, G, FG;
        gr_poly_t x, Fx, Gx, FxGx, FGx;

        /* Test F(x) + G(x) = (F + G)(x) */
        gr_ctx_init_random_commutative_ring(ctx, state);

        gr_poly_init(F, ctx);
        gr_poly_init(G, ctx);
        gr_poly_init(FG, ctx);
        gr_poly_init(x, ctx);
        gr_poly_init(Fx, ctx);
        gr_poly_init(Gx, ctx);
        gr_poly_init(FxGx, ctx);
        gr_poly_init(FGx, ctx);

        status = GR_SUCCESS;

        status |= gr_poly_randtest(F, state, 1 + n_randint(state, 12), ctx);
        status |= gr_poly_randtest(G, state, 1 + n_randint(state, 12), ctx);
        status |= gr_poly_randtest(x, state, 1 + n_randint(state, 12), ctx);
        status |= gr_poly_randtest(Fx, state, 1 + n_randint(state, 12), ctx);

        status |= gr_poly_add(FG, F, G, ctx);

        status |= gr_poly_compose_divconquer(Fx, F, x, ctx);
        status |= gr_poly_set(Gx, x, ctx); /* test aliasing */
        status |= gr_poly_compose_divconquer(Gx, G, Gx, ctx);
        status |= gr_poly_add(FxGx, Fx, Gx, ctx);
        status |= gr_poly_compose_divconquer(FGx, FG, x, ctx);

        if (status == GR_SUCCESS && gr_poly_equal(FxGx, FGx, ctx) == T_FALSE)
        {
            flint_printf("FAIL\n\n");
            flint_printf("F = "); gr_poly_print(F, ctx); flint_printf("\n");
            flint_printf("G = "); gr_poly_print(G, ctx); flint_printf("\n");
            flint_printf("x = "); gr_poly_print(x, ctx); flint_printf("\n");
            flint_printf("Fx = "); gr_poly_print(Fx, ctx); flint_printf("\n");
            flint_printf("Gx = "); gr_poly_print(Gx, ctx); flint_printf("\n");
            flint_printf("FxGx = "); gr_poly_print(FxGx, ctx); flint_printf("\n");
            flint_printf("FGx = "); gr_poly_print(FGx, ctx); flint_printf("\n");
            flint_abort();
        }

        /* underscore version, with leading zeros in F; x is kept short, since
           its powers are computed up to the padded length */
        status = gr_poly_truncate(x, x, 3, ctx);

        if (F->length > 0 && x->length > 0)
        {
            slong len1 = F->length + n_randint(state, 12);
            slong lenr = (len1 - 1) * (x->length - 1) + 1;

            gr_poly_fit_length(FG, len1, ctx);
            status |= _gr_vec_set(FG->coeffs, F->coeffs, F->length, ctx);
            status |= _gr_vec_zero(gr_poly_coeff_ptr(FG, F->length, ctx), len1 - F->length, ctx);

            gr_poly_fit_length(FGx, lenr, ctx);
            status |= _gr_vec_randtest(FGx->coeffs, state, lenr, ctx);
            status |= _gr_poly_compose_divconquer(FGx->coeffs, FG->coeffs, len1, x->coeffs, x->length, ctx);
            _gr_poly_set_length_normalise(FGx, lenr, ctx);
            _gr_poly_set_length_normalise(FG, len1, ctx);

            status |= gr_poly_compose_horner(Fx, F, x, ctx);

            if (status == GR_SUCCESS && gr_poly_equal(FGx, Fx, ctx) == T_FALSE)
            {
                flint_printf("FAIL (leading zeros)\n\n");
                flint_printf("len1 = %wd\n", len1);
                flint_printf("F = "); gr_poly_print(F, ctx); flint_printf("\n");
                flint_printf("x = "); gr_poly_print(x, ctx); flint_printf("\n");
                flint_printf("Fx = "); gr_poly_print(Fx, ctx); flint_printf("\n");
                flint_printf("FGx = "); gr_poly_print(FGx, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        gr_poly_clear(F, ctx);
        gr_poly_clear(G, ctx);
        gr_poly_clear(FG, ctx);
        gr_poly_clear(x, ctx);
        gr_poly_clear(Fx, ctx);
        gr_poly_clear(Gx, ctx);
        gr_poly_clear(FxGx, ctx);
        gr_poly_clear(FGx, ctx);

        gr_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
