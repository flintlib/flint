/*
    Copyright (C) 2026 Joel Dahne

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr.h"
#include "gr_poly.h"
#include "arb_poly.h"
#include "arb_hypgeom.h"

/* Compare with the generic functions that are wrapped, for J or Y
   picked at random */
TEST_FUNCTION_START(arb_hypgeom_bessel_jy_series, state)
{
    slong iter;

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        arb_poly_t z, f, g;
        arb_t nu;
        gr_ctx_t ctx;
        slong n, prec;
        int status;
        int kind = n_randint(state, 2);

        arb_poly_init(z); arb_poly_init(f); arb_poly_init(g);
        arb_init(nu);

        prec = 2 + n_randint(state, 200);
        n = n_randint(state, 6);
        gr_ctx_init_real_arb(ctx, prec);

        arb_randtest(nu, state, prec, 3);
        arb_poly_randtest(z, state, 1 + n_randint(state, 5), prec, 3);

        /* The wrapper is called with aliasing */
        arb_poly_set(f, z);

        if (kind == 0)
        {
            arb_hypgeom_bessel_j_series(f, nu, f, n, prec);
            status = gr_poly_bessel_j_series((gr_poly_struct *) g, nu,
                (const gr_poly_struct *) z, n, ctx);
        }
        else
        {
            arb_hypgeom_bessel_y_series(f, nu, f, n, prec);
            status = gr_poly_bessel_y_series((gr_poly_struct *) g, nu,
                (const gr_poly_struct *) z, n, ctx);
        }

        if (status == GR_SUCCESS && !arb_poly_overlaps(f, g))
        {
            flint_printf("FAIL (%s)\n\n", kind ? "Y" : "J");
            flint_printf("n = %wd, prec = %wd\n\n", n, prec);
            flint_printf("nu = "); arb_printd(nu, 30); flint_printf("\n\n");
            flint_printf("z = "); arb_poly_printd(z, 30); flint_printf("\n\n");
            flint_printf("f = "); arb_poly_printd(f, 30); flint_printf("\n\n");
            flint_printf("g = "); arb_poly_printd(g, 30); flint_printf("\n\n");
            flint_abort();
        }

        arb_poly_clear(z); arb_poly_clear(f); arb_poly_clear(g);
        arb_clear(nu);
        gr_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
