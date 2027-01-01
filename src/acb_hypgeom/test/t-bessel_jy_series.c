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
#include "acb_poly.h"
#include "acb_hypgeom.h"

/* Compare with the generic functions that are wrapped, for J or Y
   picked at random */
TEST_FUNCTION_START(acb_hypgeom_bessel_jy_series, state)
{
    slong iter;

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        acb_poly_t z, f, g;
        acb_t nu;
        gr_ctx_t ctx;
        slong n, prec;
        int status;
        int kind = n_randint(state, 2);

        acb_poly_init(z); acb_poly_init(f); acb_poly_init(g);
        acb_init(nu);

        prec = 2 + n_randint(state, 200);
        n = n_randint(state, 6);
        gr_ctx_init_complex_acb(ctx, prec);

        acb_randtest(nu, state, prec, 3);
        acb_poly_randtest(z, state, 1 + n_randint(state, 5), prec, 3);

        /* The wrapper is called with aliasing */
        acb_poly_set(f, z);

        if (kind == 0)
        {
            acb_hypgeom_bessel_j_series(f, nu, f, n, prec);
            status = gr_poly_bessel_j_series((gr_poly_struct *) g, nu,
                (const gr_poly_struct *) z, n, ctx);
        }
        else
        {
            acb_hypgeom_bessel_y_series(f, nu, f, n, prec);
            status = gr_poly_bessel_y_series((gr_poly_struct *) g, nu,
                (const gr_poly_struct *) z, n, ctx);
        }

        if (status == GR_SUCCESS && !acb_poly_overlaps(f, g))
        {
            flint_printf("FAIL (%s)\n\n", kind ? "Y" : "J");
            flint_printf("n = %wd, prec = %wd\n\n", n, prec);
            flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
            flint_printf("z = "); acb_poly_printd(z, 30); flint_printf("\n\n");
            flint_printf("f = "); acb_poly_printd(f, 30); flint_printf("\n\n");
            flint_printf("g = "); acb_poly_printd(g, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_poly_clear(z); acb_poly_clear(f); acb_poly_clear(g);
        acb_clear(nu);
        gr_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
