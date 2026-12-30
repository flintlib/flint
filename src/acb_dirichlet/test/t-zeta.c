/*
    Copyright (C) 2026 Jay Christie

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "acb_poly.h"
#include "acb_dirichlet.h"

TEST_FUNCTION_START(acb_dirichlet_zeta, state)
{
    slong iter;

    /* large real part: compare with Euler-Maclaurin summation */
    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        acb_t s, t, u, v, a;
        slong prec, height;

        acb_init(s);
        acb_init(t);
        acb_init(u);
        acb_init(v);
        acb_init(a);

        prec = 2 + n_randint(state, 300);
        height = n_randint(state, FLINT_BITS - 4);

        arb_set_ui(acb_realref(s), 1 + n_randint(state, 1000));
        arb_mul_2exp_si(acb_realref(s), acb_realref(s), -(slong) n_randint(state, 7));
        arb_add_si(acb_realref(s), acb_realref(s), 13 + prec / 10, ARF_PREC_EXACT);
        arb_set_si(acb_imagref(s), n_randint(state, UWORD(1) << height));
        arb_mul_2exp_si(acb_imagref(s), acb_imagref(s), -(slong) n_randint(state, 10));

        if (n_randint(state, 2))
            acb_neg(s, s);

        acb_dirichlet_zeta(t, s, prec);

        if (arf_sgn(arb_midref(acb_realref(s))) > 0 && acb_rel_accuracy_bits(t) < prec - 2)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("prec = %wd\n\n", prec);
            flint_printf("s = "); acb_printd(s, 50); flint_printf("\n\n");
            flint_printf("t = "); acb_printd(t, 50); flint_printf("\n\n");
            flint_abort();
        }

        /* a ball containing s */
        acb_set(u, s);
        mag_set_ui_2exp_si(arb_radref(acb_realref(u)), n_randint(state, 100), -6);
        mag_set_ui_2exp_si(arb_radref(acb_imagref(u)), n_randint(state, 100), -6);
        acb_dirichlet_zeta(u, u, prec);

        if (arf_sgn(arb_midref(acb_realref(s))) > 0 && height <= 12)
        {
            acb_one(a);
            _acb_poly_zeta_cpx_series(v, s, a, 0, 1, prec);
        }
        else
        {
            acb_dirichlet_zeta(v, s, 1 + prec / 2);
        }

        if (!acb_overlaps(t, v) || !acb_overlaps(u, v))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("prec = %wd\n\n", prec);
            flint_printf("s = "); acb_printd(s, 50); flint_printf("\n\n");
            flint_printf("t = "); acb_printd(t, 50); flint_printf("\n\n");
            flint_printf("u = "); acb_printd(u, 50); flint_printf("\n\n");
            flint_printf("v = "); acb_printd(v, 50); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(s);
        acb_clear(t);
        acb_clear(u);
        acb_clear(v);
        acb_clear(a);
    }

    TEST_FUNCTION_END(state);
}
