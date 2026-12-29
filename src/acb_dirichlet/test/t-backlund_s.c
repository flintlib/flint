/*
    Copyright (C) 2019 D.H.J Polymath

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "acb_dirichlet.h"

TEST_FUNCTION_START(acb_dirichlet_backlund_s, state)
{
    slong iter;

    for (iter = 0; iter < 500 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t a, b, c;
        slong prec1, prec2;

        prec1 = 2 + n_randint(state, 100);
        prec2 = 2 + n_randint(state, 100);

        arb_init(a);
        arb_init(b);
        arb_init(c);

        arb_randtest(a, state, 1 + n_randint(state, 1000), 4);

        acb_dirichlet_backlund_s(b, a, prec1);

        if (n_randint(state, 2))
        {
            acb_dirichlet_backlund_s(c, a, prec2);
        }
        else  /* test aliasing */
        {
            arb_set(c, a);
            acb_dirichlet_backlund_s(c, c, prec2);
        }

        if (!arb_overlaps(b, c))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(c);
    }

    /* wide and non-finite input */
    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        arb_t a, b, c;
        slong prec;

        prec = 2 + n_randint(state, 100);

        arb_init(a);
        arb_init(b);
        arb_init(c);

        if (n_randint(state, 2))
        {
            arb_randtest_special(a, state, 1 + n_randint(state, 100), 4);
        }
        else
        {
            arb_set_ui(a, n_randint(state, UWORD(1) << 30));
            mag_set_ui(arb_radref(a), 2 + n_randint(state, 100));
        }

        acb_dirichlet_backlund_s(b, a, prec);
        arb_set(c, a);
        acb_dirichlet_backlund_s(c, c, prec);

        if ((!arb_is_finite(a) && arb_is_finite(b))
            || !(arb_equal(b, c) || (arf_is_nan(arb_midref(b)) && arf_is_nan(arb_midref(c)))))
        {
            flint_printf("FAIL: wide or non-finite\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(c);
    }

    TEST_FUNCTION_END(state);
}
