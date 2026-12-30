/*
    Copyright (C) 2012, 2013 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq.h"
#include "acb.h"

TEST_FUNCTION_START(acb_zeta, state)
{
    slong iter;

    for (iter = 0; iter < 3000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, c;
        slong prec1, prec2;

        prec1 = 2 + n_randint(state, 500);
        prec2 = prec1 + 30;

        acb_init(a);
        acb_init(b);
        acb_init(c);

        arb_randtest_precise(acb_realref(a), state, 1 + n_randint(state, 500), 5);
        arb_randtest_precise(acb_imagref(a), state, 1 + n_randint(state, 500), 3);

        acb_zeta(b, a, prec1);
        acb_zeta(c, a, prec2);

        if (!acb_overlaps(b, c))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("a = "); acb_print(a); flint_printf("\n\n");
            flint_printf("b = "); acb_print(b); flint_printf("\n\n");
            flint_printf("c = "); acb_print(c); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(a);
        acb_clear(b);
        acb_clear(c);
    }

    /* wide real parts, also high up in the critical strip */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, c, d;
        fmpq_t q;
        slong prec;

        acb_init(a);
        acb_init(b);
        acb_init(c);
        acb_init(d);
        fmpq_init(q);

        prec = 2 + n_randint(state, 100);

        arb_set_si(acb_realref(a), (slong) n_randint(state, 41) - 20);
        arb_mul_2exp_si(acb_realref(a), acb_realref(a), -2);
        mag_set_ui_2exp_si(arb_radref(acb_realref(a)), 1 + n_randint(state, 80), -3);
        arb_set_ui(acb_imagref(a), 10 + n_randint(state, 5000));

        /* a point in a */
        arb_get_rand_fmpq(q, state, acb_realref(a), 10);
        arb_set_fmpq(acb_realref(b), q, 100);
        arb_set(acb_imagref(b), acb_imagref(a));

        acb_zeta(c, a, prec);
        acb_zeta(d, b, prec);

        if (!acb_is_finite(c) || !acb_overlaps(c, d))
        {
            flint_printf("FAIL: wide\n\n");
            flint_printf("a = "); acb_printd(a, 30); flint_printf("\n\n");
            flint_printf("b = "); acb_printd(b, 30); flint_printf("\n\n");
            flint_printf("c = "); acb_printd(c, 30); flint_printf("\n\n");
            flint_printf("d = "); acb_printd(d, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(a);
        acb_clear(b);
        acb_clear(c);
        acb_clear(d);
        fmpq_clear(q);
    }

    TEST_FUNCTION_END(state);
}
