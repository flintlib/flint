/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq.h"
#include "arb.h"

TEST_FUNCTION_START(arb_trunc, state)
{
    slong iter;

    for (iter = 0; iter < 100000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t a, b;
        arf_t t;
        fmpq_t x;
        fmpz_t y;
        slong prec;

        arb_init(a);
        arb_init(b);
        arf_init(t);
        fmpq_init(x);
        fmpz_init(y);

        if (n_randint(state, 2))
        {
            arb_randtest(a, state, 1 + n_randint(state, 200), 10);
        }
        else
        {
            /* small dyadic endpoints, such as [-1, 1/2] or [0, 1] */
            slong e = n_randint(state, 4);
            arf_set_si_2exp_si(arb_midref(a), (slong) n_randint(state, 33) - 16, -e);
            mag_set_ui_2exp_si(arb_radref(a), n_randint(state, 17), -e);
        }

        arb_randtest(b, state, 1 + n_randint(state, 200), 10);
        prec = 2 + n_randint(state, 200);

        switch (n_randint(state, 3))
        {
            case 0:
                arb_get_lbound_arf(t, a, ARF_PREC_EXACT);
                arf_get_fmpq(x, t);
                break;
            case 1:
                arb_get_ubound_arf(t, a, ARF_PREC_EXACT);
                arf_get_fmpq(x, t);
                break;
            default:
                arb_get_rand_fmpq(x, state, a, 1 + n_randint(state, 200));
        }

        if (n_randint(state, 2))
        {
            arb_trunc(b, a, prec);
        }
        else
        {
            arb_set(b, a);
            arb_trunc(b, b, prec);
        }

        fmpz_tdiv_q(y, fmpq_numref(x), fmpq_denref(x));

        if (!arb_contains_fmpz(b, y))
        {
            flint_printf("FAIL: containment\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("x = "); fmpq_print(x); flint_printf("\n\n");
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("y = "); fmpz_print(y); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(b);
        arf_clear(t);
        fmpq_clear(x);
        fmpz_clear(y);
    }

    TEST_FUNCTION_END(state);
}
