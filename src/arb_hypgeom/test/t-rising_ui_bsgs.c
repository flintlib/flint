/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "arb_hypgeom.h"

TEST_FUNCTION_START(arb_hypgeom_rising_ui_bsgs, state)
{
    slong iter;

    for (iter = 0; iter < 5000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t x, y, z, w;
        ulong n;
        slong prec, acc1, acc2;
        int exact;

        prec = 2 + n_randint(state, 1 + (n_randint(state, 4) ? 300 : 3000));
        n = n_randint(state, 1 + (1 << n_randint(state, 12)));

        arb_init(x);
        arb_init(y);
        arb_init(z);
        arb_init(w);

        switch (n_randint(state, 6))
        {
            case 0:
                /* small dyadic, possibly negative */
                arb_set_si(x, (slong) n_randint(state, 40) - 20);
                arb_mul_2exp_si(x, x, -(slong) n_randint(state, 4));
                break;
            case 1:
                arb_urandom(x, state, prec);
                arb_mul_ui(x, x, n_randint(state, 1000), prec);
                break;
            case 2:
                arb_randtest(x, state, prec, 1 + n_randint(state, 40));
                break;
            case 3:
                /* large */
                arb_urandom(x, state, prec);
                arb_add_ui(x, x, 1, prec);
                arb_mul_2exp_si(x, x, n_randint(state, 200));
                break;
            case 4:
                /* negative, crossing the poles */
                arb_urandom(x, state, prec);
                arb_sub_ui(x, x, n_randint(state, 2 * n + 2), prec);
                break;
            default:
                arb_randtest_special(x, state, prec, 1 + n_randint(state, 40));
        }

        exact = n_randint(state, 2);

        if (exact)
            mag_zero(arb_radref(x));
        else if (n_randint(state, 2))
            mag_set_ui_2exp_si(arb_radref(x), 1,
                -prec - (slong) n_randint(state, 20));

        exact = arb_is_exact(x);

        if (n_randint(state, 2))
        {
            arb_hypgeom_rising_ui_bsgs(y, x, n, prec);
        }
        else
        {
            arb_set(y, x);
            arb_hypgeom_rising_ui_bsgs(y, y, n, prec);
        }

        arb_hypgeom_rising_ui_rs(z, x, n, 0, prec + 50);

        if (!arb_overlaps(y, z))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("n = %wu, prec = %wd\n\n", n, prec);
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* accuracy comparable to rectangular splitting */
        if (exact && arf_is_finite(arb_midref(x)) &&
            arf_cmpabs_2exp_si(arb_midref(x), 64) < 0)
        {
            arb_hypgeom_rising_ui_rs(w, x, n, 0, prec);
            acc1 = arb_rel_accuracy_bits(y);
            acc2 = FLINT_MIN(arb_rel_accuracy_bits(w), prec);

            if (acc1 < acc2 - 10 - 2 * (slong) FLINT_BIT_COUNT(n))
            {
                flint_printf("FAIL: accuracy\n\n");
                flint_printf("n = %wu, prec = %wd, acc1 = %wd, acc2 = %wd\n\n",
                    n, prec, acc1, acc2);
                flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("w = "); arb_printn(w, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        arb_clear(x);
        arb_clear(y);
        arb_clear(z);
        arb_clear(w);
    }

    /* larger cases exercising the dispatch from arb_hypgeom_rising_ui_rec */
    for (iter = 0; iter < 2 * flint_test_multiplier(); iter++)
    {
        arb_t x, y, z;
        ulong n;
        slong prec;

        prec = 5000 + n_randint(state, 3000);
        n = 5000 + n_randint(state, 3000);

        arb_init(x);
        arb_init(y);
        arb_init(z);

        arb_urandom(x, state, prec);
        if (n_randint(state, 2))
            arb_mul_2exp_si(x, x, n_randint(state, 30));
        else
            arb_sub_ui(x, x, n_randint(state, n), prec);

        arb_hypgeom_rising_ui_rec(y, x, n, prec);
        arb_hypgeom_rising_ui_rs(z, x, n, 0, prec);

        if (!arb_overlaps(y, z) ||
            arb_rel_accuracy_bits(y) < arb_rel_accuracy_bits(z) - 40)
        {
            flint_printf("FAIL: large\n\n");
            flint_printf("n = %wu, prec = %wd\n\n", n, prec);
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(x);
        arb_clear(y);
        arb_clear(z);
    }

    TEST_FUNCTION_END(state);
}
