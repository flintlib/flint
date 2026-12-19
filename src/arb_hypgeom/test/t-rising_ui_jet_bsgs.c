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

TEST_FUNCTION_START(arb_hypgeom_rising_ui_jet_bsgs, state)
{
    slong iter;

    for (iter = 0; iter < 500 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t x;
        arb_ptr r1, r2;
        slong prec, len, i;
        ulong n;

        prec = 2 + n_randint(state, 1500);
        len = 1 + n_randint(state, 7);
        n = n_randint(state, n_randint(state, 4) == 0 ? 3000 : 200);

        arb_init(x);
        r1 = _arb_vec_init(len);
        r2 = _arb_vec_init(len);

        switch (n_randint(state, 3))
        {
            case 0:
                arb_randtest(x, state, 1 + n_randint(state, 2000), 4);
                break;
            case 1:
                arb_randtest(x, state, 1 + n_randint(state, 2000), 4);
                arb_get_mid_arb(x, x);
                break;
            default:
                arb_set_si(x, (slong) n_randint(state, 100) - 50);
                arb_add_error_2exp_si(x, -(slong) n_randint(state, prec + 10));
        }

        arb_hypgeom_rising_ui_jet_bsgs(r1, x, n, len, prec);
        arb_hypgeom_rising_ui_jet_rs(r2, x, n, 0, len, prec + 20);

        for (i = 0; i < len; i++)
        {
            if (!arb_overlaps(r1 + i, r2 + i))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("n = %wu, len = %wd, prec = %wd, i = %wd\n\n", n, len, prec, i);
                flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("r1 = "); arb_printn(r1 + i, 100, 0); flint_printf("\n\n");
                flint_printf("r2 = "); arb_printn(r2 + i, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* accuracy for exact x >= 1 */
        if (arb_is_exact(x) && arf_cmp_si(arb_midref(x), 1) >= 0 && prec >= 30)
        {
            for (i = 0; i < len && i <= (slong) n; i++)
            {
                if (arb_rel_accuracy_bits(r1 + i) < prec - 20)
                {
                    flint_printf("FAIL: accuracy\n\n");
                    flint_printf("n = %wu, len = %wd, prec = %wd, i = %wd, acc = %wd\n\n", n, len, prec, i, arb_rel_accuracy_bits(r1 + i));
                    flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                    flint_printf("r1 = "); arb_printn(r1 + i, 100, 0); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        arb_clear(x);
        _arb_vec_clear(r1, len);
        _arb_vec_clear(r2, len);
    }

    TEST_FUNCTION_END(state);
}
