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
#include "acb.h"
#include "acb_hypgeom.h"

static void
_randtest_part(arb_t x, flint_rand_t state, ulong n, slong prec)
{
    switch (n_randint(state, 7))
    {
        case 0:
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
            arb_urandom(x, state, prec);
            arb_add_ui(x, x, 1, prec);
            arb_mul_2exp_si(x, x, n_randint(state, 200));
            break;
        case 4:
            arb_urandom(x, state, prec);
            arb_sub_ui(x, x, n_randint(state, 2 * n + 2), prec);
            break;
        case 5:
            arb_zero(x);
            break;
        default:
            arb_randtest_special(x, state, prec, 1 + n_randint(state, 40));
    }
}

TEST_FUNCTION_START(acb_hypgeom_rising_ui_bsgs, state)
{
    slong iter;

    for (iter = 0; iter < 3000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t x;
        acb_ptr y, z, w;
        ulong n;
        slong prec, len, i, acc1, acc2;
        int exact;

        prec = 2 + n_randint(state, 1 + (n_randint(state, 4) ? 300 : 2000));
        n = n_randint(state, 1 + (1 << n_randint(state, 11)));
        len = n_randint(state, 3) ? 1 : 1 + n_randint(state, 4);

        acb_init(x);
        y = _acb_vec_init(len);
        z = _acb_vec_init(len);
        w = _acb_vec_init(len);

        _randtest_part(acb_realref(x), state, n, prec);
        _randtest_part(acb_imagref(x), state, n, prec);

        exact = n_randint(state, 2);

        if (exact)
        {
            mag_zero(arb_radref(acb_realref(x)));
            mag_zero(arb_radref(acb_imagref(x)));
        }
        else if (n_randint(state, 2))
        {
            mag_set_ui_2exp_si(arb_radref(acb_realref(x)), 1,
                -prec - (slong) n_randint(state, 20));
            mag_set_ui_2exp_si(arb_radref(acb_imagref(x)), 1,
                -prec - (slong) n_randint(state, 20));
        }

        exact = acb_is_exact(x);

        if (len == 1)
        {
            if (n_randint(state, 2))
            {
                acb_hypgeom_rising_ui_bsgs(y, x, n, prec);
            }
            else
            {
                acb_set(y, x);
                acb_hypgeom_rising_ui_bsgs(y, y, n, prec);
            }

            acb_hypgeom_rising_ui_rs(z, x, n, 0, prec + 50);
        }
        else
        {
            acb_hypgeom_rising_ui_jet_bsgs(y, x, n, len, prec);
            acb_hypgeom_rising_ui_jet_rs(z, x, n, 0, len, prec + 50);
        }

        for (i = 0; i < len; i++)
        {
            if (!acb_overlaps(y + i, z + i))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("n = %wu, prec = %wd, len = %wd, i = %wd\n\n", n, prec, len, i);
                flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); acb_printn(y + i, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); acb_printn(z + i, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* accuracy comparable to rectangular splitting */
        if (exact && len == 1 && acb_is_finite(x) &&
            arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), 64) < 0 &&
            arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), 64) < 0)
        {
            acb_hypgeom_rising_ui_rs(w, x, n, 0, prec);
            acc1 = acb_rel_accuracy_bits(y);
            acc2 = FLINT_MIN(acb_rel_accuracy_bits(w), prec);

            if (acc1 < acc2 - 10 - 2 * (slong) FLINT_BIT_COUNT(n))
            {
                flint_printf("FAIL: accuracy\n\n");
                flint_printf("n = %wu, prec = %wd, acc1 = %wd, acc2 = %wd\n\n",
                    n, prec, acc1, acc2);
                flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); acb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("w = "); acb_printn(w, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(x);
        _acb_vec_clear(y, len);
        _acb_vec_clear(z, len);
        _acb_vec_clear(w, len);
    }

    /* larger cases exercising the dispatch */
    for (iter = 0; iter < 2 * flint_test_multiplier(); iter++)
    {
        acb_t x;
        acb_ptr y, z;
        ulong n;
        slong prec, len, i;

        prec = 5000 + n_randint(state, 3000);
        n = 5000 + n_randint(state, 3000);
        len = 1 + n_randint(state, 2);

        acb_init(x);
        y = _acb_vec_init(len);
        z = _acb_vec_init(len);

        acb_urandom(x, state, prec);
        if (n_randint(state, 2))
            acb_mul_2exp_si(x, x, n_randint(state, 30));
        else
            acb_sub_ui(x, x, n_randint(state, n), prec);
        if (n_randint(state, 2))
            arb_mul_2exp_si(acb_imagref(x), acb_imagref(x), n_randint(state, 20));

        acb_hypgeom_rising_ui_jet(y, x, n, len, prec);
        acb_hypgeom_rising_ui_jet_rs(z, x, n, 0, len, prec);

        for (i = 0; i < len; i++)
        {
            if (!acb_overlaps(y + i, z + i) ||
                acb_rel_accuracy_bits(y + i) < acb_rel_accuracy_bits(z + i) - 40)
            {
                flint_printf("FAIL: large\n\n");
                flint_printf("n = %wu, prec = %wd, len = %wd\n\n", n, prec, len);
                flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); acb_printn(y + i, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); acb_printn(z + i, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(x);
        _acb_vec_clear(y, len);
        _acb_vec_clear(z, len);
    }

    TEST_FUNCTION_END(state);
}
