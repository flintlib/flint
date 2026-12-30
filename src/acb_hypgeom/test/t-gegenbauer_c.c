/*
    Copyright (C) 2015 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "acb.h"
#include "acb_hypgeom.h"

TEST_FUNCTION_START(acb_hypgeom_gegenbauer_c, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t n, m, z, t, u, res1, res2;
        slong prec1, prec2;

        acb_init(n);
        acb_init(m);
        acb_init(z);
        acb_init(t);
        acb_init(u);
        acb_init(res1);
        acb_init(res2);

        prec1 = 2 + n_randint(state, 300);
        prec2 = 2 + n_randint(state, 300);

        if (n_randint(state, 2))
        {
            acb_set_si(m, n_randint(state, 20) - 10);
            acb_set_si(n, n_randint(state, 20) - 10);
        }
        else
        {
            acb_randtest_param(n, state, 1 + n_randint(state, 400), 10);
            acb_randtest_param(m, state, 1 + n_randint(state, 400), 10);
        }

        acb_randtest_param(z, state, 1 + n_randint(state, 400), 10);

        acb_hypgeom_gegenbauer_c(res1, n, m, z, prec1);

        acb_one(t);
        acb_mul_2exp_si(t, t, -1);
        acb_sub(t, m, t, prec2);
        acb_hypgeom_jacobi_p(res2, n, t, t, z, prec2);
        acb_add_ui(t, t, 1, prec2);
        acb_rising(t, t, n, prec2);
        acb_div(res2, res2, t, prec2);
        acb_mul_2exp_si(t, m, 1);
        acb_rising(t, t, n, prec2);
        acb_mul(res2, res2, t, prec2);

        if (!acb_overlaps(res1, res2))
        {
            flint_printf("FAIL: consistency 1\n\n");
            flint_printf("iter = %wd, prec1 = %wd, prec2 = %wd\n\n", iter, prec1, prec2);
            flint_printf("n = "); acb_printd(n, 30); flint_printf("\n\n");
            flint_printf("m = "); acb_printd(m, 30); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("res1 = "); acb_printd(res1, 30); flint_printf("\n\n");
            flint_printf("res2 = "); acb_printd(res2, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(n);
        acb_clear(m);
        acb_clear(z);
        acb_clear(t);
        acb_clear(u);
        acb_clear(res1);
        acb_clear(res2);
    }

    /* m + 1/2 a nonpositive integer, n > prec: the explicit sum
       sum_k (-1)^k (m)_(n-k) (2z)^(n-2k) / (k! (n-2k)!) */
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t n, m, z, t, u, res1, res2;
        slong prec, k, nn;

        acb_init(n);
        acb_init(m);
        acb_init(z);
        acb_init(t);
        acb_init(u);
        acb_init(res1);
        acb_init(res2);

        prec = 2 + n_randint(state, 30);
        nn = prec + 1 + n_randint(state, 30);

        acb_set_ui(n, nn);
        acb_set_si(m, -2 * (slong) n_randint(state, 40) - 1);
        acb_mul_2exp_si(m, m, -1);
        acb_set_si(z, n_randint(state, 21) - 10);
        acb_div_ui(z, z, 1 + n_randint(state, 8), 2 * prec + 100);
        if (n_randint(state, 2))
            arb_set_si(acb_imagref(z), n_randint(state, 5) - 2);

        acb_hypgeom_gegenbauer_c(res1, n, m, z, prec);

        acb_zero(res2);
        for (k = 0; 2 * k <= nn; k++)
        {
            acb_rising_ui(t, m, nn - k, 1000);
            if (k % 2)
                acb_neg(t, t);
            acb_mul_2exp_si(u, z, 1);
            acb_pow_ui(u, u, nn - 2 * k, 1000);
            acb_mul(t, t, u, 1000);
            arb_fac_ui(acb_realref(u), k, 1000);
            acb_div_arb(t, t, acb_realref(u), 1000);
            arb_fac_ui(acb_realref(u), nn - 2 * k, 1000);
            acb_div_arb(t, t, acb_realref(u), 1000);
            acb_add(res2, res2, t, 1000);
        }

        if (!acb_overlaps(res1, res2))
        {
            flint_printf("FAIL: half-integer m\n\n");
            flint_printf("prec = %wd\n\n", prec);
            flint_printf("n = "); acb_printd(n, 30); flint_printf("\n\n");
            flint_printf("m = "); acb_printd(m, 30); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("res1 = "); acb_printd(res1, 30); flint_printf("\n\n");
            flint_printf("res2 = "); acb_printd(res2, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(n);
        acb_clear(m);
        acb_clear(z);
        acb_clear(t);
        acb_clear(u);
        acb_clear(res1);
        acb_clear(res2);
    }

    TEST_FUNCTION_END(state);
}
