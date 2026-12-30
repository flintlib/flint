/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "acb.h"
#include "acb_modular.h"

TEST_FUNCTION_START(acb_modular_eta_sum, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t q, t, u, v;
        slong prec, k;

        acb_init(q);
        acb_init(t);
        acb_init(u);
        acb_init(v);

        prec = 2 + n_randint(state, 200);

        /* |q| < 1/2, sometimes small so that few terms are used */
        acb_randtest(q, state, 1 + n_randint(state, 200), 1);
        acb_mul_2exp_si(q, q, -1 - (slong) n_randint(state, 30));
        if (n_randint(state, 2))
            arb_zero(acb_imagref(q));

        acb_modular_eta_sum(t, q, prec);

        /* the product prod_{k >= 1} (1 - q^k) up to an error q^K / (1 - q) */
        acb_one(u);
        for (k = 1; k <= 400; k++)
        {
            acb_pow_ui(v, q, k, prec + 30);
            acb_sub_ui(v, v, 1, prec + 30);
            acb_mul(u, u, v, prec + 30);
            acb_neg(u, u);
        }
        acb_get_mag(arb_radref(acb_realref(v)), q);
        mag_pow_ui(arb_radref(acb_realref(v)), arb_radref(acb_realref(v)), 401);
        mag_mul_2exp_si(arb_radref(acb_realref(v)), arb_radref(acb_realref(v)), 1);
        acb_add_error_mag(u, arb_radref(acb_realref(v)));

        if (!acb_overlaps(t, u))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("q = "); acb_printd(q, 30); flint_printf("\n\n");
            flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
            flint_printf("u = "); acb_printd(u, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_set(u, q);
        acb_modular_eta_sum(u, u, prec);

        if (!acb_equal(t, u))
        {
            flint_printf("FAIL: aliasing\n\n");
            flint_printf("prec = %wd\n\n", prec);
            flint_printf("q = "); acb_printd(q, 30); flint_printf("\n\n");
            flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
            flint_printf("u = "); acb_printd(u, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(q);
        acb_clear(t);
        acb_clear(u);
        acb_clear(v);
    }

    TEST_FUNCTION_END(state);
}
