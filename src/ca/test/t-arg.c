/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ca.h"

TEST_FUNCTION_START(ca_arg, state)
{
    slong iter;

    /* check numerical evaluation */
    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        ca_ctx_t ctx;
        ca_t x, y;
        acb_t ax, ay, argax;
        slong prec;

        ca_ctx_init(ctx);
        ca_init(x, ctx);
        ca_init(y, ctx);
        acb_init(ax);
        acb_init(ay);
        acb_init(argax);

        prec = 10 + n_randint(state, 100);

        if (n_randint(state, 3) == 0)
        {
            /* rational numbers, of both signs */
            ca_set_si(x, (slong) n_randint(state, 21) - 10, ctx);
            ca_div_ui(x, x, 1 + n_randint(state, 5), ctx);
        }
        else
        {
            ca_randtest(x, state, 5, 5, ctx);
            if (n_randint(state, 2))
                ca_exp(x, x, ctx);
        }

        ca_arg(y, x, ctx);

        ca_get_acb(ax, x, prec, ctx);
        ca_get_acb(ay, y, prec, ctx);
        acb_arg(acb_realref(argax), ax, prec);
        arb_zero(acb_imagref(argax));

        if (!acb_overlaps(argax, ay))
        {
            flint_printf("FAIL (overlap)\n\n");
            flint_printf("x = "); ca_print(x, ctx); flint_printf("\n\n");
            flint_printf("y = "); ca_print(y, ctx); flint_printf("\n\n");
            flint_printf("ax = "); acb_printn(ax, 30, ARB_STR_NO_RADIUS); flint_printf("\n\n");
            flint_printf("ay = "); acb_printn(ay, 30, ARB_STR_NO_RADIUS); flint_printf("\n\n");
            flint_printf("argax = "); acb_printn(argax, 30, ARB_STR_NO_RADIUS); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(ax);
        acb_clear(ay);
        acb_clear(argax);
        ca_clear(x, ctx);
        ca_clear(y, ctx);
        ca_ctx_clear(ctx);
    }

    /* the argument of a negative rational number is pi, not -pi */
    {
        ca_ctx_t ctx;
        ca_t x, y, pi;

        ca_ctx_init(ctx);
        ca_init(x, ctx);
        ca_init(y, ctx);
        ca_init(pi, ctx);

        ca_pi(pi, ctx);

        ca_set_si(x, -4, ctx);
        ca_div_ui(x, x, 3, ctx);
        ca_arg(y, x, ctx);
        if (ca_check_equal(y, pi, ctx) != T_TRUE)
        {
            flint_printf("FAIL: arg(-4/3)\n\n");
            flint_printf("y = "); ca_print(y, ctx); flint_printf("\n\n");
            flint_abort();
        }

        ca_set_si(x, 5, ctx);
        ca_arg(y, x, ctx);
        if (ca_check_is_zero(y, ctx) != T_TRUE)
        {
            flint_printf("FAIL: arg(5)\n\n");
            flint_abort();
        }

        ca_zero(x, ctx);
        ca_arg(y, x, ctx);
        if (ca_check_is_zero(y, ctx) != T_TRUE)
        {
            flint_printf("FAIL: arg(0)\n\n");
            flint_abort();
        }

        ca_clear(x, ctx);
        ca_clear(y, ctx);
        ca_clear(pi, ctx);
        ca_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
