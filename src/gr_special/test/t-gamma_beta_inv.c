/*
    Copyright (C) 2026 David Gary

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "gr_special.h"

/* The inverse of P (which = 0), Q (1), I (2) or 1 - I (3) at p. */
static int
_test_inv(gr_ptr res, int which, gr_srcptr a, gr_srcptr b, gr_srcptr p, gr_ctx_t ctx)
{
    switch (which)
    {
        case 0:
            return gr_gamma_lower_inv(res, a, p, ctx);
        case 1:
            return gr_gamma_upper_inv(res, a, p, ctx);
        case 2:
            return gr_beta_lower_inv(res, a, b, p, ctx);
        default:
            return gr_beta_upper_inv(res, a, b, p, ctx);
    }
}

/* P, Q, I or 1 - I at t. */
static int
_test_fun(gr_ptr res, int which, gr_srcptr a, gr_srcptr b, gr_srcptr t, gr_ctx_t ctx)
{
    int status;

    switch (which)
    {
        case 0:
            return gr_gamma_lower(res, a, t, 1, ctx);
        case 1:
            return gr_gamma_upper(res, a, t, 1, ctx);
        case 2:
            return gr_beta_lower(res, a, b, t, 1, ctx);
        default:
            status = gr_beta_lower(res, a, b, t, 1, ctx);
            status |= gr_neg(res, res, ctx);
            status |= gr_add_ui(res, res, 1, ctx);
            return status;
    }
}

TEST_FUNCTION_START(gr_special_gamma_beta_inv, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t ctx;
        gr_ptr a, b, p, t, u, ft, x;
        int which, is_complex, k, status = GR_SUCCESS;

        is_complex = n_randint(state, 2);

        if (is_complex)
            gr_ctx_init_complex_acb(ctx, 2 + n_randint(state, 200));
        else
            gr_ctx_init_real_arb(ctx, 2 + n_randint(state, 200));

        GR_TMP_INIT3(a, b, p, ctx);
        GR_TMP_INIT3(t, u, ft, ctx);

        /* a, b in [1/10, 10] and p in [0, 1] */
        status |= gr_set_ui(a, 1 + n_randint(state, 100), ctx);
        status |= gr_div_ui(a, a, 10, ctx);
        status |= gr_set_ui(b, 1 + n_randint(state, 100), ctx);
        status |= gr_div_ui(b, b, 10, ctx);
        status |= gr_set_ui(p, n_randint(state, 101), ctx);
        status |= gr_div_ui(p, p, 100, ctx);

        which = n_randint(state, 4);

        status |= _test_inv(t, which, a, b, p, ctx);
        status |= _test_fun(ft, which, a, b, t, ctx);

        /* aliasing */
        status |= gr_set(u, p, ctx);
        status |= _test_inv(u, which, a, b, u, ctx);

        if (status == GR_SUCCESS &&
            (gr_equal(ft, p, ctx) == T_FALSE || gr_equal(u, t, ctx) == T_FALSE))
        {
            flint_printf("FAIL\n");
            flint_printf("which = %d\n", which);
            flint_printf("a = "); gr_println(a, ctx);
            flint_printf("b = "); gr_println(b, ctx);
            flint_printf("p = "); gr_println(p, ctx);
            flint_printf("t = "); gr_println(t, ctx);
            flint_printf("u = "); gr_println(u, ctx);
            flint_printf("ft = "); gr_println(ft, ctx);
            flint_abort();
        }

        /* A non-real argument gives GR_UNABLE. */
        if (is_complex)
        {
            k = n_randint(state, which < 2 ? 2 : 3);
            x = (k == 0) ? a : (k == 1) ? p : b;

            status = gr_i(u, ctx);
            status |= gr_add(x, x, u, ctx);

            if (status == GR_SUCCESS && _test_inv(t, which, a, b, p, ctx) != GR_UNABLE)
            {
                flint_printf("FAIL (non-real argument)\n");
                flint_printf("which = %d\n", which);
                flint_printf("a = "); gr_println(a, ctx);
                flint_printf("b = "); gr_println(b, ctx);
                flint_printf("p = "); gr_println(p, ctx);
                flint_printf("t = "); gr_println(t, ctx);
                flint_abort();
            }
        }

        GR_TMP_CLEAR3(a, b, p, ctx);
        GR_TMP_CLEAR3(t, u, ft, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
