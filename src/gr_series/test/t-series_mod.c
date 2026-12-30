/*
    Copyright (C) 2024 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "gr.h"
#include "gr_poly.h"
#include "gr_series.h"

TEST_FUNCTION_START(gr_series_mod, state)
{
    gr_ctx_t R, Rx;
    int flags = 0;
    slong i;
    slong iter;

    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        for (i = 0; i < 4; i++)
        {
            gr_ctx_init_random(R, state);

            if (i == 0)
                gr_ctx_init_series_mod_gr_poly(Rx, R, i); /* compatibility */
            else
                gr_series_mod_ctx_init(Rx, R, i);

            /* hack: avoid collisions with parent ring generators */
            GR_MUST_SUCCEED(gr_ctx_set_gen_name(Rx, "u"));
            gr_test_ring(Rx, 10, flags);
            gr_ctx_clear(Rx);
            gr_ctx_clear(R);
        }
    }

    /* 0 / y is not unique when y is a zero divisor */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ptr x, y, q;
        ulong n, c;
        int status;

        n = 2 + n_randint(state, 30);
        c = n_randint(state, 30);

        gr_ctx_init_nmod(R, n);
        gr_series_mod_ctx_init(Rx, R, 1 + n_randint(state, 4));
        GR_TMP_INIT3(x, y, q, Rx);

        GR_MUST_SUCCEED(gr_randtest(y, state, Rx));
        GR_MUST_SUCCEED(gr_poly_set_coeff_ui(y, 0, c, R));

        status = gr_div(q, x, y, Rx);

        if ((status == GR_SUCCESS) != (n_gcd(c, n) == 1))
        {
            flint_printf("FAIL: 0 / y\n\n");
            gr_ctx_println(Rx);
            flint_printf("y = "); gr_println(y, Rx);
            flint_printf("status = %d\n", status);
            flint_abort();
        }

        GR_TMP_CLEAR3(x, y, q, Rx);
        gr_ctx_clear(Rx);
        gr_ctx_clear(R);
    }

    /* 0 / 0 = 0 in the zero ring */
    for (iter = 0; iter < 5; iter++)
    {
        gr_ptr x, q;

        gr_ctx_init_nmod(R, 1);
        gr_series_mod_ctx_init(Rx, R, iter);
        GR_TMP_INIT2(x, q, Rx);

        if (gr_div(q, x, x, Rx) != GR_SUCCESS || gr_inv(q, x, Rx) != GR_SUCCESS)
        {
            flint_printf("FAIL: zero ring\n");
            gr_ctx_println(Rx);
            flint_abort();
        }

        GR_TMP_CLEAR2(x, q, Rx);
        gr_ctx_clear(Rx);
        gr_ctx_clear(R);
    }

    TEST_FUNCTION_END(state);
}
