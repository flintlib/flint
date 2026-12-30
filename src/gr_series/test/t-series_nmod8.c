/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "gr.h"
#include "gr_series.h"

TEST_FUNCTION_START(gr_series_nmod8, state)
{
    gr_ctx_t ZZn, ZZnx;
    int flags = 0;
    slong i;

    for (i = 0; i < 5; i++)
    {
        gr_ctx_init_nmod8(ZZn, 1 + n_randtest(state) % 255);
        gr_series_ctx_init(ZZnx, ZZn, i);
        gr_test_ring(ZZnx, 100, flags);
        gr_ctx_clear(ZZnx);
        gr_ctx_clear(ZZn);
    }

    for (i = 0; i < 5; i++)
    {
        gr_ctx_init_nmod8(ZZn, 1 + n_randtest(state) % 255);
        gr_series_mod_ctx_init(ZZnx, ZZn, i);
        gr_test_ring(ZZnx, 100, flags);
        gr_ctx_clear(ZZnx);
        gr_ctx_clear(ZZn);
    }

    /* 0 / y is not unique when w y = 0 with w != 0 */
    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        gr_ptr x, y, w, t;
        ulong a, b;
        slong k, prec;
        int status;

        a = 2 + n_randint(state, 10);
        b = 2 + n_randint(state, 10);

        gr_ctx_init_nmod8(ZZn, a * b);
        prec = 1 + n_randint(state, 4);
        gr_series_ctx_init(ZZnx, ZZn, prec);
        GR_TMP_INIT4(x, y, w, t, ZZnx);

        /* an exact y = a (c_0 + c_1 u + ...) of degree < prec */
        GR_MUST_SUCCEED(gr_gen(t, ZZnx));
        for (k = n_randint(state, prec); k >= 0; k--)
        {
            GR_MUST_SUCCEED(gr_mul(y, y, t, ZZnx));
            GR_MUST_SUCCEED(gr_add_ui(y, y, n_randint(state, a * b), ZZnx));
        }
        GR_MUST_SUCCEED(gr_mul_ui(y, y, a, ZZnx));
        GR_MUST_SUCCEED(gr_set_ui(w, b, ZZnx));
        GR_MUST_SUCCEED(gr_mul(t, w, y, ZZnx));

        if (gr_is_zero(t, ZZnx) != T_TRUE)
        {
            flint_printf("FAIL: w y\n");
            flint_abort();
        }

        status = gr_div(t, x, y, ZZnx);

        if (status == GR_SUCCESS)
        {
            flint_printf("FAIL: 0 / y\n");
            flint_printf("y = %{gr}\nt = %{gr}\n", y, ZZnx, t, ZZnx);
            flint_abort();
        }

        GR_TMP_CLEAR4(x, y, w, t, ZZnx);
        gr_ctx_clear(ZZnx);
        gr_ctx_clear(ZZn);
    }

    TEST_FUNCTION_END(state);
}
