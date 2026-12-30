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

TEST_FUNCTION_START(gr_polynomial_nmod8, state)
{
    gr_ctx_t ZZn, ZZnx;
    slong iter;
    int flags = 0;

    for (iter = 0; iter < 50; iter++)
    {
        gr_ctx_init_nmod8(ZZn, 1 + n_randtest(state) % 255);

        gr_ctx_init_gr_poly(ZZnx, ZZn);
        ZZnx->size_limit = 30;
        gr_test_ring(ZZnx, 200, flags);
        gr_ctx_clear(ZZnx);

        gr_ctx_clear(ZZn);
    }

    /* Division in (Z/nZ)[x]: a quotient must be unique, and it must be
       found or reported as unknown when it exists. */
    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        gr_ptr x, y, w, xy, q;
        ulong a, b;
        int status;

        a = 1 + n_randint(state, 15);
        b = 1 + n_randint(state, 15);

        gr_ctx_init_nmod8(ZZn, a * b);
        gr_ctx_init_gr_poly(ZZnx, ZZn);
        GR_TMP_INIT5(x, y, w, xy, q, ZZnx);

        GR_MUST_SUCCEED(gr_randtest(x, state, ZZnx));
        GR_MUST_SUCCEED(gr_randtest(y, state, ZZnx));
        GR_MUST_SUCCEED(gr_randtest(q, state, ZZnx));
        if (n_randint(state, 2))
            GR_MUST_SUCCEED(gr_mul_ui(y, y, a, ZZnx));
        if (n_randint(state, 2))
            GR_MUST_SUCCEED(gr_add_ui(y, y, n_randint(state, a * b), ZZnx));

        /* x y / y exists: it is x if unique */
        GR_MUST_SUCCEED(gr_mul(xy, x, y, ZZnx));
        status = gr_div(q, xy, y, ZZnx);

        if ((status == GR_SUCCESS && gr_equal(q, x, ZZnx) == T_FALSE) ||
            (status == GR_DOMAIN && gr_is_zero(y, ZZnx) == T_FALSE &&
                gr_ctx_is_field(ZZn) == T_TRUE))
        {
            flint_printf("FAIL: x y / y\n");
            flint_printf("x = %{gr}\ny = %{gr}\nq = %{gr}\nstatus = %d\n", x, ZZnx, y, ZZnx, q, ZZnx, status);
            flint_abort();
        }

        /* if w y = 0 for some w != 0, then no quotient by y is unique */
        GR_MUST_SUCCEED(gr_set_ui(w, b, ZZnx));
        GR_MUST_SUCCEED(gr_mul(xy, w, y, ZZnx));

        if (gr_is_zero(xy, ZZnx) == T_TRUE && gr_is_zero(w, ZZnx) == T_FALSE)
        {
            if (n_randint(state, 2))
                GR_MUST_SUCCEED(gr_zero(x, ZZnx));
            else
                GR_MUST_SUCCEED(gr_mul(x, x, y, ZZnx));

            status = gr_div(q, x, y, ZZnx);

            if (status == GR_SUCCESS)
            {
                flint_printf("FAIL: division by a zero divisor\n");
                flint_printf("x = %{gr}\ny = %{gr}\nq = %{gr}\n", x, ZZnx, y, ZZnx, q, ZZnx);
                flint_abort();
            }
        }

        /* 0 / 0 = 0 in the zero ring */
        if (a * b == 1)
        {
            GR_MUST_SUCCEED(gr_zero(x, ZZnx));
            GR_MUST_SUCCEED(gr_zero(y, ZZnx));
            if (gr_div(q, x, y, ZZnx) != GR_SUCCESS ||
                gr_divexact(q, x, y, ZZnx) != GR_SUCCESS ||
                gr_pow_si(q, x, -1, ZZnx) != GR_SUCCESS)
            {
                flint_printf("FAIL: zero ring\n");
                flint_abort();
            }
        }

        GR_TMP_CLEAR5(x, y, w, xy, q, ZZnx);
        gr_ctx_clear(ZZnx);
        gr_ctx_clear(ZZn);
    }

    /* 3 / (3 + 2x) = 3 over Z/6Z although lc(3 + 2x) is not invertible */
    {
        gr_ptr x, y, q;

        gr_ctx_init_nmod8(ZZn, 6);
        gr_ctx_init_gr_poly(ZZnx, ZZn);
        GR_TMP_INIT3(x, y, q, ZZnx);

        GR_MUST_SUCCEED(gr_set_str(x, "3", ZZnx));
        GR_MUST_SUCCEED(gr_set_str(y, "3+2*x", ZZnx));

        if (gr_div(q, x, y, ZZnx) == GR_DOMAIN)
        {
            flint_printf("FAIL: 3 / (3 + 2x)\n");
            flint_abort();
        }

        GR_TMP_CLEAR3(x, y, q, ZZnx);
        gr_ctx_clear(ZZnx);
        gr_ctx_clear(ZZn);
    }

    TEST_FUNCTION_END(state);
}
