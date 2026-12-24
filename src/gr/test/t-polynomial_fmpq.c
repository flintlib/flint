/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr.h"

TEST_FUNCTION_START(gr_polynomial_fmpq, state)
{
    gr_ctx_t QQ, QQx;
    int flags = 0;

    gr_ctx_init_fmpq(QQ);
    QQ->size_limit = 100;
    gr_ctx_init_gr_poly(QQx, QQ);
    QQx->size_limit = 30;
    gr_test_ring(QQx, 1000, flags);
    gr_ctx_clear(QQx);

    /* a function whose name begins with the name of the generator */
    {
        gr_ptr f, g;

        gr_ctx_init_gr_poly(QQx, QQ);
        GR_MUST_SUCCEED(gr_ctx_set_gen_name(QQx, "i"));
        GR_TMP_INIT2(f, g, QQx);

        GR_MUST_SUCCEED(gr_set_str(f, "inv(2)*i + i^2", QQx));
        GR_MUST_SUCCEED(gr_gen(g, QQx));
        GR_MUST_SUCCEED(gr_div_ui(g, g, 2, QQx));
        GR_MUST_SUCCEED(gr_sub(f, f, g, QQx));
        GR_MUST_SUCCEED(gr_gen(g, QQx));
        GR_MUST_SUCCEED(gr_sqr(g, g, QQx));
        if (gr_equal(f, g, QQx) != T_TRUE)
        {
            flint_printf("FAIL: inv(2)*i + i^2 in QQ[i]\n");
            flint_abort();
        }

        /* (juxtaposition is still not a product) */
        if (gr_set_str(f, "ii", QQx) == GR_SUCCESS)
        {
            flint_printf("FAIL: ii in QQ[i]\n");
            flint_abort();
        }

        GR_TMP_CLEAR2(f, g, QQx);
        gr_ctx_clear(QQx);
    }

    gr_ctx_clear(QQ);

    TEST_FUNCTION_END(state);
}
