/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ca_mat.h"

TEST_FUNCTION_START(ca_mat_pow_ui_binexp, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        ca_ctx_t ctx;
        ca_mat_t A, B, C, P, W, V;
        slong n;
        ulong exp, i;

        ca_ctx_init(ctx);

        n = n_randint(state, 5);
        exp = n_randint(state, 8);

        ca_mat_init(A, n, n, ctx);
        ca_mat_init(B, n, n, ctx);
        ca_mat_init(C, n, n, ctx);
        ca_mat_init(P, n + 1, n + 2, ctx);
        ca_mat_window_init(W, P, 1, 1, n + 1, n + 1, ctx);
        ca_mat_window_init(V, P, 1, 1, n + 1, n + 1, ctx);

        ca_mat_randtest_rational(A, state, 20, ctx);

        /* compare with repeated multiplication */
        ca_mat_one(C, ctx);
        for (i = 0; i < exp; i++)
            ca_mat_mul(C, C, A, ctx);

        ca_mat_pow_ui_binexp(B, A, exp, ctx);

        if (ca_mat_check_equal(B, C, ctx) != T_TRUE)
        {
            flint_printf("FAIL\n\n");
            flint_printf("exp = %wu\n", exp);
            flint_printf("A = "); ca_mat_print(A, ctx); flint_printf("\n");
            flint_printf("B = "); ca_mat_print(B, ctx); flint_printf("\n");
            flint_printf("C = "); ca_mat_print(C, ctx); flint_printf("\n");
            flint_abort();
        }

        /* the output may be a window; V is a second view of its entries */
        ca_mat_pow_ui_binexp(W, A, exp, ctx);

        if (ca_mat_check_equal(V, C, ctx) != T_TRUE)
        {
            flint_printf("FAIL (window output)\n\n");
            flint_printf("exp = %wu\n", exp);
            flint_printf("A = "); ca_mat_print(A, ctx); flint_printf("\n");
            flint_abort();
        }

        /* aliasing */
        ca_mat_pow_ui_binexp(A, A, exp, ctx);

        if (ca_mat_check_equal(A, C, ctx) != T_TRUE)
        {
            flint_printf("FAIL (aliasing)\n\n");
            flint_printf("exp = %wu\n", exp);
            flint_abort();
        }

        ca_mat_window_clear(W, ctx);
        ca_mat_window_clear(V, ctx);
        ca_mat_clear(P, ctx);
        ca_mat_clear(A, ctx);
        ca_mat_clear(B, ctx);
        ca_mat_clear(C, ctx);

        ca_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
