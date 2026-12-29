/*
    Copyright (C) 2026 Jay Christie

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr_vec.h"
#include "gr_mat.h"

TEST_FUNCTION_START(gr_mat_reduce_row, state)
{
    slong iter;

    /* Reducing the rows one at a time gives a matrix with the same row
       space, with one pivot equal to 1 for each unit of the rank. */
    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t ctx;
        gr_mat_t A, B, C;
        slong * P, * L;
        slong m, n, i, j, col, pivots, rankA, rankC;
        int status = GR_SUCCESS;

        gr_ctx_init_random(ctx, state);

        if (gr_ctx_is_finite(ctx) == T_TRUE || gr_ctx_has_real_prec(ctx) == T_TRUE)
        {
            m = n_randint(state, 10);
            n = n_randint(state, 10);
        }
        else
        {
            m = n_randint(state, 5);
            n = n_randint(state, 5);
        }

        gr_mat_init(A, m, n, ctx);
        gr_mat_init(B, m, n, ctx);
        gr_mat_init(C, 2 * m, n, ctx);
        P = flint_malloc(sizeof(slong) * (n + 1));
        L = flint_malloc(sizeof(slong) * (m + 1));

        status |= gr_mat_randtest(A, state, ctx);

        /* a repeated row reduces to zero */
        if (m >= 2 && n_randint(state, 2))
            status |= _gr_vec_set(gr_mat_entry_ptr(A, m - 1, 0, ctx),
                gr_mat_entry_srcptr(A, n_randint(state, m - 1), 0, ctx), n, ctx);

        /* zeros on the right, with nondecreasing row lengths */
        for (i = 0; i < m; i++)
        {
            slong prev = (i == 0) ? 0 : L[i - 1];

            L[i] = n;
            if (n_randint(state, 2))
                L[i] = prev + n_randint(state, n - prev + 1);

            for (j = L[i]; j < n; j++)
                status |= gr_zero(gr_mat_entry_ptr(A, i, j, ctx), ctx);
        }

        for (i = 0; i < n; i++)
            P[i] = -1;

        status |= gr_mat_set(B, A, ctx);

        pivots = 0;
        for (i = 0; i < m && status == GR_SUCCESS; i++)
        {
            status |= gr_mat_reduce_row(&col, B, P, L, i, ctx);

            if (status == GR_SUCCESS && col != -1)
            {
                pivots++;

                if (P[col] != i || gr_is_one(gr_mat_entry_srcptr(B, i, col, ctx), ctx) == T_FALSE)
                    status = GR_TEST_FAIL;
            }

            for (j = 0; j < n && status == GR_SUCCESS; j++)
                if ((col == -1 || j < col || j >= L[i])
                    && gr_is_zero(gr_mat_entry_srcptr(B, i, j, ctx), ctx) == T_FALSE)
                    status = GR_TEST_FAIL;
        }

        if (status == GR_SUCCESS && gr_ctx_is_field(ctx) == T_TRUE)
        {
            status |= gr_mat_concat_vertical(C, A, B, ctx);
            status |= gr_mat_rank(&rankA, A, ctx);
            status |= gr_mat_rank(&rankC, C, ctx);

            if (status == GR_SUCCESS && (rankA != pivots || rankC != pivots))
                status = GR_TEST_FAIL;
        }

        if (status == GR_TEST_FAIL)
        {
            flint_printf("FAIL\n");
            gr_ctx_println(ctx);
            flint_printf("A = "); gr_mat_print(A, ctx); flint_printf("\n");
            flint_printf("B = "); gr_mat_print(B, ctx); flint_printf("\n");
            flint_abort();
        }

        flint_free(P);
        flint_free(L);
        gr_mat_clear(A, ctx);
        gr_mat_clear(B, ctx);
        gr_mat_clear(C, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
