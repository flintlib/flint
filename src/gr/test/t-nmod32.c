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
#include "gr_mat.h"

TEST_FUNCTION_START(gr_nmod32, state)
{
    gr_ctx_t ZZn;
    int flags = GR_TEST_ALWAYS_ABLE;
    ulong n;
    int i;

    /* matrix products against the classical code, in particular the
       shapes that the SIMD kernel takes (k and n not small, any number of
       rows), on windows of larger matrices half of the time */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        gr_mat_t A, B, C, D, PA, PB, PC;
        slong m, k, nc, o;
        int win = n_randint(state, 2);
        int status = GR_SUCCESS;

        n = (unsigned int) n_randtest(state);
        /* the largest modulus of the rows product on uint32 entries */
        if (n_randint(state, 8) == 0)
            n = UWORD(1) << 31;
        if (n == 0)
            n = 1;
        gr_ctx_init_nmod32(ZZn, n);

        m = 1 + n_randint(state, 12);
        k = 1 + n_randint(state, n_randint(state, 4) ? 80 : 300);
        nc = 1 + n_randint(state, 80);
        o = win ? 1 + n_randint(state, 3) : 0;

        gr_mat_init(PA, m + o, k + o, ZZn);
        gr_mat_init(PB, k + o, nc + o, ZZn);
        gr_mat_init(PC, m + o, nc + o, ZZn);
        gr_mat_init(D, m, nc, ZZn);
        status |= gr_mat_randtest(PA, state, ZZn);
        status |= gr_mat_randtest(PB, state, ZZn);
        status |= gr_mat_randtest(PC, state, ZZn);

        gr_mat_window_init(A, PA, o, 0, o + m, k, ZZn);
        gr_mat_window_init(B, PB, 0, o, k, o + nc, ZZn);
        gr_mat_window_init(C, PC, o, o, o + m, o + nc, ZZn);

        status |= gr_mat_mul(C, A, B, ZZn);
        status |= gr_mat_mul_classical(D, A, B, ZZn);

        if (status != GR_SUCCESS || gr_mat_equal(C, D, ZZn) != T_TRUE)
            TEST_FUNCTION_FAIL("mat_mul: n = %wu, m = %wd, k = %wd, nc = %wd, "
                               "windows = %d\n", n, m, k, nc, win);

        gr_mat_window_clear(A, ZZn);
        gr_mat_window_clear(B, ZZn);
        gr_mat_window_clear(C, ZZn);
        gr_mat_clear(PA, ZZn);
        gr_mat_clear(PB, ZZn);
        gr_mat_clear(PC, ZZn);
        gr_mat_clear(D, ZZn);
        gr_ctx_clear(ZZn);
    }

    for (i = 0; i < 100; i++)
    {
        n = (unsigned int) n_randtest(state);
        if (n == 0)
            n = 1;
        gr_ctx_init_nmod32(ZZn, n);
        gr_test_ring(ZZn, 100, flags);
        gr_ctx_clear(ZZn);
    }

    gr_ctx_init_nmod32(ZZn, UWORD(4294967291));
    gr_test_ring(ZZn, 10000, flags);
    gr_ctx_clear(ZZn);

    gr_ctx_init_nmod32(ZZn, UWORD(4294967295));
    gr_test_ring(ZZn, 10000, flags);
    gr_ctx_clear(ZZn);

    /* field flag */
    gr_ctx_init_nmod32(ZZn, UWORD(4294967291));
    if (gr_ctx_is_field(ZZn) != T_TRUE)
        TEST_FUNCTION_FAIL("is_field (prime)\n");
    gr_ctx_clear(ZZn);

    gr_ctx_init_nmod32(ZZn, UWORD(4294967295));
    if (gr_ctx_is_field(ZZn) != T_FALSE)
        TEST_FUNCTION_FAIL("is_field (composite)\n");
    gr_ctx_clear(ZZn);

    gr_ctx_init_nmod32(ZZn, 101);
    if (gr_ctx_set_is_field(ZZn, T_FALSE) != GR_SUCCESS || gr_ctx_is_field(ZZn) != T_FALSE)
        TEST_FUNCTION_FAIL("set_is_field (T_FALSE)\n");
    if (gr_ctx_set_is_field(ZZn, T_TRUE) != GR_SUCCESS || gr_ctx_is_field(ZZn) != T_TRUE)
        TEST_FUNCTION_FAIL("set_is_field (T_TRUE)\n");
    gr_ctx_clear(ZZn);

    TEST_FUNCTION_END(state);
}
