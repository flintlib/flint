/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "flint-mparam.h"   /* FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF */
#include "ulong_extras.h"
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
       rows; up to 16 rows may go to the product for few rows instead),
       on windows of larger matrices half of the time, and with aliasing */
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

        m = 1 + n_randint(state, n_randint(state, 2) ? 12 : 60);
        k = 1 + n_randint(state, n_randint(state, 4) ? 80 : 300);
        nc = 1 + n_randint(state, 80);
        switch (n_randint(state, 4))
        {
            case 0: m = k; break;
            case 1: nc = k; break;
            /* C = B with few rows, which must not go to the rows product */
            case 2: m = k = 5 + n_randint(state, 12); break;
            default: break;
        }
        o = win ? 1 + n_randint(state, 3) : 0;
        if (i % 8 == 0)
            flint_set_num_threads(n_randint(state, 2) ? 1 : 2);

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

        if (k == nc)
        {
            status |= gr_mat_mul(A, A, B, ZZn);
            if (status != GR_SUCCESS || gr_mat_equal(A, D, ZZn) != T_TRUE)
                TEST_FUNCTION_FAIL("mat_mul, C = A: n = %wu, m = %wd, k = %wd, "
                                   "windows = %d\n", n, m, k, win);
        }
        else if (k == m)
        {
            status |= gr_mat_mul(B, A, B, ZZn);
            if (status != GR_SUCCESS || gr_mat_equal(B, D, ZZn) != T_TRUE)
                TEST_FUNCTION_FAIL("mat_mul, C = B: n = %wu, m = %wd, nc = %wd, "
                                   "windows = %d\n", n, m, nc, win);
        }

        gr_mat_window_clear(A, ZZn);
        gr_mat_window_clear(B, ZZn);
        gr_mat_window_clear(C, ZZn);
        gr_mat_clear(PA, ZZn);
        gr_mat_clear(PB, ZZn);
        gr_mat_clear(PC, ZZn);
        gr_mat_clear(D, ZZn);
        gr_ctx_clear(ZZn);
    }

    flint_set_num_threads(1);

#if FLINT_BITS == 64
    /* Strassen on top of the SIMD kernel (one thread; no smaller dimension
       gets there), with C = A, checked on a random vector modulo a prime */
    {
        gr_mat_t A, B, x, Bx, ABx, Cx;
        slong d = FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF + n_randint(state, 4);
        int status = GR_SUCCESS;

        n = n_randprime(state, 24 + n_randint(state, 9), 1);
        gr_ctx_init_nmod32(ZZn, n);

        gr_mat_init(A, d, d, ZZn);
        gr_mat_init(B, d, d, ZZn);
        gr_mat_init(x, d, 1, ZZn);
        gr_mat_init(Bx, d, 1, ZZn);
        gr_mat_init(ABx, d, 1, ZZn);
        gr_mat_init(Cx, d, 1, ZZn);
        status |= gr_mat_randtest(A, state, ZZn);
        status |= gr_mat_randtest(B, state, ZZn);
        status |= gr_mat_randtest(x, state, ZZn);

        status |= gr_mat_mul_classical(Bx, B, x, ZZn);
        status |= gr_mat_mul_classical(ABx, A, Bx, ZZn);
        status |= gr_mat_mul(A, A, B, ZZn);
        status |= gr_mat_mul_classical(Cx, A, x, ZZn);

        if (status != GR_SUCCESS || gr_mat_equal(Cx, ABx, ZZn) != T_TRUE)
            TEST_FUNCTION_FAIL("mat_mul, C = A: n = %wu, d = %wd\n", n, d);

        gr_mat_clear(A, ZZn);
        gr_mat_clear(B, ZZn);
        gr_mat_clear(x, ZZn);
        gr_mat_clear(Bx, ZZn);
        gr_mat_clear(ABx, ZZn);
        gr_mat_clear(Cx, ZZn);
        gr_ctx_clear(ZZn);
    }
#endif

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
    gr_test_ring(ZZn, 2000, flags);
    gr_ctx_clear(ZZn);

    gr_ctx_init_nmod32(ZZn, UWORD(4294967295));
    gr_test_ring(ZZn, 2000, flags);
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
