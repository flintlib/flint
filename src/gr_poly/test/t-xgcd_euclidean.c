/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "arb.h"
#include "gr_poly.h"

TEST_FUNCTION_START(gr_poly_xgcd_euclidean, state)
{
    _gr_poly_test_xgcd((gr_method_poly_xgcd_op) _gr_poly_xgcd_euclidean,
        state,
        100 * flint_test_multiplier(),
        0,  /* default maxn */
        0,  /* only expected to succeed over fields */
        NULL /* test random contexts */
    );

    /* An undecidable zero test over RR must not make the cofactor S
       longer than lenB - 1. Here A = x^3 + r x + 1, B = x^2 with
       r = 1 +/- k/20; S has an extra sentinel entry. */
    {
        gr_ctx_t RR;
        gr_ptr A, B, G, S, T;
        slong k, lenG;

        gr_ctx_init_real_arb(RR, 64);
        A = gr_heap_init_vec(4, RR);
        B = gr_heap_init_vec(3, RR);
        G = gr_heap_init_vec(3, RR);
        S = gr_heap_init_vec(3, RR);
        T = gr_heap_init_vec(3, RR);

        for (k = 1; k < 20; k++)
        {
            arb_one((arb_ptr) A);
            arb_one((arb_ptr) A + 1);
            mag_set_d(arb_radref((arb_ptr) A + 1), k / 20.0);
            arb_one((arb_ptr) A + 3);
            arb_one((arb_ptr) B + 2);
            arb_set_si((arb_ptr) S + 2, 12345);

            GR_IGNORE(_gr_poly_xgcd_euclidean(&lenG, G, S, T, A, 4, B, 3, RR));

            if (!arb_equal_si((arb_ptr) S + 2, 12345))
            {
                flint_printf("FAIL: S overflow, k = %wd\n", k);
                flint_abort();
            }
        }

        gr_heap_clear_vec(A, 4, RR);
        gr_heap_clear_vec(B, 3, RR);
        gr_heap_clear_vec(G, 3, RR);
        gr_heap_clear_vec(S, 3, RR);
        gr_heap_clear_vec(T, 3, RR);
        gr_ctx_clear(RR);
    }

    TEST_FUNCTION_END(state);
}
