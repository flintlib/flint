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
#include "gr_special.h"

/* elementary and special functions, against arb/acb (the random rings
   in other tests exclude the Calcium fields, which can be very slow) */
static void
_test_functions(gr_ctx_t ctx, gr_ctx_t ref, flint_rand_t state)
{
    gr_method_unary_op ops[] = {
        (gr_method_unary_op) gr_exp, (gr_method_unary_op) gr_log,
        (gr_method_unary_op) gr_sin, (gr_method_unary_op) gr_cos,
        (gr_method_unary_op) gr_tan, (gr_method_unary_op) gr_cot,
        (gr_method_unary_op) gr_sinh, (gr_method_unary_op) gr_cosh,
        (gr_method_unary_op) gr_tanh, (gr_method_unary_op) gr_coth,
        (gr_method_unary_op) gr_asin, (gr_method_unary_op) gr_acos,
        (gr_method_unary_op) gr_atan, (gr_method_unary_op) gr_erf,
        (gr_method_unary_op) gr_erfc, (gr_method_unary_op) gr_erfi,
        (gr_method_unary_op) gr_gamma, (gr_method_unary_op) gr_arg,
        (gr_method_unary_op) gr_floor, (gr_method_unary_op) gr_ceil,
        (gr_method_unary_op) gr_trunc, (gr_method_unary_op) gr_nint,
    };
    gr_ptr tol;
    slong i, j;

    tol = gr_heap_init(ref);
    GR_MUST_SUCCEED(gr_one(tol, ref));
    GR_MUST_SUCCEED(gr_mul_2exp_si(tol, tol, -80, ref));

    for (i = 0; i < (slong) (sizeof(ops) / sizeof(ops[0])); i++)
        for (j = 0; j < 3; j++)
            gr_test_approx_unary_op(ctx, ops[i], ref, tol, state, 0);

    gr_heap_clear(tol, ref);
}

TEST_FUNCTION_START(gr_ca, state)
{
    gr_ctx_t RR, CC, QQbar_real, QQbar, ref;
    int flags = 0;

    gr_ctx_init_real_ca(RR);
    gr_test_ring(RR, 100, flags);
    gr_ctx_clear(RR);

    gr_ctx_init_complex_ca(CC);
    gr_test_ring(CC, 100, flags);
    gr_ctx_clear(CC);

    gr_ctx_init_real_algebraic_ca(QQbar_real);
    gr_test_ring(QQbar_real, 100, flags);
    gr_ctx_clear(QQbar_real);

    gr_ctx_init_complex_algebraic_ca(QQbar);
    gr_test_ring(QQbar, 100, flags);
    gr_ctx_clear(QQbar);

    gr_ctx_init_real_arb(ref, 128);
    gr_ctx_init_real_ca(RR);
    _test_functions(RR, ref, state);
    gr_ctx_clear(RR);
    gr_ctx_init_real_algebraic_ca(QQbar_real);
    _test_functions(QQbar_real, ref, state);
    gr_ctx_clear(QQbar_real);
    gr_ctx_clear(ref);

    gr_ctx_init_complex_acb(ref, 128);
    gr_ctx_init_complex_ca(CC);
    _test_functions(CC, ref, state);
    gr_ctx_clear(CC);
    gr_ctx_init_complex_algebraic_ca(QQbar);
    _test_functions(QQbar, ref, state);
    gr_ctx_clear(QQbar);
    gr_ctx_clear(ref);

    TEST_FUNCTION_END(state);
}
