/*
    Copyright (C) 2026 Maël Hostettler
    Developed using Claude Opus 5 and Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "t-helpers.h"

TEST_GR_FUNCTION_START(gr_ec_point, state, count_success, count_domain, count_unable)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t R;
        gr_ec_ctx_t E;
        gr_ec_point_t P, Q, S, A, B, N;
        gr_ptr x, y;
        int status;

        gr_ec_test_ring(R, state);

        if (gr_ec_test_curve(E, R, state) != GR_SUCCESS)
        {
            gr_ctx_clear(R);
            continue;
        }

        gr_ec_point_init(P, E);
        gr_ec_point_init(Q, E);
        gr_ec_point_init(S, E);
        gr_ec_point_init(A, E);
        gr_ec_point_init(B, E);
        gr_ec_point_init(N, E);
        GR_TMP_INIT2(x, y, R);

        /* a freshly initialized point is the identity */
        GR_EC_TEST(gr_ec_point_is_zero(P, E) == T_TRUE, E);
        GR_EC_TEST(gr_ec_point_is_on_curve(P, E) == T_TRUE, E);
        GR_EC_TEST(gr_ec_point_equal(P, P, E) == T_TRUE, E);
        GR_EC_TEST(gr_ec_point_get_affine(x, y, P, E) == GR_DOMAIN, E);

        status = gr_ec_point_randtest(P, state, E);
        status |= gr_ec_point_randtest(Q, state, E);

        if (status != GR_SUCCESS)
        {
            if (status & GR_UNABLE)
                count_unable++;
            else
                count_domain++;

            goto cleanup;
        }

        count_success++;

        GR_EC_TEST(gr_ec_point_is_on_curve(P, E) != T_FALSE, E);
        GR_EC_TEST(gr_ec_point_is_on_curve(Q, E) != T_FALSE, E);

        GR_EC_TEST(gr_ec_point_set(A, P, E) == GR_SUCCESS, E);
        GR_EC_TEST(gr_ec_point_equal(A, P, E) == T_TRUE, E);

        GR_EC_TEST(gr_ec_point_set(B, Q, E) == GR_SUCCESS, E);
        gr_ec_point_swap(A, B, E);
        GR_EC_TEST(gr_ec_point_equal(A, Q, E) == T_TRUE, E);
        GR_EC_TEST(gr_ec_point_equal(B, P, E) == T_TRUE, E);

        /* normalizing preserves the point and leaves Z = 1 */
        if (gr_ec_point_normalize(N, P, E) == GR_SUCCESS)
        {
            GR_EC_TEST(gr_ec_point_equal(N, P, E) != T_FALSE, E);
            GR_EC_TEST(gr_ec_point_is_on_curve(N, E) != T_FALSE, E);

            if (gr_ec_point_is_zero(N, E) == T_FALSE)
                GR_EC_TEST(gr_ec_point_is_normalized(N, E) != T_FALSE, E);

            /* and normalizing again changes nothing */
            if (gr_ec_point_normalize(A, N, E) == GR_SUCCESS)
                GR_EC_TEST(gr_ec_point_equal(A, N, E) == T_TRUE, E);
        }

        /* affine coordinates round trip */
        if (gr_ec_point_get_affine(x, y, P, E) == GR_SUCCESS)
        {
            GR_EC_TEST(gr_ec_point_set_affine(A, x, y, E) == GR_SUCCESS, E);
            GR_EC_TEST(gr_ec_point_equal(A, P, E) == T_TRUE, E);
            GR_EC_TEST(gr_ec_point_is_normalized(A, E) != T_FALSE, E);
        }

        /* the raw triple round trips */
        if (gr_ec_point_is_zero(P, E) == T_FALSE)
        {
            status = gr_ec_point_set_xyz(A,
                        GR_EC_POINT_X(P, E),
                        GR_EC_POINT_Y(P, E),
                        GR_EC_POINT_Z(P, E), E);

            if (status == GR_SUCCESS)
                GR_EC_TEST(gr_ec_point_equal(A, P, E) == T_TRUE, E);
        }

        /*
            The identity is not one triple but all of (t^2 : t^3 : 0);
            they must compare equal to the canonical (0 : 0 : 0) that
            gr_ec_point_zero writes, lie on the curve, and be absorbed
            by the group law.
        */
        if (gr_randtest(x, state, R) == GR_SUCCESS)
        {
            int ok = GR_SUCCESS;

            ok |= gr_sqr(y, x, R);              /* t^2 */
            ok |= gr_mul(x, y, x, R);           /* t^3 */

            if (ok == GR_SUCCESS)
            {
                GR_EC_TEST(gr_zero(GR_EC_POINT_Z(A, E), R) == GR_SUCCESS, E);
                GR_EC_TEST(gr_set(GR_EC_POINT_X(A, E), y, R) == GR_SUCCESS, E);
                GR_EC_TEST(gr_set(GR_EC_POINT_Y(A, E), x, R) == GR_SUCCESS, E);

                GR_EC_TEST(gr_ec_point_zero(B, E) == GR_SUCCESS, E);
                GR_EC_TEST(gr_ec_point_is_zero(A, E) == T_TRUE, E);
                GR_EC_TEST(gr_ec_point_equal(A, B, E) == T_TRUE, E);
                GR_EC_TEST(gr_ec_point_is_on_curve(A, E) != T_FALSE, E);

                if (gr_ec_point_add(S, P, A, E) == GR_SUCCESS)
                    GR_EC_TEST(gr_ec_point_equal(S, P, E) != T_FALSE, E);

                if (gr_ec_point_add(S, A, P, E) == GR_SUCCESS)
                    GR_EC_TEST(gr_ec_point_equal(S, P, E) != T_FALSE, E);

                if (gr_ec_point_dbl(S, A, E) == GR_SUCCESS)
                    GR_EC_TEST(gr_ec_point_is_zero(S, E) != T_FALSE, E);
            }
        }

        /* P + O = P */
        GR_EC_TEST(gr_ec_point_zero(A, E) == GR_SUCCESS, E);

        if (gr_ec_point_add(B, P, A, E) == GR_SUCCESS)
            GR_EC_TEST(gr_ec_point_equal(B, P, E) != T_FALSE, E);

        /* P - P = O, -(-P) = P */
        if (gr_ec_point_neg(A, P, E) == GR_SUCCESS)
        {
            GR_EC_TEST(gr_ec_point_is_on_curve(A, E) != T_FALSE, E);

            if (gr_ec_point_add(B, P, A, E) == GR_SUCCESS)
                GR_EC_TEST(gr_ec_point_is_zero(B, E) != T_FALSE, E);

            if (gr_ec_point_neg(B, A, E) == GR_SUCCESS)
                GR_EC_TEST(gr_ec_point_equal(B, P, E) != T_FALSE, E);
        }

        /* P + P = 2P */
        if (gr_ec_point_add(A, P, P, E) == GR_SUCCESS
                && gr_ec_point_dbl(B, P, E) == GR_SUCCESS)
        {
            GR_EC_TEST(gr_ec_point_equal(A, B, E) != T_FALSE, E);
            GR_EC_TEST(gr_ec_point_is_on_curve(B, E) != T_FALSE, E);
        }

        /* commutativity and associativity */
        if (gr_ec_point_add(A, P, Q, E) == GR_SUCCESS
                && gr_ec_point_add(B, Q, P, E) == GR_SUCCESS)
        {
            GR_EC_TEST(gr_ec_point_equal(A, B, E) != T_FALSE, E);
            GR_EC_TEST(gr_ec_point_is_on_curve(A, E) != T_FALSE, E);
        }

        if (gr_ec_point_add(S, P, Q, E) == GR_SUCCESS
                && gr_ec_point_add(A, S, Q, E) == GR_SUCCESS
                && gr_ec_point_dbl(S, Q, E) == GR_SUCCESS
                && gr_ec_point_add(B, P, S, E) == GR_SUCCESS)
            GR_EC_TEST(gr_ec_point_equal(A, B, E) != T_FALSE, E);

        /* P - Q = P + (-Q) */
        if (gr_ec_point_sub(A, P, Q, E) == GR_SUCCESS
                && gr_ec_point_neg(S, Q, E) == GR_SUCCESS
                && gr_ec_point_add(B, P, S, E) == GR_SUCCESS)
            GR_EC_TEST(gr_ec_point_equal(A, B, E) != T_FALSE, E);

        /* the mixed addition of the ladder agrees with the general one */
        if (gr_ec_ctx_coords(E) == GR_EC_JACOBIAN
                && gr_ec_point_is_zero(P, E) == T_FALSE
                && gr_ec_point_normalize(N, Q, E) == GR_SUCCESS
                && gr_ec_point_is_zero(N, E) == T_FALSE)
        {
            gr_ptr t;

            GR_TMP_INIT_VEC(t, GR_EC_SCRATCH, R);

            if (gr_ec_point_add(A, P, Q, E) == GR_SUCCESS
                    && _gr_ec_jac_madd_ws(B, P, N, t, E) == GR_SUCCESS)
                GR_EC_TEST(gr_ec_point_equal(A, B, E) != T_FALSE, E);

            GR_TMP_CLEAR_VEC(t, GR_EC_SCRATCH, R);
        }

        /* aliasing */
        if (gr_ec_point_add(A, P, Q, E) == GR_SUCCESS)
        {
            GR_EC_TEST(gr_ec_point_set(B, P, E) == GR_SUCCESS, E);
            GR_EC_TEST(gr_ec_point_add(B, B, Q, E) == GR_SUCCESS, E);
            GR_EC_TEST(gr_ec_point_equal(A, B, E) != T_FALSE, E);

            GR_EC_TEST(gr_ec_point_set(B, Q, E) == GR_SUCCESS, E);
            GR_EC_TEST(gr_ec_point_add(B, P, B, E) == GR_SUCCESS, E);
            GR_EC_TEST(gr_ec_point_equal(A, B, E) != T_FALSE, E);
        }

        if (gr_ec_point_dbl(A, P, E) == GR_SUCCESS)
        {
            GR_EC_TEST(gr_ec_point_set(B, P, E) == GR_SUCCESS, E);
            GR_EC_TEST(gr_ec_point_dbl(B, B, E) == GR_SUCCESS, E);
            GR_EC_TEST(gr_ec_point_equal(A, B, E) != T_FALSE, E);
        }

cleanup:
        GR_TMP_CLEAR2(x, y, R);
        gr_ec_point_clear(P, E);
        gr_ec_point_clear(Q, E);
        gr_ec_point_clear(S, E);
        gr_ec_point_clear(A, E);
        gr_ec_point_clear(B, E);
        gr_ec_point_clear(N, E);
        gr_ec_ctx_clear(E);
        gr_ctx_clear(R);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}
