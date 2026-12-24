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
#include "fmpz.h"
#include "t-helpers.h"

/*
    The group law is written four times over: once in Jacobian and once in
    affine coordinates, and in each of those once for the short Weierstrass
    equation and once for the general one. They all have to agree.

    The model is normally derived from the coefficients, so a curve with
    a1 = a2 = a3 = 0 never takes the general path. The test reaches into
    the context to force it, which is exactly the comparison wanted: the
    same curve, the same points, the other set of formulas.
*/

static int
op_all(gr_ec_point_t sum, gr_ec_point_t diff, gr_ec_point_t dbl,
        gr_ec_point_t mul, const gr_ec_point_t P, const gr_ec_point_t Q,
        const fmpz_t k, gr_ec_ctx_t E)
{
    int status = GR_SUCCESS;

    status |= gr_ec_point_add(sum, P, Q, E);
    status |= gr_ec_point_sub(diff, P, Q, E);
    status |= gr_ec_point_dbl(dbl, P, E);
    status |= gr_ec_point_mul_fmpz(mul, P, k, E);

    return status;
}

TEST_GR_FUNCTION_START(gr_ec_coords, state, count_success, count_domain, count_unable)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t R;
        gr_ec_ctx_t E;
        gr_ec_point_t P, Q;
        gr_ec_point_t s1, d1, b1, m1;
        gr_ec_point_t s2, d2, b2, m2;
        fmpz_t k;
        gr_ec_model_t model;
        int status, status2;

        gr_ec_test_ring(R, state);

        if (gr_ec_test_curve(E, R, state) != GR_SUCCESS)
        {
            gr_ctx_clear(R);
            continue;
        }

        gr_ec_point_init(P, E);
        gr_ec_point_init(Q, E);
        gr_ec_point_init(s1, E);
        gr_ec_point_init(d1, E);
        gr_ec_point_init(b1, E);
        gr_ec_point_init(m1, E);
        gr_ec_point_init(s2, E);
        gr_ec_point_init(d2, E);
        gr_ec_point_init(b2, E);
        gr_ec_point_init(m2, E);
        fmpz_init(k);

        fmpz_randbits(k, state, gr_ec_test_scalar_bits(R));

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

        /* Jacobian against affine */
        gr_ec_ctx_set_coords(E, GR_EC_JACOBIAN);
        status = op_all(s1, d1, b1, m1, P, Q, k, E);

        gr_ec_ctx_set_coords(E, GR_EC_AFFINE);
        status2 = op_all(s2, d2, b2, m2, P, Q, k, E);

        if (status == GR_SUCCESS && status2 == GR_SUCCESS)
        {
            GR_EC_TEST(gr_ec_point_equal(s1, s2, E) != T_FALSE, E);
            GR_EC_TEST(gr_ec_point_equal(d1, d2, E) != T_FALSE, E);
            GR_EC_TEST(gr_ec_point_equal(b1, b2, E) != T_FALSE, E);
            GR_EC_TEST(gr_ec_point_equal(m1, m2, E) != T_FALSE, E);

            /* the affine law leaves its results normalized */
            if (gr_ec_point_is_zero(s2, E) == T_FALSE)
                GR_EC_TEST(gr_ec_point_is_normalized(s2, E) != T_FALSE, E);
            if (gr_ec_point_is_zero(b2, E) == T_FALSE)
                GR_EC_TEST(gr_ec_point_is_normalized(b2, E) != T_FALSE, E);
        }

        gr_ec_ctx_set_coords(E, GR_EC_JACOBIAN);

        /* the short Weierstrass formulas against the general ones */
        model = gr_ec_ctx_model(E);

        if (model == GR_EC_SHORT_WEIERSTRASS)
        {
            status = op_all(s1, d1, b1, m1, P, Q, k, E);

            GR_EC_CTX(E)->model = GR_EC_LONG_WEIERSTRASS;
            status2 = op_all(s2, d2, b2, m2, P, Q, k, E);
            GR_EC_CTX(E)->model = model;

            if (status == GR_SUCCESS && status2 == GR_SUCCESS)
            {
                GR_EC_TEST(gr_ec_point_equal(s1, s2, E) != T_FALSE, E);
                GR_EC_TEST(gr_ec_point_equal(d1, d2, E) != T_FALSE, E);
                GR_EC_TEST(gr_ec_point_equal(b1, b2, E) != T_FALSE, E);
                GR_EC_TEST(gr_ec_point_equal(m1, m2, E) != T_FALSE, E);
            }
        }

cleanup:
        fmpz_clear(k);
        gr_ec_point_clear(P, E);
        gr_ec_point_clear(Q, E);
        gr_ec_point_clear(s1, E);
        gr_ec_point_clear(d1, E);
        gr_ec_point_clear(b1, E);
        gr_ec_point_clear(m1, E);
        gr_ec_point_clear(s2, E);
        gr_ec_point_clear(d2, E);
        gr_ec_point_clear(b2, E);
        gr_ec_point_clear(m2, E);
        gr_ec_ctx_clear(E);
        gr_ctx_clear(R);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}
