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
#include "ulong_extras.h"
#include "fmpz.h"
#include "t-helpers.h"

/*
    What the group law promises over Z/NZ with N composite, which is what
    a primality prover or the elliptic curve factoring method relies on:

    run the formulas, and if the Z coordinate of the result is a unit
    then, modulo every prime p dividing N, no exceptional case was taken
    and the result reduces to the true multiple over F_p. A Z that is
    neither zero nor a unit exhibits a factor of N.

    The test builds a curve over Z/pq, multiplies a point there, and
    compares the reduction of the answer with the answer computed over
    F_p and over F_q directly.
*/

/* y^2 = x^3 + a x + b over Z/nZ, with b chosen so that (x, y) is on it */
static int
build(gr_ctx_t R, gr_ec_ctx_t E, gr_ec_point_t P, const fmpz_t n,
        const fmpz_t a, const fmpz_t x, const fmpz_t y)
{
    gr_ptr g4, g6, gx, gy;
    int ok = 0;

    gr_ctx_init_fmpz_mod(R, n);

    GR_TMP_INIT4(g4, g6, gx, gy, R);

    if (gr_set_fmpz(g4, a, R) == GR_SUCCESS
            && gr_set_fmpz(gx, x, R) == GR_SUCCESS
            && gr_set_fmpz(gy, y, R) == GR_SUCCESS)
    {
        int st = GR_SUCCESS;
        gr_ptr t = g6;

        /* b = y^2 - x^3 - a x */
        st |= gr_sqr(t, gy, R);
        st |= gr_sqr(gy, gx, R);
        st |= gr_mul(gy, gy, gx, R);
        st |= gr_sub(t, t, gy, R);
        st |= gr_mul(gy, g4, gx, R);
        st |= gr_sub(g6, t, gy, R);

        if (st == GR_SUCCESS
                && gr_ec_ctx_init_short_weierstrass(E, R, g4, g6) == GR_SUCCESS)
            ok = 1;
    }

    GR_TMP_CLEAR4(g4, g6, gx, gy, R);

    if (ok)
    {
        gr_ec_point_init(P, E);

        if (gr_set_fmpz(GR_EC_POINT_X(P, E), x, R) != GR_SUCCESS
                || gr_set_fmpz(GR_EC_POINT_Y(P, E), y, R) != GR_SUCCESS
                || gr_one(GR_EC_POINT_Z(P, E), R) != GR_SUCCESS)
        {
            gr_ec_point_clear(P, E);
            gr_ec_ctx_clear(E);
            ok = 0;
        }
    }

    return ok;
}

/* the affine coordinates of k P over F_p, or 0 if it is the identity */
static int
mul_mod_p(fmpz_t rx, fmpz_t ry, int * is_zero, const fmpz_t p, const fmpz_t a,
        const fmpz_t x, const fmpz_t y, const fmpz_t k)
{
    gr_ctx_t R;
    gr_ec_ctx_t E;
    gr_ec_point_t P, Q;
    int ok = 0;

    if (!build(R, E, P, p, a, x, y))
    {
        gr_ctx_clear(R);
        return 0;
    }

    gr_ec_point_init(Q, E);

    if (gr_ec_point_mul_fmpz(Q, P, k, E) == GR_SUCCESS)
    {
        *is_zero = (gr_ec_point_is_zero(Q, E) == T_TRUE);

        if (*is_zero)
            ok = 1;
        else
        {
            gr_ptr gx, gy;

            GR_TMP_INIT2(gx, gy, R);

            if (gr_ec_point_get_affine(gx, gy, Q, E) == GR_SUCCESS
                    && gr_get_fmpz(rx, gx, R) == GR_SUCCESS
                    && gr_get_fmpz(ry, gy, R) == GR_SUCCESS)
                ok = 1;

            GR_TMP_CLEAR2(gx, gy, R);
        }
    }

    gr_ec_point_clear(Q, E);
    gr_ec_point_clear(P, E);
    gr_ec_ctx_clear(E);
    gr_ctx_clear(R);

    return ok;
}

TEST_FUNCTION_START(gr_ec_composite, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        fmpz_t p, q, N, a, x, y, k, Zc, g, t;
        gr_ctx_t R;
        gr_ec_ctx_t E;
        gr_ec_point_t P, Q;

        fmpz_init(p); fmpz_init(q); fmpz_init(N);
        fmpz_init(a); fmpz_init(x); fmpz_init(y); fmpz_init(k);
        fmpz_init(Zc); fmpz_init(g); fmpz_init(t);

        fmpz_randprime(p, state, 10 + n_randint(state, 24), 0);
        fmpz_randprime(q, state, 10 + n_randint(state, 24), 0);
        fmpz_mul(N, p, q);

        fmpz_randm(a, state, N);
        fmpz_randm(x, state, N);
        fmpz_randm(y, state, N);
        fmpz_randm(k, state, N);
        fmpz_abs(k, k);

        if (fmpz_equal(p, q) || fmpz_is_zero(k))
            goto cleanup_scalars;

        if (build(R, E, P, N, a, x, y))
        {
            gr_ec_point_init(Q, E);

            if (gr_ec_point_mul_fmpz(Q, P, k, E) == GR_SUCCESS)
            {
                truth_t zero = gr_ec_point_is_zero(Q, E);

                FLINT_TEST(zero != T_UNKNOWN);

                if (zero == T_FALSE)
                {
                    int both = 1;
                    int i;

                    FLINT_TEST(gr_get_fmpz(Zc, GR_EC_POINT_Z(Q, E), R) == GR_SUCCESS);
                    fmpz_gcd(g, Zc, N);

                    if (fmpz_is_one(g))
                    {
                        /*
                            Z is a unit, so the answer must be right
                            modulo both primes.
                        */
                        fmpz_t rx, ry, qx, qy, zi, zz;

                        fmpz_init(rx); fmpz_init(ry);
                        fmpz_init(qx); fmpz_init(qy);
                        fmpz_init(zi); fmpz_init(zz);

                        FLINT_TEST(gr_get_fmpz(qx, GR_EC_POINT_X(Q, E), R) == GR_SUCCESS);
                        FLINT_TEST(gr_get_fmpz(qy, GR_EC_POINT_Y(Q, E), R) == GR_SUCCESS);

                        for (i = 0; i < 2 && both; i++)
                        {
                            const fmpz * pp = i ? q : p;
                            int is_zero = 0;

                            if (!mul_mod_p(rx, ry, &is_zero, pp, a, x, y, k))
                            {
                                both = 0;
                                break;
                            }

                            /* the reduction of Q, made affine mod pp */
                            FLINT_TEST(fmpz_invmod(zi, Zc, pp));
                            fmpz_mul(zz, zi, zi);
                            fmpz_mod(zz, zz, pp);
                            fmpz_mul(t, qx, zz);
                            fmpz_mod(t, t, pp);

                            /*
                                Z being a unit mod N rules out the
                                identity mod either prime.
                            */
                            FLINT_TEST(!is_zero);
                            FLINT_TEST(fmpz_equal(t, rx));

                            fmpz_mul(zz, zz, zi);
                            fmpz_mod(zz, zz, pp);
                            fmpz_mul(t, qy, zz);
                            fmpz_mod(t, t, pp);
                            FLINT_TEST(fmpz_equal(t, ry));
                        }

                        fmpz_clear(rx); fmpz_clear(ry);
                        fmpz_clear(qx); fmpz_clear(qy);
                        fmpz_clear(zi); fmpz_clear(zz);
                    }
                    else
                    {
                        /* a non-unit Z is a factor of N, as advertised */
                        FLINT_TEST(fmpz_cmp(g, N) < 0);
                        FLINT_TEST(fmpz_divisible(N, g));
                    }
                }
            }

            gr_ec_point_clear(Q, E);
            gr_ec_point_clear(P, E);
            gr_ec_ctx_clear(E);
        }

        gr_ctx_clear(R);

cleanup_scalars:
        fmpz_clear(p); fmpz_clear(q); fmpz_clear(N);
        fmpz_clear(a); fmpz_clear(x); fmpz_clear(y); fmpz_clear(k);
        fmpz_clear(Zc); fmpz_clear(g); fmpz_clear(t);
    }

    TEST_FUNCTION_END(state);
}
