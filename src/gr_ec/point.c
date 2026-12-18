/*
    Copyright (C) 2026 Maël Hostettler
    Developed using Claude Opus 5 and Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdio.h>
#include "gr.h"
#include "gr_vec.h"
#include "gr_ec.h"
#include "impl.h"

/*
    A point is the triple (X, Y, Z) standing for (X/Z^2, Y/Z^3), and the
    identity is exactly the set of triples with Z = 0 -- the one the
    group law produces on its own, which is why none of the formulas
    below needs a special case for it. The canonical identity written by
    gr_ec_point_zero is (0 : 0 : 0); any other Z = 0 triple compares
    equal to it.
*/

#define X(P) GR_EC_POINT_X(P, ctx)
#define Y(P) GR_EC_POINT_Y(P, ctx)
#define Z(P) GR_EC_POINT_Z(P, ctx)

#define T(i) GR_ENTRY(t, i, sz)

void
gr_ec_point_init(gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);

    P->coords = flint_malloc(3 * R->sizeof_elem);
    _gr_vec_init(P->coords, 3, R);
}

void
gr_ec_point_clear(gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    _gr_vec_clear(P->coords, 3, GR_EC_ELEM_CTX(ctx));
    flint_free(P->coords);
    P->coords = NULL;
}

int
gr_ec_point_set(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    if (res == P)
        return GR_SUCCESS;

    return _gr_vec_set(res->coords, P->coords, 3, GR_EC_ELEM_CTX(ctx));
}

int
gr_ec_point_zero(gr_ec_point_t res, gr_ec_ctx_t ctx)
{
    return _gr_vec_zero(res->coords, 3, GR_EC_ELEM_CTX(ctx));
}

int
_gr_ec_point_set_affine(gr_ec_point_t res, gr_srcptr x, gr_srcptr y,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    int status = GR_SUCCESS;

    status |= gr_set(X(res), x, R);
    status |= gr_set(Y(res), y, R);
    status |= gr_one(Z(res), R);

    return status;
}

int
gr_ec_point_set_affine(gr_ec_point_t res, gr_srcptr x, gr_srcptr y,
        gr_ec_ctx_t ctx)
{
    int status = _gr_ec_point_set_affine(res, x, y, ctx);

    if (status == GR_SUCCESS)
    {
        truth_t on = gr_ec_point_is_on_curve(res, ctx);

        if (on == T_FALSE)
            status = GR_DOMAIN;
        else if (on == T_UNKNOWN)
            status = GR_UNABLE;
    }

    return status;
}

int
_gr_ec_point_set_xyz(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_srcptr z,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    int status = GR_SUCCESS;

    status |= gr_set(X(res), x, R);
    status |= gr_set(Y(res), y, R);
    status |= gr_set(Z(res), z, R);

    return status;
}

int
gr_ec_point_set_xyz(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_srcptr z,
        gr_ec_ctx_t ctx)
{
    int status = _gr_ec_point_set_xyz(res, x, y, z, ctx);

    if (status == GR_SUCCESS)
    {
        truth_t on = gr_ec_point_is_on_curve(res, ctx);

        if (on == T_FALSE)
            status = GR_DOMAIN;
        else if (on == T_UNKNOWN)
            status = GR_UNABLE;
    }

    return status;
}

int
gr_ec_point_get_affine(gr_ptr x, gr_ptr y, const gr_ec_point_t P,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    gr_ptr zi, zz;
    truth_t zero = gr_is_zero(Z(P), R);
    int status = GR_SUCCESS;

    if (zero == T_TRUE)
        return GR_DOMAIN;
    if (zero == T_UNKNOWN)
        return GR_UNABLE;

    GR_TMP_INIT2(zi, zz, R);

    status |= gr_inv(zi, Z(P), R);

    if (status == GR_SUCCESS)
    {
        status |= gr_sqr(zz, zi, R);
        status |= gr_mul(x, X(P), zz, R);
        status |= gr_mul(zz, zz, zi, R);
        status |= gr_mul(y, Y(P), zz, R);
    }

    GR_TMP_CLEAR2(zi, zz, R);

    return status;
}

int
gr_ec_point_normalize(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    gr_ptr x, y;
    truth_t zero = gr_is_zero(Z(P), R);
    int status;

    if (zero == T_TRUE)
        return gr_ec_point_zero(res, ctx);
    if (zero == T_UNKNOWN)
        return GR_UNABLE;

    if (gr_is_one(Z(P), R) == T_TRUE)
        return gr_ec_point_set(res, P, ctx);

    GR_TMP_INIT2(x, y, R);

    status = gr_ec_point_get_affine(x, y, P, ctx);

    if (status == GR_SUCCESS)
        status = _gr_ec_point_set_affine(res, x, y, ctx);

    GR_TMP_CLEAR2(x, y, R);

    return status;
}

truth_t
gr_ec_point_is_zero(const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    return gr_is_zero(Z(P), GR_EC_ELEM_CTX(ctx));
}

truth_t
gr_ec_point_is_normalized(const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    return gr_is_one(Z(P), GR_EC_ELEM_CTX(ctx));
}

/*
    (X1 : Y1 : Z1) and (X2 : Y2 : Z2) are the same point when
    X1 Z2^2 = X2 Z1^2 and Y1 Z2^3 = Y2 Z1^3. Both identities hold
    whenever Z1 = Z2 = 0, so the identity needs no special case; over a
    ring that is not an integral domain the test is only as meaningful as
    the representation is.
*/
truth_t
gr_ec_point_equal(const gr_ec_point_t P, const gr_ec_point_t Q,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    gr_ptr t;
    truth_t pz, qz, res;
    int status = GR_SUCCESS;

    if (P == Q)
        return T_TRUE;

    /*
        Z = 0 is the identity whatever X and Y are, and the canonical
        representative (0, 0, 0) would pass the cross-multiplied test
        against every point; so the identity is taken out first and the
        comparison below only ever sees two points with nonzero Z.
    */
    pz = gr_ec_point_is_zero(P, ctx);
    qz = gr_ec_point_is_zero(Q, ctx);

    if (pz == T_UNKNOWN || qz == T_UNKNOWN)
        return T_UNKNOWN;

    if (pz == T_TRUE || qz == T_TRUE)
        return (pz == qz) ? T_TRUE : T_FALSE;

    GR_TMP_INIT_VEC(t, 4, R);

    status |= gr_sqr(T(0), Z(P), R);
    status |= gr_sqr(T(1), Z(Q), R);
    status |= gr_mul(T(2), X(P), T(1), R);
    status |= gr_mul(T(3), X(Q), T(0), R);
    status |= gr_sub(T(2), T(2), T(3), R);
    res = gr_is_zero(T(2), R);

    if (res != T_FALSE)
    {
        status |= gr_mul(T(0), T(0), Z(P), R);
        status |= gr_mul(T(1), T(1), Z(Q), R);
        status |= gr_mul(T(2), Y(P), T(1), R);
        status |= gr_mul(T(3), Y(Q), T(0), R);
        status |= gr_sub(T(2), T(2), T(3), R);
        res = truth_and(res, gr_is_zero(T(2), R));
    }

    GR_TMP_CLEAR_VEC(t, 4, R);

    return (status == GR_SUCCESS) ? res : T_UNKNOWN;
}

/*
    The Weierstrass equation made homogeneous for the weights (2, 3, 1),

        Y^2 + a1 X Y Z + a3 Y Z^3
            = X^3 + a2 X^2 Z^2 + a4 X Z^4 + a6 Z^6,

    which every Z = 0 triple with Y^2 = X^3 satisfies; in particular the
    identity (0 : 0 : 0) does.
*/
truth_t
gr_ec_point_is_on_curve(const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    gr_ptr t;
    truth_t res;
    int status = GR_SUCCESS;

    GR_TMP_INIT_VEC(t, 6, R);

    /* T0 = Z^2, T1 = Z^3, T2 = Z^4, T3 = Z^6 */
    status |= gr_sqr(T(0), Z(P), R);
    status |= gr_mul(T(1), T(0), Z(P), R);
    status |= gr_sqr(T(2), T(0), R);
    status |= gr_mul(T(3), T(2), T(0), R);

    /* T4 = Y^2 + a1 X Y Z + a3 Y Z^3 */
    status |= gr_sqr(T(4), Y(P), R);
    status |= gr_mul(T(5), X(P), Y(P), R);
    status |= gr_mul(T(5), T(5), Z(P), R);
    status |= gr_addmul(T(4), T(5), GR_EC_A1(ctx), R);
    status |= gr_mul(T(5), Y(P), T(1), R);
    status |= gr_addmul(T(4), T(5), GR_EC_A3(ctx), R);

    /* T4 -= X^3 + a2 X^2 Z^2 + a4 X Z^4 + a6 Z^6 */
    status |= gr_sqr(T(5), X(P), R);
    status |= gr_mul(T(1), T(5), X(P), R);
    status |= gr_sub(T(4), T(4), T(1), R);
    status |= gr_mul(T(5), T(5), T(0), R);
    status |= gr_submul(T(4), T(5), GR_EC_A2(ctx), R);
    status |= gr_mul(T(5), X(P), T(2), R);
    status |= gr_submul(T(4), T(5), GR_EC_A4(ctx), R);
    status |= gr_submul(T(4), T(3), GR_EC_A6(ctx), R);

    res = (status == GR_SUCCESS) ? gr_is_zero(T(4), R) : T_UNKNOWN;

    GR_TMP_CLEAR_VEC(t, 6, R);

    return res;
}

int
gr_ec_point_write(gr_stream_t out, const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    int status = GR_SUCCESS;

    if (gr_is_zero(Z(P), R) == T_TRUE)
        return gr_stream_write(out, "O");

    /* a normalized point is written as the affine pair it stands for */
    if (gr_is_one(Z(P), R) == T_TRUE)
    {
        status |= gr_stream_write(out, "(");
        status |= gr_write(out, X(P), R);
        status |= gr_stream_write(out, ", ");
        status |= gr_write(out, Y(P), R);
        status |= gr_stream_write(out, ")");

        return status;
    }

    status |= gr_stream_write(out, "(");
    status |= gr_write(out, X(P), R);
    status |= gr_stream_write(out, " : ");
    status |= gr_write(out, Y(P), R);
    status |= gr_stream_write(out, " : ");
    status |= gr_write(out, Z(P), R);
    status |= gr_stream_write(out, ")");

    return status;
}

int
gr_ec_point_print(const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    gr_stream_t out;
    gr_stream_init_file(out, stdout);
    return gr_ec_point_write(out, P, ctx);
}

int
gr_ec_point_lift_x(gr_ec_point_t res, gr_srcptr x, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    gr_ptr t, u, y;
    int status = GR_SUCCESS;

    GR_TMP_INIT3(t, u, y, R);

    if (gr_ec_ctx_model(ctx) == GR_EC_SHORT_WEIERSTRASS)
    {
        /* y^2 = x^3 + a4 x + a6 */
        status |= gr_sqr(t, x, R);
        status |= gr_mul(t, t, x, R);
        status |= gr_mul(u, GR_EC_A4(ctx), x, R);
        status |= gr_add(t, t, u, R);
        status |= gr_add(t, t, GR_EC_A6(ctx), R);

        if (status == GR_SUCCESS)
            status = gr_sqrt(y, t, R);
    }
    else
    {
        /* (2y + a1 x + a3)^2 = 4 x^3 + b2 x^2 + 2 b4 x + b6 */
        status |= gr_sqr(t, x, R);
        status |= gr_mul(u, t, x, R);
        status |= gr_mul_ui(u, u, 4, R);
        status |= gr_mul(t, t, GR_EC_B2(ctx), R);
        status |= gr_add(u, u, t, R);
        status |= gr_mul(t, GR_EC_B4(ctx), x, R);
        status |= gr_mul_two(t, t, R);
        status |= gr_add(u, u, t, R);
        status |= gr_add(u, u, GR_EC_B6(ctx), R);

        if (status == GR_SUCCESS)
            status = gr_sqrt(y, u, R);

        /* y = (w - a1 x - a3) / 2 */
        if (status == GR_SUCCESS)
        {
            status |= gr_mul(t, GR_EC_A1(ctx), x, R);
            status |= gr_sub(y, y, t, R);
            status |= gr_sub(y, y, GR_EC_A3(ctx), R);
            status |= gr_set_si(t, 2, R);
            if (status == GR_SUCCESS)
                status = gr_div(y, y, t, R);
        }
    }

    if (status == GR_SUCCESS)
        status = _gr_ec_point_set_affine(res, x, y, ctx);

    GR_TMP_CLEAR3(t, u, y, R);

    return status;
}

int
gr_ec_point_randtest(gr_ec_point_t res, flint_rand_t state, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    gr_ptr x, y, u, t;
    slong iter;
    int status = GR_UNABLE;

    GR_TMP_INIT2(x, y, R);

    for (iter = 0; iter < 100; iter++)
    {
        if (gr_randtest(x, state, R) != GR_SUCCESS)
            break;

        status = gr_ec_point_lift_x(res, x, ctx);

        if (status != GR_DOMAIN)
            break;
    }

    /*
        Lifting divides by 2 in residue characteristic 2, and needs a
        square root the base ring may not provide; over a finite ring,
        fall back to trying random pairs.
    */
    if (status != GR_SUCCESS && gr_ctx_is_finite(R) == T_TRUE)
    {
        for (iter = 0; iter < 100; iter++)
        {
            if (gr_randtest(x, state, R) != GR_SUCCESS
                    || gr_randtest(y, state, R) != GR_SUCCESS)
                break;

            if (_gr_ec_point_set_affine(res, x, y, ctx) == GR_SUCCESS
                    && gr_ec_point_is_on_curve(res, ctx) == T_TRUE)
            {
                status = GR_SUCCESS;
                break;
            }
        }
    }

    /* a random representative (u^2 X, u^3 Y, u Z) of the same point */
    if (status == GR_SUCCESS && gr_ec_ctx_coords(ctx) == GR_EC_JACOBIAN)
    {
        GR_TMP_INIT2(u, t, R);

        if (gr_randtest(u, state, R) == GR_SUCCESS
                && gr_is_invertible(u, R) == T_TRUE)
        {
            status |= gr_mul(Z(res), Z(res), u, R);
            status |= gr_sqr(t, u, R);
            status |= gr_mul(X(res), X(res), t, R);
            status |= gr_mul(t, t, u, R);
            status |= gr_mul(Y(res), Y(res), t, R);
        }

        GR_TMP_CLEAR2(u, t, R);
    }

    if (status != GR_SUCCESS)
        status |= gr_ec_point_zero(res, ctx);

    GR_TMP_CLEAR2(x, y, R);

    return status;
}
