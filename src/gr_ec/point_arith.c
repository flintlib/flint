/*
    Copyright (C) 2026 Maël Hostettler
    Developed using Claude Opus 5 and Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "gr.h"
#include "gr_vec.h"
#include "gr_ec.h"
#include "impl.h"

/*
    The group law, in Jacobian coordinates (the default) and in affine
    coordinates (over a ring where inversion is cheap; see gr_ec_coords_t).

    Doubling in Jacobian coordinates needs no case distinction at all.
    Every branch the usual presentation makes is already carried by the
    third coordinate: the new Z is Z D with D = 2Y + a1 X Z + a3 Z^3, so
    doubling the identity (Z = 0) gives Z = 0 again, and doubling a point
    of order two (D = 0) gives the identity, which is the right answer.
    Addition does need one: with H = U2 - U1 and r = S2 - S1, both P = Q
    and P = -Q give H = 0, and only the first is not the identity. The
    identity as an input is the other case, since P + O is P rather than
    the O that Z3 = Z1 Z2 H would produce.

    This is what makes the law usable over a ring that is not a field,
    Z/nZ with n composite above all. Every test the formulas make is of
    the form "is t zero", and t = 0 in Z/nZ gives t = 0 mod p for every
    p dividing n, so a branch taken here is the branch that is right
    modulo each p. The converse fails -- t nonzero mod n can still be
    zero mod p -- and that is exactly the case the third coordinate
    records: the branch not taken contributes its t to Z, so a prime
    modulo which the formulas should have gone the other way divides the
    Z that comes out. Hence, on success:

      * Z a unit: no exceptional case was missed modulo any p, and the
        result is the true multiple modulo every one of them.
      * Z neither zero nor a unit: gcd(Z, n) is a proper factor of n.
      * Z zero: the result is the identity modulo n. Modulo an
        individual p it need not be: H = 0 with r a zero divisor reads
        as P = -Q over Z/nZ while P = Q modulo some p. So this case
        promises nothing beyond what it says, and no factor comes out of
        it either, gcd(0, n) being n.

    Nothing has to be accumulated alongside the point to know this; the
    one thing a caller must not do is carry on past a Z that is not a
    unit, since the identity absorbs and would hide it. The ladders in
    mul.c stop there for that reason; see _absorbs_safely.
*/

#define X(P) GR_EC_POINT_X(P, ctx)
#define Y(P) GR_EC_POINT_Y(P, ctx)
#define Z(P) GR_EC_POINT_Z(P, ctx)

#define T(i) GR_ENTRY(t, i, sz)

/* Negation ******************************************************************/

int
gr_ec_point_neg(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    gr_ptr u, v;
    int status = GR_SUCCESS;

    if (gr_ec_ctx_model(ctx) == GR_EC_SHORT_WEIERSTRASS)
    {
        status |= gr_set(X(res), X(P), R);
        status |= gr_neg(Y(res), Y(P), R);
        status |= gr_set(Z(res), Z(P), R);

        return status;
    }

    GR_TMP_INIT2(u, v, R);

    /* Y3 = -Y - a1 X Z - a3 Z^3 */
    status |= gr_neg(u, Y(P), R);
    status |= gr_mul(v, X(P), Z(P), R);
    status |= gr_submul(u, v, GR_EC_A1(ctx), R);
    status |= gr_sqr(v, Z(P), R);
    status |= gr_mul(v, v, Z(P), R);
    status |= gr_submul(u, v, GR_EC_A3(ctx), R);

    status |= gr_set(X(res), X(P), R);
    status |= gr_set(Z(res), Z(P), R);
    status |= gr_set(Y(res), u, R);

    GR_TMP_CLEAR2(u, v, R);

    return status;
}

/* Jacobian doubling *********************************************************/

/*
    Doubling in the general Weierstrass form. With x = X/Z^2 and y = Y/Z^3
    the affine tangent slope is M/(Z D) where

        D = 2Y + a1 X Z + a3 Z^3,
        M = 3X^2 + 2 a2 X Z^2 + a4 Z^4 - a1 Y Z,

    and taking Z3 = Z D clears all denominators. Reduces to the classical
    short Weierstrass doubling when a1 = a2 = a3 = 0. res may alias P.
*/
int
_gr_ec_jac_dbl_long_ws(gr_ec_point_t res, const gr_ec_point_t P, gr_ptr t,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    int status = GR_SUCCESS;

    /* T0 = ZZ, T1 = ZZZ, T2 = D = 2Y + a1 X Z + a3 Z^3 */
    status |= gr_sqr(T(0), Z(P), R);
    status |= gr_mul(T(1), T(0), Z(P), R);
    status |= gr_add(T(2), Y(P), Y(P), R);
    status |= gr_mul(T(3), X(P), Z(P), R);
    status |= gr_addmul(T(2), T(3), GR_EC_A1(ctx), R);
    status |= gr_addmul(T(2), T(1), GR_EC_A3(ctx), R);

    /* T3 = M = 3 X^2 + 2 a2 X ZZ + a4 ZZ^2 - a1 Y Z */
    status |= gr_sqr(T(4), X(P), R);
    status |= gr_add(T(3), T(4), T(4), R);
    status |= gr_add(T(3), T(3), T(4), R);
    status |= gr_mul(T(4), X(P), T(0), R);
    status |= gr_add(T(4), T(4), T(4), R);
    status |= gr_addmul(T(3), T(4), GR_EC_A2(ctx), R);
    status |= gr_sqr(T(4), T(0), R);
    status |= gr_addmul(T(3), T(4), GR_EC_A4(ctx), R);
    status |= gr_mul(T(4), Y(P), Z(P), R);
    status |= gr_submul(T(3), T(4), GR_EC_A1(ctx), R);

    /* T4 = v = Z D = Z3, T5 = DD */
    status |= gr_mul(T(4), Z(P), T(2), R);
    status |= gr_sqr(T(5), T(2), R);

    /* T6 = X3 = M^2 + a1 M v - a2 v^2 - 2 X DD */
    status |= gr_sqr(T(6), T(3), R);
    status |= gr_mul(T(7), T(3), T(4), R);
    status |= gr_addmul(T(6), T(7), GR_EC_A1(ctx), R);
    status |= gr_sqr(T(7), T(4), R);
    status |= gr_submul(T(6), T(7), GR_EC_A2(ctx), R);
    status |= gr_mul(T(7), X(P), T(5), R);
    status |= gr_sub(T(6), T(6), T(7), R);
    status |= gr_sub(T(6), T(6), T(7), R);

    /* T8 = Y3 = -(M + a1 v) X3 - DD (Y D - M X) - a3 v^3 */
    status |= gr_mul(T(7), GR_EC_A1(ctx), T(4), R);
    status |= gr_add(T(7), T(7), T(3), R);
    status |= gr_mul(T(8), T(7), T(6), R);
    status |= gr_neg(T(8), T(8), R);

    status |= gr_mul(T(7), Y(P), T(2), R);
    status |= gr_submul(T(7), T(3), X(P), R);
    status |= gr_mul(T(7), T(7), T(5), R);
    status |= gr_sub(T(8), T(8), T(7), R);

    status |= gr_sqr(T(7), T(4), R);
    status |= gr_mul(T(7), T(7), T(4), R);
    status |= gr_submul(T(8), T(7), GR_EC_A3(ctx), R);

    status |= gr_set(X(res), T(6), R);
    status |= gr_set(Y(res), T(8), R);
    status |= gr_set(Z(res), T(4), R);

    return status;
}

/* dbl-2001-b style; assumes a1 = a2 = a3 = 0. res may alias P. */
int
_gr_ec_jac_dbl_short_ws(gr_ec_point_t res, const gr_ec_point_t P, gr_ptr t,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    int status = GR_SUCCESS;

    /*
        Everything that reads P is done before the first write to res, so
        that res may alias P and the results can go straight into res
        instead of through a third set of temporaries.
    */

    /* T1 = M = 3 X^2 + a4 Z^4 */
    status |= gr_sqr(T(2), Z(P), R);
    status |= gr_sqr(T(2), T(2), R);
    status |= gr_sqr(T(0), X(P), R);
    status |= gr_add(T(1), T(0), T(0), R);
    status |= gr_add(T(1), T(1), T(0), R);
    status |= gr_addmul(T(1), T(2), GR_EC_A4(ctx), R);

    /* T3 = S = 4 X Y^2, T2 = 8 Y^4 */
    status |= gr_sqr(T(2), Y(P), R);
    status |= gr_mul(T(3), X(P), T(2), R);
    status |= gr_add(T(3), T(3), T(3), R);
    status |= gr_add(T(3), T(3), T(3), R);
    status |= gr_sqr(T(2), T(2), R);
    status |= gr_add(T(2), T(2), T(2), R);
    status |= gr_add(T(2), T(2), T(2), R);
    status |= gr_add(T(2), T(2), T(2), R);

    /* Z3 = 2 Y Z; the last read of P */
    status |= gr_mul(Z(res), Y(P), Z(P), R);
    status |= gr_add(Z(res), Z(res), Z(res), R);

    /* X3 = M^2 - 2 S */
    status |= gr_sqr(X(res), T(1), R);
    status |= gr_sub(X(res), X(res), T(3), R);
    status |= gr_sub(X(res), X(res), T(3), R);

    /* Y3 = M (S - X3) - 8 Y^4 */
    status |= gr_sub(T(3), T(3), X(res), R);
    status |= gr_mul(T(3), T(3), T(1), R);
    status |= gr_sub(Y(res), T(3), T(2), R);

    return status;
}

int
_gr_ec_jac_dbl(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    gr_ptr t;
    int status;

    GR_TMP_INIT_VEC(t, GR_EC_SCRATCH, R);

    if (gr_ec_ctx_model(ctx) == GR_EC_SHORT_WEIERSTRASS)
        status = _gr_ec_jac_dbl_short_ws(res, P, t, ctx);
    else
        status = _gr_ec_jac_dbl_long_ws(res, P, t, ctx);

    GR_TMP_CLEAR_VEC(t, GR_EC_SCRATCH, R);

    return status;
}

/* Jacobian addition *********************************************************/

/*
    Addition in the general Weierstrass form. With H = U2 - U1 and
    r = S2 - S1 as usual, the affine slope is r / (H Z1 Z2), and taking
    Z3 = H Z1 Z2 clears all denominators. Reduces to add-1998-cmo when
    a1 = a2 = a3 = 0. Assumes neither input is the identity.
*/
static int
_jac_add_long(gr_ec_point_t res, const gr_ec_point_t P, const gr_ec_point_t Q,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    gr_ptr t;
    truth_t zero;
    int status = GR_SUCCESS;

    GR_TMP_INIT_VEC(t, 11, R);

    /* T0 = Z1^2, T1 = Z2^2, T2 = U1, T3 = U2, T4 = S1, T5 = S2 */
    status |= gr_sqr(T(0), Z(P), R);
    status |= gr_sqr(T(1), Z(Q), R);
    status |= gr_mul(T(2), X(P), T(1), R);
    status |= gr_mul(T(3), X(Q), T(0), R);
    status |= gr_mul(T(4), Y(P), Z(Q), R);
    status |= gr_mul(T(4), T(4), T(1), R);
    status |= gr_mul(T(5), Y(Q), Z(P), R);
    status |= gr_mul(T(5), T(5), T(0), R);

    /* T6 = H = U2 - U1, T5 = r = S2 - S1 */
    status |= gr_sub(T(6), T(3), T(2), R);
    status |= gr_sub(T(5), T(5), T(4), R);

    if (status != GR_SUCCESS)
    {
        GR_TMP_CLEAR_VEC(t, 11, R);
        return status;
    }

    /*
        H = 0 means the two points have the same x. They are then equal
        or inverse; only the first needs a different formula, since the
        second comes out of this one as Z3 = 0.
    */
    zero = gr_is_zero(T(6), R);

    if (zero != T_FALSE)
    {
        truth_t same = (zero == T_TRUE) ? gr_is_zero(T(5), R) : T_UNKNOWN;

        GR_TMP_CLEAR_VEC(t, 11, R);

        if (same == T_TRUE)
            return _gr_ec_jac_dbl(res, P, ctx);
        if (same == T_FALSE)
            return gr_ec_point_zero(res, ctx);

        return GR_UNABLE;
    }

    /* T7 = v = H Z1 Z2 = Z3, T8 = HH */
    status |= gr_mul(T(7), T(6), Z(P), R);
    status |= gr_mul(T(7), T(7), Z(Q), R);
    status |= gr_sqr(T(8), T(6), R);

    /* T9 = X3 = r^2 + a1 r v - a2 v^2 - HH (U1 + U2) */
    status |= gr_sqr(T(9), T(5), R);
    status |= gr_mul(T(10), T(5), T(7), R);
    status |= gr_addmul(T(9), T(10), GR_EC_A1(ctx), R);
    status |= gr_sqr(T(10), T(7), R);
    status |= gr_submul(T(9), T(10), GR_EC_A2(ctx), R);
    status |= gr_add(T(10), T(2), T(3), R);
    status |= gr_mul(T(10), T(10), T(8), R);
    status |= gr_sub(T(9), T(9), T(10), R);

    /* T3 = Y3 = -(r + a1 v) X3 - HH (H S1 - r U1) - a3 v^3 */
    status |= gr_mul(T(10), GR_EC_A1(ctx), T(7), R);
    status |= gr_add(T(10), T(10), T(5), R);
    status |= gr_mul(T(3), T(10), T(9), R);
    status |= gr_neg(T(3), T(3), R);

    status |= gr_mul(T(10), T(6), T(4), R);
    status |= gr_submul(T(10), T(5), T(2), R);
    status |= gr_mul(T(10), T(10), T(8), R);
    status |= gr_sub(T(3), T(3), T(10), R);

    status |= gr_sqr(T(10), T(7), R);
    status |= gr_mul(T(10), T(10), T(7), R);
    status |= gr_submul(T(3), T(10), GR_EC_A3(ctx), R);

    status |= gr_set(X(res), T(9), R);
    status |= gr_set(Y(res), T(3), R);
    status |= gr_set(Z(res), T(7), R);

    GR_TMP_CLEAR_VEC(t, 11, R);

    return status;
}

/* add-1998-cmo; assumes a1 = a2 = a3 = 0 and neither input is the identity */
static int
_jac_add_short(gr_ec_point_t res, const gr_ec_point_t P, const gr_ec_point_t Q,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    gr_ptr t;
    truth_t zero;
    int status = GR_SUCCESS;

    GR_TMP_INIT_VEC(t, 9, R);

    /* T0 = Z1^2, T1 = Z2^2, T2 = U1, T3 = U2, T4 = S1, T5 = S2 */
    status |= gr_sqr(T(0), Z(P), R);
    status |= gr_sqr(T(1), Z(Q), R);
    status |= gr_mul(T(2), X(P), T(1), R);
    status |= gr_mul(T(3), X(Q), T(0), R);
    status |= gr_mul(T(4), Y(P), Z(Q), R);
    status |= gr_mul(T(4), T(4), T(1), R);
    status |= gr_mul(T(5), Y(Q), Z(P), R);
    status |= gr_mul(T(5), T(5), T(0), R);

    /* T3 = H = U2 - U1, T5 = r = S2 - S1 */
    status |= gr_sub(T(3), T(3), T(2), R);
    status |= gr_sub(T(5), T(5), T(4), R);

    if (status != GR_SUCCESS)
    {
        GR_TMP_CLEAR_VEC(t, 9, R);
        return status;
    }

    zero = gr_is_zero(T(3), R);

    if (zero != T_FALSE)
    {
        truth_t same = (zero == T_TRUE) ? gr_is_zero(T(5), R) : T_UNKNOWN;

        GR_TMP_CLEAR_VEC(t, 9, R);

        if (same == T_TRUE)
            return _gr_ec_jac_dbl(res, P, ctx);
        if (same == T_FALSE)
            return gr_ec_point_zero(res, ctx);

        return GR_UNABLE;
    }

    /* T6 = HH, T7 = HHH, T2 = V = U1 HH */
    status |= gr_sqr(T(6), T(3), R);
    status |= gr_mul(T(7), T(6), T(3), R);
    status |= gr_mul(T(2), T(2), T(6), R);

    /* T8 = X3 = r^2 - HHH - 2 V */
    status |= gr_sqr(T(8), T(5), R);
    status |= gr_sub(T(8), T(8), T(7), R);
    status |= gr_sub(T(8), T(8), T(2), R);
    status |= gr_sub(T(8), T(8), T(2), R);

    /* Y3 = r (V - X3) - S1 HHH */
    status |= gr_sub(T(2), T(2), T(8), R);
    status |= gr_mul(T(2), T(2), T(5), R);
    status |= gr_mul(T(4), T(4), T(7), R);
    status |= gr_sub(T(2), T(2), T(4), R);

    /* Z3 = Z1 Z2 H */
    status |= gr_mul(T(0), Z(P), Z(Q), R);
    status |= gr_mul(T(0), T(0), T(3), R);

    status |= gr_set(X(res), T(8), R);
    status |= gr_set(Y(res), T(2), R);
    status |= gr_set(Z(res), T(0), R);

    GR_TMP_CLEAR_VEC(t, 9, R);

    return status;
}

/* Jacobian mixed addition (Z2 = 1) ******************************************/

/*
    The Z2 = 1 case of the addition above, which is what the scalar
    multiplication ladder runs against its table of normalized multiples.
    Assumes Q is normalized and neither input is the identity.
*/
int
_gr_ec_jac_madd_long_ws(gr_ec_point_t res, const gr_ec_point_t P,
        const gr_ec_point_t Q, gr_ptr t, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    truth_t zero;
    int status = GR_SUCCESS;

    /* T0 = Z1^2, T1 = U2 = X2 Z1^2, T2 = r = Y2 Z1^3 - Y1, T3 = H = U2 - X1 */
    status |= gr_sqr(T(0), Z(P), R);
    status |= gr_mul(T(1), X(Q), T(0), R);
    status |= gr_mul(T(2), T(0), Z(P), R);
    status |= gr_mul(T(2), T(2), Y(Q), R);
    status |= gr_sub(T(2), T(2), Y(P), R);
    status |= gr_sub(T(3), T(1), X(P), R);

    if (status != GR_SUCCESS)
        return status;

    zero = gr_is_zero(T(3), R);

    if (zero != T_FALSE)
    {
        truth_t same = (zero == T_TRUE) ? gr_is_zero(T(2), R) : T_UNKNOWN;

        if (same == T_TRUE)
            return _gr_ec_jac_dbl_long_ws(res, P, t, ctx);
        if (same == T_FALSE)
            return gr_ec_point_zero(res, ctx);

        return GR_UNABLE;
    }

    /* T4 = v = H Z1 = Z3, T5 = HH */
    status |= gr_mul(T(4), T(3), Z(P), R);
    status |= gr_sqr(T(5), T(3), R);

    /* T6 = X3 = r^2 + a1 r v - a2 v^2 - HH (X1 + U2) */
    status |= gr_sqr(T(6), T(2), R);
    status |= gr_mul(T(7), T(2), T(4), R);
    status |= gr_addmul(T(6), T(7), GR_EC_A1(ctx), R);
    status |= gr_sqr(T(7), T(4), R);
    status |= gr_submul(T(6), T(7), GR_EC_A2(ctx), R);
    status |= gr_add(T(7), X(P), T(1), R);
    status |= gr_mul(T(7), T(7), T(5), R);
    status |= gr_sub(T(6), T(6), T(7), R);

    /* T8 = Y3 = -(r + a1 v) X3 - HH (H Y1 - r X1) - a3 v^3 */
    status |= gr_mul(T(7), GR_EC_A1(ctx), T(4), R);
    status |= gr_add(T(7), T(7), T(2), R);
    status |= gr_mul(T(8), T(7), T(6), R);
    status |= gr_neg(T(8), T(8), R);

    status |= gr_mul(T(7), T(3), Y(P), R);
    status |= gr_submul(T(7), T(2), X(P), R);
    status |= gr_mul(T(7), T(7), T(5), R);
    status |= gr_sub(T(8), T(8), T(7), R);

    status |= gr_sqr(T(7), T(4), R);
    status |= gr_mul(T(7), T(7), T(4), R);
    status |= gr_submul(T(8), T(7), GR_EC_A3(ctx), R);

    status |= gr_set(X(res), T(6), R);
    status |= gr_set(Y(res), T(8), R);
    status |= gr_set(Z(res), T(4), R);

    return status;
}

/* madd-2007-bl style; assumes a1 = a2 = a3 = 0, Q normalized, neither zero */
int
_gr_ec_jac_madd_short_ws(gr_ec_point_t res, const gr_ec_point_t P,
        const gr_ec_point_t Q, gr_ptr t, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    truth_t zero;
    int status = GR_SUCCESS;

    /* T0 = Z1^2, T1 = H = X2 Z1^2 - X1, T2 = r = Y2 Z1^3 - Y1 */
    status |= gr_sqr(T(0), Z(P), R);
    status |= gr_mul(T(1), X(Q), T(0), R);
    status |= gr_sub(T(1), T(1), X(P), R);
    status |= gr_mul(T(2), T(0), Z(P), R);
    status |= gr_mul(T(2), T(2), Y(Q), R);
    status |= gr_sub(T(2), T(2), Y(P), R);

    if (status != GR_SUCCESS)
        return status;

    zero = gr_is_zero(T(1), R);

    if (zero != T_FALSE)
    {
        truth_t same = (zero == T_TRUE) ? gr_is_zero(T(2), R) : T_UNKNOWN;

        if (same == T_TRUE)
            return _gr_ec_jac_dbl_short_ws(res, P, t, ctx);
        if (same == T_FALSE)
            return gr_ec_point_zero(res, ctx);

        return GR_UNABLE;
    }

    /* T4 = HH, T5 = HHH, T6 = HHH Y1, T4 = V = X1 HH */
    status |= gr_sqr(T(4), T(1), R);
    status |= gr_mul(T(5), T(4), T(1), R);
    status |= gr_mul(T(6), T(5), Y(P), R);
    status |= gr_mul(T(4), T(4), X(P), R);

    /* Z3 = Z1 H; the last read of P */
    status |= gr_mul(Z(res), Z(P), T(1), R);

    /* X3 = r^2 - HHH - 2 V */
    status |= gr_sqr(X(res), T(2), R);
    status |= gr_sub(X(res), X(res), T(5), R);
    status |= gr_sub(X(res), X(res), T(4), R);
    status |= gr_sub(X(res), X(res), T(4), R);

    /* Y3 = r (V - X3) - Y1 HHH */
    status |= gr_sub(T(4), T(4), X(res), R);
    status |= gr_mul(T(4), T(4), T(2), R);
    status |= gr_sub(Y(res), T(4), T(6), R);

    return status;
}

int
_gr_ec_jac_madd_ws(gr_ec_point_t res, const gr_ec_point_t P,
        const gr_ec_point_t Q, gr_ptr t, gr_ec_ctx_t ctx)
{
    if (gr_ec_ctx_model(ctx) == GR_EC_SHORT_WEIERSTRASS)
        return _gr_ec_jac_madd_short_ws(res, P, Q, t, ctx);

    return _gr_ec_jac_madd_long_ws(res, P, Q, t, ctx);
}

/* Affine group law **********************************************************/

/*
    Tangent at P on y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6:

        lambda = (3x^2 + 2 a2 x + a4 - a1 y) / (2y + a1 x + a3),
        nu     = y - lambda x,
        x3     = lambda^2 + a1 lambda - a2 - 2x,
        y3     = -(lambda + a1) x3 - nu - a3.

    Assumes P is normalized and not the identity.
*/
static int
_aff_dbl(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    gr_ptr t;
    truth_t zero;
    int status = GR_SUCCESS;
    int shrt = (gr_ec_ctx_model(ctx) == GR_EC_SHORT_WEIERSTRASS);

    GR_TMP_INIT_VEC(t, 4, R);

    /* T0 = 2y + a1 x + a3 */
    status |= gr_add(T(0), Y(P), Y(P), R);

    if (!shrt)
    {
        status |= gr_addmul(T(0), GR_EC_A1(ctx), X(P), R);
        status |= gr_add(T(0), T(0), GR_EC_A3(ctx), R);
    }

    if (status != GR_SUCCESS)
    {
        GR_TMP_CLEAR_VEC(t, 4, R);
        return status;
    }

    zero = gr_is_zero(T(0), R);

    if (zero != T_FALSE)
    {
        GR_TMP_CLEAR_VEC(t, 4, R);

        if (zero == T_TRUE)
            return gr_ec_point_zero(res, ctx);

        return GR_UNABLE;
    }

    /* T1 = lambda */
    status |= gr_sqr(T(2), X(P), R);
    status |= gr_add(T(1), T(2), T(2), R);
    status |= gr_add(T(1), T(1), T(2), R);

    if (!shrt)
    {
        status |= gr_add(T(2), X(P), X(P), R);
        status |= gr_addmul(T(1), T(2), GR_EC_A2(ctx), R);
    }

    status |= gr_add(T(1), T(1), GR_EC_A4(ctx), R);

    if (!shrt)
        status |= gr_submul(T(1), GR_EC_A1(ctx), Y(P), R);

    if (status == GR_SUCCESS)
        status = gr_div(T(1), T(1), T(0), R);

    if (status == GR_SUCCESS)
    {
        /* T2 = nu = y - lambda x */
        status |= gr_mul(T(2), T(1), X(P), R);
        status |= gr_sub(T(2), Y(P), T(2), R);

        /* T3 = x3 = lambda^2 + a1 lambda - a2 - 2x */
        status |= gr_sqr(T(3), T(1), R);

        if (!shrt)
        {
            status |= gr_addmul(T(3), GR_EC_A1(ctx), T(1), R);
            status |= gr_sub(T(3), T(3), GR_EC_A2(ctx), R);
        }

        status |= gr_sub(T(3), T(3), X(P), R);
        status |= gr_sub(T(3), T(3), X(P), R);

        /* T0 = y3 = -(lambda + a1) x3 - nu - a3 */
        status |= gr_set(T(0), T(1), R);

        if (!shrt)
            status |= gr_add(T(0), T(0), GR_EC_A1(ctx), R);

        status |= gr_mul(T(0), T(0), T(3), R);
        status |= gr_neg(T(0), T(0), R);
        status |= gr_sub(T(0), T(0), T(2), R);

        if (!shrt)
            status |= gr_sub(T(0), T(0), GR_EC_A3(ctx), R);

        status |= gr_set(X(res), T(3), R);
        status |= gr_set(Y(res), T(0), R);
        status |= gr_one(Z(res), R);
    }

    GR_TMP_CLEAR_VEC(t, 4, R);

    return status;
}

/*
    Chord through P and Q, with lambda = (y2 - y1) / (x2 - x1) and the
    same x3, y3 as above. Assumes both are normalized and not the identity.
*/
static int
_aff_add(gr_ec_point_t res, const gr_ec_point_t P, const gr_ec_point_t Q,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    gr_ptr t;
    truth_t zero;
    int status = GR_SUCCESS;
    int shrt = (gr_ec_ctx_model(ctx) == GR_EC_SHORT_WEIERSTRASS);

    GR_TMP_INIT_VEC(t, 4, R);

    /* T0 = x2 - x1 */
    status |= gr_sub(T(0), X(Q), X(P), R);

    if (status != GR_SUCCESS)
    {
        GR_TMP_CLEAR_VEC(t, 4, R);
        return status;
    }

    zero = gr_is_zero(T(0), R);

    if (zero != T_FALSE)
    {
        truth_t same = (zero == T_TRUE) ? gr_equal(Y(P), Y(Q), R) : T_UNKNOWN;

        GR_TMP_CLEAR_VEC(t, 4, R);

        if (same == T_TRUE)
            return _aff_dbl(res, P, ctx);
        if (same == T_FALSE)
            return gr_ec_point_zero(res, ctx);

        return GR_UNABLE;
    }

    /* T1 = lambda = (y2 - y1) / (x2 - x1) */
    status |= gr_sub(T(1), Y(Q), Y(P), R);

    if (status == GR_SUCCESS)
        status = gr_div(T(1), T(1), T(0), R);

    if (status == GR_SUCCESS)
    {
        /* T2 = nu = y1 - lambda x1 */
        status |= gr_mul(T(2), T(1), X(P), R);
        status |= gr_sub(T(2), Y(P), T(2), R);

        /* T3 = x3 = lambda^2 + a1 lambda - a2 - x1 - x2 */
        status |= gr_sqr(T(3), T(1), R);

        if (!shrt)
        {
            status |= gr_addmul(T(3), GR_EC_A1(ctx), T(1), R);
            status |= gr_sub(T(3), T(3), GR_EC_A2(ctx), R);
        }

        status |= gr_sub(T(3), T(3), X(P), R);
        status |= gr_sub(T(3), T(3), X(Q), R);

        /* T0 = y3 = -(lambda + a1) x3 - nu - a3 */
        status |= gr_set(T(0), T(1), R);

        if (!shrt)
            status |= gr_add(T(0), T(0), GR_EC_A1(ctx), R);

        status |= gr_mul(T(0), T(0), T(3), R);
        status |= gr_neg(T(0), T(0), R);
        status |= gr_sub(T(0), T(0), T(2), R);

        if (!shrt)
            status |= gr_sub(T(0), T(0), GR_EC_A3(ctx), R);

        status |= gr_set(X(res), T(3), R);
        status |= gr_set(Y(res), T(0), R);
        status |= gr_one(Z(res), R);
    }

    GR_TMP_CLEAR_VEC(t, 4, R);

    return status;
}

/* Entry points **************************************************************/

/*
    The affine law needs its inputs normalized, which the arithmetic
    maintains but a caller handing in a projective point may not have.
*/
static int
_aff_prepare(gr_ec_point_t D, const gr_ec_point_t S, gr_ec_ctx_t ctx)
{
    if (gr_ec_point_is_normalized(S, ctx) == T_TRUE)
        return gr_ec_point_set(D, S, ctx);

    return gr_ec_point_normalize(D, S, ctx);
}

int
gr_ec_point_dbl(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)
{
    truth_t zero = gr_ec_point_is_zero(P, ctx);

    if (zero == T_TRUE)
        return gr_ec_point_zero(res, ctx);

    if (gr_ec_ctx_coords(ctx) == GR_EC_JACOBIAN)
        return _gr_ec_jac_dbl(res, P, ctx);

    if (zero == T_UNKNOWN)
        return GR_UNABLE;

    {
        gr_ec_point_t A;
        int status;

        gr_ec_point_init(A, ctx);
        status = _aff_prepare(A, P, ctx);

        if (status == GR_SUCCESS)
            status = _aff_dbl(res, A, ctx);

        gr_ec_point_clear(A, ctx);

        return status;
    }
}

int
gr_ec_point_add(gr_ec_point_t res, const gr_ec_point_t P,
        const gr_ec_point_t Q, gr_ec_ctx_t ctx)
{
    truth_t zp = gr_ec_point_is_zero(P, ctx);
    truth_t zq = gr_ec_point_is_zero(Q, ctx);

    if (zp == T_TRUE)
        return gr_ec_point_set(res, Q, ctx);
    if (zq == T_TRUE)
        return gr_ec_point_set(res, P, ctx);
    if (zp == T_UNKNOWN || zq == T_UNKNOWN)
        return GR_UNABLE;

    if (gr_ec_ctx_coords(ctx) == GR_EC_JACOBIAN)
    {
        if (gr_ec_ctx_model(ctx) == GR_EC_SHORT_WEIERSTRASS)
            return _jac_add_short(res, P, Q, ctx);

        return _jac_add_long(res, P, Q, ctx);
    }

    {
        gr_ec_point_t A, B;
        int status;

        gr_ec_point_init(A, ctx);
        gr_ec_point_init(B, ctx);

        status = _aff_prepare(A, P, ctx);
        status |= _aff_prepare(B, Q, ctx);

        if (status == GR_SUCCESS)
            status = _aff_add(res, A, B, ctx);

        gr_ec_point_clear(A, ctx);
        gr_ec_point_clear(B, ctx);

        return status;
    }
}

int
gr_ec_point_sub(gr_ec_point_t res, const gr_ec_point_t P,
        const gr_ec_point_t Q, gr_ec_ctx_t ctx)
{
    gr_ec_point_t T;
    int status;

    gr_ec_point_init(T, ctx);

    status = gr_ec_point_neg(T, Q, ctx);

    if (status == GR_SUCCESS)
        status = gr_ec_point_add(res, P, T, ctx);

    gr_ec_point_clear(T, ctx);

    return status;
}
