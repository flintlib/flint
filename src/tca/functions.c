/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Elementary functions of the tca field, expressed through
    exp, log, sqrt, pi and i (which the field represents exactly), and
    real-number operations (floor, comparisons) decided by combining
    enclosures with exact zero tests. Everything here goes through the
    public gr interface of the context.

    Inverse functions are computed by the logarithmic formulas defining
    their principal branches (with the same conventions on the branch
    cuts as Arb), and the result is checked numerically against the
    principal value as a safeguard (GR_UNABLE if the two disagree).
*/

#include "fmpq.h"
#include "acb.h"
#include "gr.h"
#include "gr_special.h"
#include "gr_tower.h"
#include "tca.h"
#include "gr_tower/impl.h"

PUSH_OPTIONS
OPTIMIZE_OSIZE

#define CA_CHECK_PREC 64

/* the precision of the checks of principal values (an effort limit) */
static slong
_principal_prec(void)
{
    return gr_tower_effort_scale(CA_CHECK_PREC);
}

/* Whether the enclosures of x and y (at a modest precision) overlap. */
static int
_tca_overlaps(const tca_t x, const acb_t y, gr_ctx_t ctx)
{
    acb_t z;
    int res;
    acb_init(z);
    res = (tca_get_acb(z, x, _principal_prec(), ctx) == GR_SUCCESS) && acb_overlaps(z, y);
    acb_clear(z);
    return res;
}

/* Multiplies by i, divides by i, and the constants pi/2 and 2i. */
static int _tca_mul_i(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    gr_ptr i;
    int status;
    GR_TMP_INIT(i, ctx);
    status = gr_i(i, ctx);
    status |= gr_mul(res, x, i, ctx);
    GR_TMP_CLEAR(i, ctx);
    return status;
}

static int _tca_div_i(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    int status = _tca_mul_i(res, x, ctx);
    return status | gr_neg(res, res, ctx);
}

/* -------------------------------------------------------------------- */
/* trigonometric and hyperbolic functions                                */
/* -------------------------------------------------------------------- */

/* e = exp(x), f = exp(-x) = 1/e */
static int
_exp_pair(gr_ptr e, gr_ptr f, gr_srcptr x, gr_ctx_t ctx)
{
    int status = gr_exp(e, x, ctx);
    if (status == GR_SUCCESS)
        status = gr_inv(f, e, ctx);
    return status;
}

static int
_tca_sinh_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    gr_ptr e, f;
    int status;
    GR_TMP_INIT2(e, f, ctx);
    status = _exp_pair(e, f, x, ctx);
    status |= gr_sub(res, e, f, ctx);
    status |= gr_div_ui(res, res, 2, ctx);
    GR_TMP_CLEAR2(e, f, ctx);
    return status;
}

static int
_tca_cosh_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    gr_ptr e, f;
    int status;
    GR_TMP_INIT2(e, f, ctx);
    status = _exp_pair(e, f, x, ctx);
    status |= gr_add(res, e, f, ctx);
    status |= gr_div_ui(res, res, 2, ctx);
    GR_TMP_CLEAR2(e, f, ctx);
    return status;
}

static int
_tca_tanh_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    gr_ptr e, f, s;
    int status;
    GR_TMP_INIT3(e, f, s, ctx);
    status = _exp_pair(e, f, x, ctx);
    status |= gr_sub(s, e, f, ctx);
    status |= gr_add(e, e, f, ctx);
    if (status == GR_SUCCESS)
        status = gr_div(res, s, e, ctx);
    GR_TMP_CLEAR3(e, f, s, ctx);
    return status;
}

static int
_tca_sin_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* sin(x) = sinh(i x) / i */
    gr_ptr t;
    int status;
    GR_TMP_INIT(t, ctx);
    status = _tca_mul_i(t, x, ctx);
    status |= tca_sinh(t, t, ctx);
    status |= _tca_div_i(res, t, ctx);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

static int
_tca_cos_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    gr_ptr t;
    int status;
    GR_TMP_INIT(t, ctx);
    status = _tca_mul_i(t, x, ctx);
    status |= tca_cosh(res, t, ctx);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

static int
_tca_tan_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* tan(x) = tanh(i x) / i */
    gr_ptr t;
    int status;
    GR_TMP_INIT(t, ctx);
    status = _tca_mul_i(t, x, ctx);
    status |= tca_tanh(t, t, ctx);
    status |= _tca_div_i(res, t, ctx);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

/* -------------------------------------------------------------------- */
/* inverse functions                                                     */
/* -------------------------------------------------------------------- */

/* Accepts res if it overlaps the enclosure of the principal value. */
static int
_check_principal(gr_ptr res, const acb_t principal, gr_ctx_t ctx)
{
    if (!acb_is_finite(principal))
    {
        _gr_tower_hit();    /* (a better enclosure may be finite) */
        return GR_UNABLE;
    }
    return _tca_overlaps(res, principal, ctx) ? GR_SUCCESS : GR_UNABLE;
}

typedef void (*acb_unary_func)(acb_t, const acb_t, slong);

static int
_principal_value(acb_t p, gr_srcptr x, acb_unary_func f, gr_ctx_t ctx)
{
    acb_t z;
    int status;
    acb_init(z);
    status = tca_get_acb(z, x, _principal_prec(), ctx);
    if (status == GR_SUCCESS)
        f(p, z, _principal_prec());
    acb_clear(z);
    return status;
}

static int
_tca_atanh_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* (log(1+x) - log(1-x)) / 2 */
    gr_ptr a, b;
    acb_t p;
    int status;

    GR_TMP_INIT2(a, b, ctx);
    acb_init(p);
    status = _principal_value(p, x, acb_atanh, ctx);
    status |= gr_add_ui(a, x, 1, ctx);
    status |= gr_log(a, a, ctx);
    status |= gr_neg(b, x, ctx);
    status |= gr_add_ui(b, b, 1, ctx);
    status |= gr_log(b, b, ctx);
    status |= gr_sub(res, a, b, ctx);
    status |= gr_div_ui(res, res, 2, ctx);
    if (status == GR_SUCCESS)
        status = _check_principal(res, p, ctx);
    acb_clear(p);
    GR_TMP_CLEAR2(a, b, ctx);
    return status;
}

static int
_tca_atan_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* atan(x) = atanh(i x) / i */
    gr_ptr t;
    acb_t p;
    int status;

    GR_TMP_INIT(t, ctx);
    acb_init(p);
    status = _principal_value(p, x, acb_atan, ctx);
    status |= _tca_mul_i(t, x, ctx);
    if (status == GR_SUCCESS)
    {
        /* the formula directly, the branch being checked here */
        gr_ptr a, b;
        GR_TMP_INIT2(a, b, ctx);
        status |= gr_add_ui(a, t, 1, ctx);
        status |= gr_log(a, a, ctx);
        status |= gr_neg(b, t, ctx);
        status |= gr_add_ui(b, b, 1, ctx);
        status |= gr_log(b, b, ctx);
        status |= gr_sub(res, a, b, ctx);
        status |= gr_div_ui(res, res, 2, ctx);
        status |= _tca_div_i(res, res, ctx);
        GR_TMP_CLEAR2(a, b, ctx);
    }
    if (status == GR_SUCCESS)
        status = _check_principal(res, p, ctx);
    acb_clear(p);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

static int
_tca_asinh_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* log(x + sqrt(x^2 + 1)) */
    gr_ptr t;
    acb_t p;
    int status;

    GR_TMP_INIT(t, ctx);
    acb_init(p);
    status = _principal_value(p, x, acb_asinh, ctx);
    status |= gr_sqr(t, x, ctx);
    status |= gr_add_ui(t, t, 1, ctx);
    status |= gr_sqrt(t, t, ctx);
    status |= gr_add(t, t, x, ctx);
    status |= gr_log(res, t, ctx);
    if (status == GR_SUCCESS)
        status = _check_principal(res, p, ctx);
    acb_clear(p);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

static int
_tca_asin_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* asin(x) = asinh(i x) / i */
    gr_ptr t;
    acb_t p;
    int status;

    GR_TMP_INIT(t, ctx);
    acb_init(p);
    status = _principal_value(p, x, acb_asin, ctx);
    status |= _tca_mul_i(t, x, ctx);
    if (status == GR_SUCCESS)
    {
        gr_ptr u;
        GR_TMP_INIT(u, ctx);
        status |= gr_sqr(u, t, ctx);
        status |= gr_add_ui(u, u, 1, ctx);
        status |= gr_sqrt(u, u, ctx);
        status |= gr_add(u, u, t, ctx);
        status |= gr_log(res, u, ctx);
        status |= _tca_div_i(res, res, ctx);
        GR_TMP_CLEAR(u, ctx);
    }
    if (status == GR_SUCCESS)
        status = _check_principal(res, p, ctx);
    acb_clear(p);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

static int
_tca_acos_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* pi/2 - asin(x) */
    gr_ptr t;
    acb_t p;
    int status;

    GR_TMP_INIT(t, ctx);
    acb_init(p);
    status = _principal_value(p, x, acb_acos, ctx);
    status |= tca_asin(t, x, ctx);
    status |= gr_pi(res, ctx);
    status |= gr_div_ui(res, res, 2, ctx);
    status |= gr_sub(res, res, t, ctx);
    if (status == GR_SUCCESS)
        status = _check_principal(res, p, ctx);
    acb_clear(p);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

static int
_tca_acosh_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* log(x + sqrt(x+1) sqrt(x-1)) */
    gr_ptr t, u;
    acb_t p;
    int status;

    GR_TMP_INIT2(t, u, ctx);
    acb_init(p);
    status = _principal_value(p, x, acb_acosh, ctx);
    status |= gr_add_ui(t, x, 1, ctx);
    status |= gr_sqrt(t, t, ctx);
    status |= gr_sub_ui(u, x, 1, ctx);
    status |= gr_sqrt(u, u, ctx);
    status |= gr_mul(t, t, u, ctx);
    status |= gr_add(t, t, x, ctx);
    status |= gr_log(res, t, ctx);
    if (status == GR_SUCCESS)
        status = _check_principal(res, p, ctx);
    acb_clear(p);
    GR_TMP_CLEAR2(t, u, ctx);
    return status;
}

/* -------------------------------------------------------------------- */
/* real and imaginary parts, argument, sign                              */
/* -------------------------------------------------------------------- */

/* In a real field, the arguments of the outermost operation are
   elements of the field and hence real: no test is needed. (This is free
   when all generators are real, where the enclosures have exactly zero
   imaginary parts, but not for elements involving non-real generators,
   where the test is conj(x) = x and may adjoin the conjugates of
   generators.) */
#define ARG_REAL(ctx) ((tca_ctx_field_flags(ctx) & TCA_REAL) && _tca_outermost(ctx))

static int
_tca_re_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    gr_ptr c;
    int status;
    GR_TMP_INIT(c, ctx);
    status = gr_conj(c, x, ctx);
    status |= gr_add(res, x, c, ctx);
    status |= gr_div_ui(res, res, 2, ctx);
    GR_TMP_CLEAR(c, ctx);
    return status;
}

static int
_tca_im_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    gr_ptr c;
    int status;
    GR_TMP_INIT(c, ctx);
    status = gr_conj(c, x, ctx);
    status |= gr_sub(res, x, c, ctx);
    status |= gr_div_ui(res, res, 2, ctx);
    status |= _tca_div_i(res, res, ctx);
    GR_TMP_CLEAR(c, ctx);
    return status;
}

static int
_tca_arg_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* arg(x) = im(log(x)) for x != 0; arg(0) = 0 */
    truth_t z;
    gr_ptr t;
    int status, sign;

    /* a real number: 0 or pi by its sign, without a logarithm */
    if ((ARG_REAL(ctx) || tca_is_real(x, ctx) == T_TRUE) && _tca_real_sign_known_locked(&sign, x, ctx) == GR_SUCCESS)
        return (sign >= 0) ? gr_zero(res, ctx) : gr_pi(res, ctx);

    z = gr_is_zero(x, ctx);
    if (z == T_TRUE)
        return gr_zero(res, ctx);
    if (z == T_UNKNOWN)
        return GR_UNABLE;

    GR_TMP_INIT(t, ctx);
    status = gr_log(t, x, ctx);
    if (status == GR_SUCCESS)
        status = tca_im(res, t, ctx);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

static int
_tca_sgn_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    /* x / |x| */
    truth_t z;
    gr_ptr t;
    int status, sign;

    /* a real number: its sign, decided by an enclosure (or the zero
       test), without the square root of x^2 and the division by it,
       an inversion in the field of x */
    if ((ARG_REAL(ctx) || tca_is_real(x, ctx) == T_TRUE) && _tca_real_sign_known_locked(&sign, x, ctx) == GR_SUCCESS)
        return gr_set_si(res, sign, ctx);

    z = gr_is_zero(x, ctx);
    if (z == T_TRUE)
        return gr_zero(res, ctx);
    if (z == T_UNKNOWN)
        return GR_UNABLE;

    GR_TMP_INIT(t, ctx);
    status = gr_abs(t, x, ctx);
    if (status == GR_SUCCESS)
        status = gr_div(res, x, t, ctx);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

/* -------------------------------------------------------------------- */
/* real numbers: comparisons and rounding                                */
/* -------------------------------------------------------------------- */

/*
    Whether x is real: x is fixed by the conjugation map of its tower
    (when conjugation is a map of exponents there: no enclosure of x is
    computed); or its enclosure has an exactly zero imaginary part (which
    is the case for elements of real generators) or one which excludes
    zero; or x equals its conjugate.
*/
static truth_t
_tca_is_real_impl(const tca_t x, gr_ctx_t ctx)
{
    acb_t z;
    truth_t res = T_UNKNOWN;
    slong prec, lim;
    gr_ptr c;

    if (_tca_fixed_by_conj_map(x, ctx))
        return T_TRUE;

    /* (an imaginary part which contains zero at 64 bits is evaluated
       again up to the precision the shape of x calls for: an imaginary
       part 10^-19 is then seen, without the conjugate) */
    acb_init(z);
    lim = _tca_prec_limit(x, ctx);
    for (prec = CA_CHECK_PREC; prec < 2 * lim && res == T_UNKNOWN; prec *= 2)
    {
        if (tca_get_acb(z, x, prec, ctx) != GR_SUCCESS)
            break;
        if (arb_is_zero(acb_imagref(z)))
            res = T_TRUE;
        else if (!arb_contains_zero(acb_imagref(z)))
            res = T_FALSE;
    }
    acb_clear(z);

    if (res != T_UNKNOWN)
        return res;

    GR_TMP_INIT(c, ctx);
    if (gr_conj(c, x, ctx) == GR_SUCCESS)
        res = gr_equal(c, x, ctx);
    GR_TMP_CLEAR(c, ctx);
    return res;
}

/*
    The sign of the real number x: -1, 0 or 1; GR_DOMAIN if x is not
    known to be real, GR_UNABLE if the sign cannot be decided.
*/
static int
_tca_real_sign_impl2(int * sign, const tca_t x, int known_real, gr_ctx_t ctx)
{
    truth_t z;
    acb_t v;
    slong prec, lim;
    int status = GR_UNABLE, tested = 0, unknown = 0;

    /* (known_real: x is real by construction or was tested by the
       caller, which saves repeating the test for x - n, x - n - 1, ...) */
    if (!known_real)
    {
        z = tca_is_real(x, ctx);
        if (z != T_TRUE)
            return (z == T_FALSE) ? GR_DOMAIN : GR_UNABLE;
    }

    /* numerically first (an exact zero test can be far more expensive
       than a few more bits), the exact test only when the enclosures
       keep containing zero up to the precision which the shape of x
       calls for (_tca_prec_limit: 128 bits for a small element, which
       is then zero in all likelihood; thousands for a dense polynomial
       with coefficients of a thousand bits, whose terms cancel that
       far for structural reasons) */
    acb_init(v);
    lim = _tca_prec_limit(x, ctx);
    /* (up to the numeric precision limit when the exact test is
       undecided; a provably nonzero x is separated eventually, with a
       generous safety cap) */
    for (prec = CA_CHECK_PREC; GR_TOWER_WITHIN_N(prec, tca_ctx_get_option(ctx, GR_TOWER_OPT_NUMERIC_PREC_LIMIT) * (unknown ? 1 : 16)); prec *= 2)
    {
        if (tca_get_acb(v, x, prec, ctx) != GR_SUCCESS)
            break;
        if (arb_is_positive(acb_realref(v)))
        {
            *sign = 1;
            status = GR_SUCCESS;
            break;
        }
        if (arb_is_negative(acb_realref(v)))
        {
            *sign = -1;
            status = GR_SUCCESS;
            break;
        }
        if (arb_is_zero(acb_realref(v)))
        {
            *sign = 0;
            status = GR_SUCCESS;
            break;
        }
        if (prec >= lim && !tested)
        {
            tested = 1;
            z = gr_is_zero(x, ctx);
            /* not provably zero or nonzero (no structure theorem covers
               it): only more precision can still separate x from zero,
               as for 1 - erf(100) against exp(-10^4) (14500 bits) */
            if (z == T_UNKNOWN)
            {
                unknown = 1;
                continue;
            }
            if (z == T_TRUE)
            {
                *sign = 0;
                status = GR_SUCCESS;
                break;
            }
        }
    }
    acb_clear(v);
    return status;
}

static int
_tca_real_sign_impl(int * sign, const tca_t x, gr_ctx_t ctx)
{
    return _tca_real_sign_impl2(sign, x, 0, ctx);
}

static int _tca_cmp_parts_numeric(int * res, const tca_t x, const tca_t y, int part, int abs, gr_ctx_t ctx);

static int
_tca_cmp_impl(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx)
{
    gr_ptr d;
    int status;

    int real = ARG_REAL(ctx) || (tca_is_real(x, ctx) == T_TRUE && tca_is_real(y, ctx) == T_TRUE);

    /* two real numbers whose enclosures are disjoint: ordered without
       forming x - y (which merges their towers) */
    if (real)
    {
        if (_tca_cmp_parts_numeric(res, x, y, 0, 0, ctx))
            return GR_SUCCESS;
    }

    GR_TMP_INIT(d, ctx);
    status = gr_sub(d, x, y, ctx);
    if (status == GR_SUCCESS)
        status = real ? _tca_real_sign_known_locked(res, d, ctx) : _tca_real_sign_locked(res, d, ctx);
    GR_TMP_CLEAR(d, ctx);
    return status;
}

/* -------------------------------------------------------------------- */
/* signs and comparisons of real and imaginary parts, absolute values    */
/* -------------------------------------------------------------------- */

/*
    The sign of Re(x) (part = 0) or of Im(x) (part = 1), in the order:

    1. the conjugation map of the tower of x (no enclosure): x fixed by
       it is real, x mapped to -x is purely imaginary, so that one of
       the two parts is zero and the other is x or x / i;
    2. enclosures of x, up to the precision which the shape of x calls
       for: the part is positive, negative, or exactly zero (elements of
       real generators have imaginary parts which are exactly zero);
    3. the part itself, x + conj(x) or (x - conj(x)) / i (real by
       construction), whose sign is that of a real number: enclosures
       again, then the zero test.

    Only the last step computes a conjugate.
*/
static int
_tca_part_sign_impl(int * sign, const tca_t x, int part, gr_ctx_t ctx)
{
    acb_t v;
    slong prec, lim;
    gr_ptr t, c;
    int status, m, done = 0;

    if (ARG_REAL(ctx))
    {
        if (part)
        {
            *sign = 0;
            return GR_SUCCESS;
        }
        return _tca_real_sign_known_locked(sign, x, ctx);
    }

    m = _tca_conj_map_sign(x, ctx);
    if (m == (part ? 1 : -1))
    {
        /* Im(x) = 0 for a real x, Re(x) = 0 for a purely imaginary one */
        *sign = 0;
        return GR_SUCCESS;
    }
    if (m == 1)
        return _tca_real_sign_known_locked(sign, x, ctx);
    if (m == -1)
    {
        /* Im(x) = x / i, a real number */
        GR_TMP_INIT(t, ctx);
        status = _tca_div_i(t, x, ctx);
        if (status == GR_SUCCESS)
            status = _tca_real_sign_known_locked(sign, t, ctx);
        GR_TMP_CLEAR(t, ctx);
        return status;
    }

    acb_init(v);
    lim = _tca_prec_limit(x, ctx);
    for (prec = CA_CHECK_PREC; prec < 2 * lim && !done; prec *= 2)
    {
        const arb_struct * b;
        if (tca_get_acb(v, x, prec, ctx) != GR_SUCCESS)
            break;
        b = part ? acb_imagref(v) : acb_realref(v);
        if (arb_is_positive(b))
            *sign = 1, done = 1;
        else if (arb_is_negative(b))
            *sign = -1, done = 1;
        else if (arb_is_zero(b))
            *sign = 0, done = 1;
    }
    acb_clear(v);
    if (done)
        return GR_SUCCESS;

    GR_TMP_INIT2(t, c, ctx);
    status = gr_conj(c, x, ctx);
    if (status == GR_SUCCESS)
    {
        if (part)
        {
            status = gr_sub(t, x, c, ctx);
            status |= _tca_div_i(t, t, ctx);
        }
        else
            status = gr_add(t, x, c, ctx);
    }
    if (status == GR_SUCCESS)
        status = _tca_real_sign_known_locked(sign, t, ctx);
    GR_TMP_CLEAR2(t, c, ctx);
    return status;
}

/*
    The numerical stage of the comparisons: the order of the parts of x
    and y (part: 0 real, 1 imaginary, 2 the absolute value of the
    number; with abs, of the absolute values of the parts), from
    enclosures of x and y each in its own tower, up to the larger of
    their precision limits (1024 bits at most). Returns 1 (with *res
    set) if they decide;
    *res = 0 is decided only when both sides are exactly zero. Forming
    x - y, which the exact comparison needs, merges the towers of x and
    y: two roots of a polynomial of degree 20 are ordered here without
    their compositum.
*/
static int
_tca_cmp_parts_numeric(int * res, const tca_t x, const tca_t y, int part, int abs, gr_ctx_t ctx)
{
    acb_t a, b;
    arb_t u, v;
    slong prec, lim;
    int done = 0;

    acb_init(a);
    acb_init(b);
    arb_init(u);
    arb_init(v);
    /* (four times the option at most: the exact comparison which
       follows evaluates the difference at the same precisions) */
    lim = FLINT_MAX(_tca_prec_limit(x, ctx), _tca_prec_limit(y, ctx));
    lim = FLINT_MIN(lim, 4 * tca_ctx_get_option(ctx, GR_TOWER_OPT_PREC_LIMIT));
    for (prec = CA_CHECK_PREC; prec < 2 * lim && !done; prec *= 2)
    {
        if (tca_get_acb(a, x, prec, ctx) != GR_SUCCESS || tca_get_acb(b, y, prec, ctx) != GR_SUCCESS)
            break;
        if (part == 2)
        {
            acb_abs(u, a, prec);
            acb_abs(v, b, prec);
        }
        else
        {
            arb_set(u, part ? acb_imagref(a) : acb_realref(a));
            arb_set(v, part ? acb_imagref(b) : acb_realref(b));
            if (abs)
            {
                arb_abs(u, u);
                arb_abs(v, v);
            }
        }
        if (arb_lt(u, v))
            *res = -1, done = 1;
        else if (arb_gt(u, v))
            *res = 1, done = 1;
        else if (arb_is_zero(u) && arb_is_zero(v))
            *res = 0, done = 1;
    }
    acb_clear(a);
    acb_clear(b);
    arb_clear(u);
    arb_clear(v);
    return done;
}

/* Re(x) against Re(y), or Im(x) against Im(y): by enclosures, else the
   sign of the part of x - y (one difference and at most one conjugate,
   rather than two conjugates, two parts and their difference) */
static int
_tca_cmp_part_impl(int * res, const tca_t x, const tca_t y, int part, gr_ctx_t ctx)
{
    gr_ptr d;
    int status;

    if (ARG_REAL(ctx))
    {
        if (part)
        {
            *res = 0;
            return GR_SUCCESS;
        }
        return _tca_cmp_impl(res, x, y, ctx);
    }

    if (_tca_cmp_parts_numeric(res, x, y, part, 0, ctx))
        return GR_SUCCESS;

    GR_TMP_INIT(d, ctx);
    status = gr_sub(d, x, y, ctx);
    if (status == GR_SUCCESS)
        status = _tca_part_sign_impl(res, d, part, ctx);
    GR_TMP_CLEAR(d, ctx);
    return status;
}

/* |Re(x)| against |Re(y)|, or |Im(x)| against |Im(y)|: by enclosures;
   else, with the signs s and t of the two parts (each of which an
   enclosure usually decides), the sign of the part of s x - t y; a part
   which is zero is the smaller one unless both are */
static int
_tca_cmpabs_part_impl(int * res, const tca_t x, const tca_t y, int part, gr_ctx_t ctx)
{
    gr_ptr d;
    int status, sx, sy;

    if (ARG_REAL(ctx) && part)
    {
        *res = 0;
        return GR_SUCCESS;
    }

    if (_tca_cmp_parts_numeric(res, x, y, part, 1, ctx))
        return GR_SUCCESS;

    status = _tca_part_sign_impl(&sx, x, part, ctx);
    if (status == GR_SUCCESS)
        status = _tca_part_sign_impl(&sy, y, part, ctx);
    if (status != GR_SUCCESS)
        return status;

    if (sx == 0 || sy == 0)
    {
        *res = (sx != 0) - (sy != 0);
        return GR_SUCCESS;
    }

    GR_TMP_INIT(d, ctx);
    status = (sx == sy) ? gr_sub(d, x, y, ctx) : gr_add(d, x, y, ctx);
    if (status == GR_SUCCESS)
        status = _tca_part_sign_impl(res, d, part, ctx);
    /* (s x - t y = s (x -+ y)) */
    if (status == GR_SUCCESS && sx < 0)
        *res = -*res;
    GR_TMP_CLEAR(d, ctx);
    return status;
}

/* csgn(x): the sign of Re(x), or of Im(x) when Re(x) = 0 */
static int
_tca_csgn_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    int status, sign = 0;
    status = _tca_part_sign_impl(&sign, x, 0, ctx);
    if (status == GR_SUCCESS && sign == 0)
        status = _tca_part_sign_impl(&sign, x, 1, ctx);
    if (status == GR_SUCCESS)
        status = gr_set_si(res, sign, ctx);
    return status;
}

/* |x| against |y|: by enclosures of the two absolute values; for two
   real numbers, the sign of s x - t y with the signs s and t of x and
   y; in general the sign of x conj(x) - y conj(y) */
static int
_tca_cmpabs_impl(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx)
{
    gr_ptr d, t;
    int status;

    if (_tca_cmp_parts_numeric(res, x, y, 2, 0, ctx))
        return GR_SUCCESS;

    if (ARG_REAL(ctx) || (_tca_fixed_by_conj_map(x, ctx) && _tca_fixed_by_conj_map(y, ctx)))
        return _tca_cmpabs_part_impl(res, x, y, 0, ctx);

    GR_TMP_INIT2(d, t, ctx);
    status = gr_conj(d, x, ctx);
    status |= gr_mul(d, d, x, ctx);
    status |= gr_conj(t, y, ctx);
    status |= gr_mul(t, t, y, ctx);
    status |= gr_sub(d, d, t, ctx);
    if (status == GR_SUCCESS)
        status = _tca_real_sign_known_locked(res, d, ctx);
    GR_TMP_CLEAR2(d, t, ctx);
    return status;
}

/*
    The rounding functions: floor, ceiling, truncation and the nearest
    integer (ties to even) of Re(x). They act on the real part, as for
    qqbar and acb, and nothing here asks whether x is real or computes
    Re(x) as an element.

    One enclosure of x gives the answer when the enclosure of Re(x)
    contains no point where the function jumps (an integer; a
    half-integer for the nearest integer): the function is then constant
    on it. Otherwise the precision is raised up to the precision limit
    of x, and if a jump b is still inside (and only one), the sign of
    Re(x - b) decides, exactly (_tca_part_sign_impl: an enclosure of
    x - b, then x - b + conj(x - b)). That happens when Re(x) is an
    integer or a half-integer, or closer to one than the precision limit
    resolves.
*/
#define TCA_ROUND_FLOOR 0
#define TCA_ROUND_CEIL 1
#define TCA_ROUND_TRUNC 2
#define TCA_ROUND_NINT 3

/* r = the rounding of a for the mode (floor(a + 1/2) for the nearest
   integer: ties are not seen here) */
static void
_arf_round_mode(fmpz_t r, const arf_t a, int mode)
{
    arf_t t;
    arf_init(t);
    if (mode == TCA_ROUND_NINT)
    {
        arf_set_d(t, 0.5);
        arf_add(t, a, t, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_floor(t, t);
    }
    else if (mode == TCA_ROUND_CEIL || (mode == TCA_ROUND_TRUNC && arf_sgn(a) < 0))
        arf_ceil(t, a);
    else
        arf_floor(t, a);
    arf_get_fmpz(r, t, ARF_RND_DOWN);
    arf_clear(t);
}

static int
_tca_round_impl(tca_t res, const tca_t x, int mode, gr_ctx_t ctx)
{
    acb_t v;
    arf_t lo, hi;
    fmpz_t n, m;
    slong prec, lim;
    int status = GR_UNABLE, boundary = 0;

    acb_init(v);
    arf_init(lo);
    arf_init(hi);
    fmpz_init(n);
    fmpz_init(m);

    lim = _tca_prec_limit(x, ctx);

    /* (enclosures which contain several jumps are refined beyond the
       precision limit, which is an estimate) */
    for (prec = CA_CHECK_PREC; !boundary && GR_TOWER_WITHIN_N(prec, tca_ctx_get_option(ctx, GR_TOWER_OPT_CERTIFY_PREC_LIMIT) * 4); prec *= 2)
    {
        const arb_struct * b;

        if (tca_get_acb(v, x, prec, ctx) != GR_SUCCESS)
            break;
        b = acb_realref(v);
        if (!arb_is_finite(b))
            continue;
        if (arf_cmpabs_2exp_si(arb_midref(b), gr_tower_effort_scale(10000)) > 0 ||
            mag_cmp_2exp_si(arb_radref(b), gr_tower_effort_scale(10000)) > 0)
        {
            _gr_tower_hit();    /* (a size limit of x) */
            break;
        }

        arb_get_lbound_arf(lo, b, prec);
        arb_get_ubound_arf(hi, b, prec);

        if (mode == TCA_ROUND_TRUNC && arf_sgn(lo) < 0 && arf_sgn(hi) > 0)
        {
            /* an enclosure around zero: zero if within (-1, 1) */
            if (arf_cmpabs_2exp_si(lo, 0) < 0 && arf_cmpabs_2exp_si(hi, 0) < 0)
            {
                status = gr_zero(res, ctx);
                break;
            }
            continue;
        }

        _arf_round_mode(n, lo, mode);
        _arf_round_mode(m, hi, mode);

        if (fmpz_equal(n, m))
        {
            /* the nearest integer of a lower bound n - 1/2 was rounded
               up, and a tie is rounded to even: the jump is at this end
               of the enclosure */
            if (mode == TCA_ROUND_NINT)
            {
                arf_t h;
                int tie;
                arf_init(h);
                arf_set_d(h, 0.5);
                arf_add(h, lo, h, ARF_PREC_EXACT, ARF_RND_DOWN);
                tie = arf_is_int(h);
                arf_clear(h);
                if (tie)
                {
                    if (arb_is_exact(b))
                    {
                        if (fmpz_is_odd(n))
                            fmpz_sub_ui(n, n, 1);
                        status = gr_set_fmpz(res, n, ctx);
                        break;
                    }
                    boundary = (prec >= lim);
                    continue;
                }
            }

            status = gr_set_fmpz(res, n, ctx);
            break;
        }

        /* one jump inside (the values on its two sides are m - 1 and
           m), and the precision limit of x reached: the exact test */
        fmpz_sub(n, m, n);
        boundary = fmpz_is_one(n) && (prec >= lim);
    }

    if (status != GR_SUCCESS && boundary)
    {
        gr_ptr t;
        fmpq_t q;
        int s, up = (mode == TCA_ROUND_CEIL) || (mode == TCA_ROUND_TRUNC && fmpz_sgn(m) <= 0);

        /* the values on the two sides of the jump are m - 1 and m; the
           jump is at m - 1 when the function is continuous from the left
           there (the ceiling), at m when from the right (the floor), and
           at m - 1/2 for the nearest integer */
        GR_TMP_INIT(t, ctx);
        fmpq_init(q);
        fmpz_set(fmpq_numref(q), m);
        if (up)
            fmpz_sub_ui(fmpq_numref(q), fmpq_numref(q), 1);
        if (mode == TCA_ROUND_NINT)
        {
            /* m - 1/2 */
            fmpz_mul_2exp(fmpq_numref(q), fmpq_numref(q), 1);
            fmpz_sub_ui(fmpq_numref(q), fmpq_numref(q), 1);
            fmpz_set_ui(fmpq_denref(q), 2);
        }

        status = gr_sub_fmpq(t, x, q, ctx);
        if (status == GR_SUCCESS)
            status = _tca_part_sign_impl(&s, t, 0, ctx);
        if (status == GR_SUCCESS)
        {
            if (s > 0)
                fmpz_set(n, m);
            else if (s < 0)
                fmpz_sub_ui(n, m, 1);
            else if (mode == TCA_ROUND_NINT)
            {
                /* a tie: the even one of m - 1 and m */
                fmpz_set(n, m);
                if (fmpz_is_odd(n))
                    fmpz_sub_ui(n, n, 1);
            }
            else
                fmpz_set(n, fmpq_numref(q));    /* Re(x) is this integer */

            status = gr_set_fmpz(res, n, ctx);
        }

        fmpq_clear(q);
        GR_TMP_CLEAR(t, ctx);
    }

    acb_clear(v);
    arf_clear(lo);
    arf_clear(hi);
    fmpz_clear(n);
    fmpz_clear(m);
    return status;
}

static int
_tca_floor_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    return _tca_round_impl(res, x, TCA_ROUND_FLOOR, ctx);
}

static int
_tca_ceil_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    return _tca_round_impl(res, x, TCA_ROUND_CEIL, ctx);
}

static int
_tca_trunc_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    return _tca_round_impl(res, x, TCA_ROUND_TRUNC, ctx);
}

static int
_tca_nint_impl(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    return _tca_round_impl(res, x, TCA_ROUND_NINT, ctx);
}

/* A double approximation of a real element: the nearest double to the
   midpoint of an enclosure with 60 bits of relative accuracy (so within
   one ulp of x), 0 for x = 0 or |x| below the smallest subnormal;
   GR_DOMAIN for nonreal x, GR_UNABLE if realness is unknown or the
   numeric precision limit is reached first. The precision doubles from
   64 bits: elements with large coefficients and cancellation (alpha^315
   for a Lehmer number) need far more than 64 bits for their first
   correct digit. */
static int
_tca_get_d_impl(double * res, const tca_t x, gr_ctx_t ctx)
{
    acb_t z;
    mag_t m;
    slong prec;
    truth_t real;
    int status = GR_UNABLE, tested = 0, unknown = 0;

    real = tca_is_real(x, ctx);
    if (real != T_TRUE)
        return (real == T_FALSE) ? GR_DOMAIN : GR_UNABLE;

    acb_init(z);
    mag_init(m);
    for (prec = CA_CHECK_PREC; GR_TOWER_WITHIN_N(prec, tca_ctx_get_option(ctx, GR_TOWER_OPT_NUMERIC_PREC_LIMIT) * (unknown ? 1 : 16)); prec *= 2)
    {
        if (tca_get_acb(z, x, prec, ctx) != GR_SUCCESS)
            break;
        if (arb_rel_accuracy_bits(acb_realref(z)) >= 60)
        {
            *res = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
            status = GR_SUCCESS;
            break;
        }
        /* below the subnormal range: 0 */
        arb_get_mag(m, acb_realref(z));
        if (mag_cmp_2exp_si(m, -1080) < 0)
        {
            *res = 0.0;
            status = GR_SUCCESS;
            break;
        }
        if (prec >= 8 * CA_CHECK_PREC && !tested && arb_contains_zero(acb_realref(z)))
        {
            truth_t zero;
            tested = 1;
            zero = gr_is_zero(x, ctx);
            if (zero == T_TRUE)
            {
                *res = 0.0;
                status = GR_SUCCESS;
                break;
            }
            unknown = (zero == T_UNKNOWN);
        }
    }
    mag_clear(m);
    acb_clear(z);
    return status;
}

/* locked entry points (see core.c), with the restrictions of the real
   and algebraic subfields: an elementary function of an algebraic
   number is transcendental except at its special values (Lindemann-
   Weierstrass, Gelfond-Schneider), and the inverse functions leave the
   real line outside their real domains */
/* (LOCKED: impl.h) */

/* in an algebraic context: f(x) with f(0) = value at 0 (0 or 1), else GR_DOMAIN */
static int
_alg_special_at_zero(gr_ptr res, gr_srcptr x, int one, gr_ctx_t ctx)
{
    truth_t z = gr_is_zero(x, ctx);
    if (z == T_TRUE)
        return one ? gr_one(res, ctx) : gr_zero(res, ctx);
    return (z == T_FALSE) ? GR_DOMAIN : GR_UNABLE;
}

/* in an algebraic context: f(x) with f(1) = 0, else GR_DOMAIN */
static int
_alg_special_at_one(gr_ptr res, gr_srcptr x, gr_ctx_t ctx)
{
    truth_t o = gr_is_one(x, ctx);
    if (o == T_TRUE)
        return gr_zero(res, ctx);
    return (o == T_FALSE) ? GR_DOMAIN : GR_UNABLE;
}

/* in a real context: whether lo <= x <= hi (strictly if strict) */
static int
_real_in_interval(gr_srcptr x, slong lo, slong hi, int strict, gr_ctx_t ctx)
{
    gr_ptr t;
    int c, status;
    GR_TMP_INIT(t, ctx);
    status = gr_set_si(t, lo, ctx);
    status |= _tca_cmp_impl(&c, x, t, ctx);
    if (status == GR_SUCCESS && (c < 0 || (strict && c == 0)))
        status = GR_DOMAIN;
    if (status == GR_SUCCESS)
    {
        status = gr_set_si(t, hi, ctx);
        status |= _tca_cmp_impl(&c, x, t, ctx);
        if (status == GR_SUCCESS && (c > 0 || (strict && c == 0)))
            status = GR_DOMAIN;
    }
    GR_TMP_CLEAR(t, ctx);
    return status;
}

#define FLAGS(ctx) tca_ctx_field_flags(ctx)

/* -------------------------------------------------------------------- */
/* real forms: tan and atan generators                                   */
/* -------------------------------------------------------------------- */

/* In a real field, whether x is real (then the real forms are used). */
/* (experimental: with GR_TOWER_TRIG_EXPONENTIAL_REAL the real fields use
   the forms of the complex field, through exp and log, and their
   elements involve non-real generators) */
#define EXPFORM(ctx) (tca_ctx_get_option(ctx, GR_TOWER_OPT_TRIG_FORM) == GR_TOWER_TRIG_EXPONENTIAL_REAL)

static int
_real_arg(gr_srcptr x, gr_ctx_t ctx)
{
    return (FLAGS(ctx) & TCA_REAL) && !EXPFORM(ctx) && _tca_is_real_exact(x, ctx) == T_TRUE;
}

/* Whether sin, cos and tan of x take the real forms: in a real field, or
   with the option GR_TOWER_OPT_TRIG_FORM = GR_TOWER_TRIG_TANGENT, for real x. */
static int
_trig_real_arg(gr_srcptr x, gr_ctx_t ctx)
{
    if (FLAGS(ctx) & TCA_REAL)
        return _real_arg(x, ctx);
    return tca_ctx_get_option(ctx, GR_TOWER_OPT_TRIG_FORM) == GR_TOWER_TRIG_TANGENT &&
           _tca_is_real_exact(x, ctx) == T_TRUE;
}

/* Whether x = r pi with r rational. */
static int
_pi_multiple(fmpq_t r, gr_srcptr x, gr_ctx_t ctx)
{
    gr_ptr t;
    int found = 0;
    acb_t z;

    /* (quick numerical exclusion: x / pi far from a rational with a
       small denominator is not tested exactly -- the exact test needs
       only the division, but is not free) */
    acb_init(z);
    GR_TMP_INIT(t, ctx);
    if (gr_pi(t, ctx) == GR_SUCCESS && gr_div(t, x, t, ctx) == GR_SUCCESS &&
            gr_get_fmpq(r, t, ctx) == GR_SUCCESS)
        found = 1;
    GR_TMP_CLEAR(t, ctx);
    acb_clear(z);
    return found;
}

/* sin, cos or tan (which = 0, 1, 2) of a real x through u = tan(x/2)
   (tan(x) itself for tan); at rational multiples of pi (denominators up
   to the option GR_TOWER_OPT_TRIG_PI_LIMIT), the algebraic counterpart: polynomials in
   tan(pi/M) */

static int
_real_sin_cos_tan(gr_ptr res, gr_srcptr x, int which, gr_ctx_t ctx)
{
    gr_ptr u, v, w;
    fmpq_t r;
    int status;

    fmpq_init(r);
    if (_pi_multiple(r, x, ctx))
    {
        /* the tangent normal form (a polynomial in tan(pi/M)); beyond
           the limit (an effort limit), the exponential form, which may
           not be real */
        status = GR_UNABLE;
        if (fmpz_cmp_ui(fmpq_denref(r), gr_tower_effort_scale(tca_ctx_get_option(ctx, GR_TOWER_OPT_TRIG_PI_LIMIT))) <= 0)
            status = _tca_trig_pi_real_locked(res, r, which, ctx);
        else
            _gr_tower_hit();
        fmpq_clear(r);
        return status;
    }

    /* x = r pi + y: the addition formulas, with the algebraic values at
       r pi (so that no generator has pi in its argument) */
    {
        gr_ptr y;
        GR_TMP_INIT(y, ctx);
        if (_tca_pi_part_locked(r, y, x, ctx) && !fmpq_is_zero(r))
        {
            gr_ptr sr, cr, sy, cy;
            GR_TMP_INIT4(sr, cr, sy, cy, ctx);
            status = gr_pi(sr, ctx);
            status |= gr_mul_fmpq(sr, sr, r, ctx);
            status |= _tca_cos_impl(cr, sr, ctx);
            status |= _tca_sin_impl(sr, sr, ctx);
            if (which == 2)
            {
                /* (sin(r pi) + cos(r pi) tan y) / (cos(r pi) - sin(r pi) tan y) */
                status |= _real_sin_cos_tan(sy, y, 2, ctx);
                status |= gr_mul(cy, cr, sy, ctx);
                status |= gr_add(cy, cy, sr, ctx);
                status |= gr_mul(sy, sr, sy, ctx);
                status |= gr_sub(sy, cr, sy, ctx);
                if (status == GR_SUCCESS)
                    status = gr_div(res, cy, sy, ctx);
            }
            else
            {
                status |= _real_sin_cos_tan(sy, y, 0, ctx);
                status |= _real_sin_cos_tan(cy, y, 1, ctx);
                if (which == 0)
                {
                    /* sin(r pi) cos y + cos(r pi) sin y */
                    status |= gr_mul(cy, sr, cy, ctx);
                    status |= gr_mul(sy, cr, sy, ctx);
                    status |= gr_add(res, cy, sy, ctx);
                }
                else
                {
                    /* cos(r pi) cos y - sin(r pi) sin y */
                    status |= gr_mul(cy, cr, cy, ctx);
                    status |= gr_mul(sy, sr, sy, ctx);
                    status |= gr_sub(res, cy, sy, ctx);
                }
            }
            GR_TMP_CLEAR4(sr, cr, sy, cy, ctx);
            GR_TMP_CLEAR(y, ctx);
            fmpq_clear(r);
            return status;
        }
        GR_TMP_CLEAR(y, ctx);
    }
    fmpq_clear(r);

    if (which == 2)
        return _tca_trig_locked(res, x, GR_TOWER_TAN, ctx);

    GR_TMP_INIT3(u, v, w, ctx);
    status = gr_div_ui(u, x, 2, ctx);
    status |= _tca_trig_locked(u, u, GR_TOWER_TAN, ctx);
    status |= gr_sqr(v, u, ctx);
    status |= gr_add_ui(w, v, 1, ctx);           /* 1 + u^2 */
    if (which == 0)
    {
        status |= gr_mul_ui(v, u, 2, ctx);
        status |= gr_div(res, v, w, ctx);         /* 2u / (1 + u^2) */
    }
    else
    {
        status |= gr_neg(v, v, ctx);
        status |= gr_add_ui(v, v, 1, ctx);
        status |= gr_div(res, v, w, ctx);         /* (1 - u^2) / (1 + u^2) */
    }
    GR_TMP_CLEAR3(u, v, w, ctx);
    return status;
}

#define REAL_ANGLE_DENOMINATOR_LIMIT 360

/* atan(y) for a real y: r pi when atan(y) / pi = r is a rational with a
   small denominator (recognized numerically, verified exactly through
   tan(r pi) = y), otherwise the generator atan(y) */
static int
_real_atan(gr_ptr res, gr_srcptr y, gr_ctx_t ctx)
{
    acb_t z;
    arb_t t, pi;
    slong q;
    int status = GR_SUCCESS, found = 0;

    acb_init(z);
    arb_init(t);
    arb_init(pi);

    /* (an enclosure which is not finite, y = tan(u) with u close to a
       pole at this precision, gives no candidate: its midpoint is not a
       number) */
    if (tca_get_acb(z, y, 128, ctx) == GR_SUCCESS && arb_is_finite(acb_realref(z)))
    {
        arb_atan(t, acb_realref(z), 128);
        arb_const_pi(pi, 128);
        arb_div(t, t, pi, 128);

        for (q = 1; q <= REAL_ANGLE_DENOMINATOR_LIMIT && !found; q++)
        {
            arb_t tq;
            fmpz_t p;
            arb_init(tq);
            fmpz_init(p);
            arb_mul_si(tq, t, q, 128);
            arf_get_fmpz(p, arb_midref(tq), ARF_RND_NEAR);
            arb_sub_fmpz(tq, tq, p, 128);
            if (arb_contains_zero(tq) && mag_cmp_2exp_si(arb_radref(tq), -60) < 0)
            {
                /* candidate r = p / q: tan(r pi) == y? */
                gr_ptr c;
                fmpq_t r;
                GR_TMP_INIT(c, ctx);
                fmpq_init(r);
                fmpz_set(fmpq_numref(r), p);
                fmpz_set_si(fmpq_denref(r), q);
                fmpq_canonicalise(r);
                if (fmpz_is_one(fmpq_denref(r)) || fmpz_cmp_ui(fmpq_denref(r), 2) != 0)
                {
                    if (gr_pi(c, ctx) == GR_SUCCESS && gr_mul_fmpq(c, c, r, ctx) == GR_SUCCESS &&
                        _tca_tan_impl(c, c, ctx) == GR_SUCCESS && gr_equal(c, y, ctx) == T_TRUE)
                    {
                        status = gr_pi(res, ctx);
                        status |= gr_mul_fmpq(res, res, r, ctx);
                        found = 1;
                    }
                }
                fmpq_clear(r);
                GR_TMP_CLEAR(c, ctx);
                if (!found)
                    q = REAL_ANGLE_DENOMINATOR_LIMIT;   /* (the candidate failed: no other) */
            }
            arb_clear(tq);
            fmpz_clear(p);
        }
    }

    acb_clear(z);
    arb_clear(t);
    arb_clear(pi);

    if (found)
        return status;
    return _tca_trig_locked(res, y, GR_TOWER_ATAN, ctx);
}

/* asin(y) for real y: atan(y / sqrt(1 - y^2)), +/- pi/2 (GR_DOMAIN
   outside [-1, 1], where the value is not real: checked here, since the
   real view's check applies only to its outermost operation) */
static int
_real_asin(gr_ptr res, gr_srcptr y, gr_ctx_t ctx)
{
    gr_ptr t;
    int status;
    truth_t one, mone;

    status = _real_in_interval(y, -1, 1, 0, ctx);
    if (status != GR_SUCCESS)
        return status;

    GR_TMP_INIT(t, ctx);
    one = gr_is_one(y, ctx);
    mone = gr_is_neg_one(y, ctx);
    if (one == T_TRUE || mone == T_TRUE)
    {
        status = gr_pi(res, ctx);
        status |= gr_div_si(res, res, (one == T_TRUE) ? 2 : -2, ctx);
    }
    else if (one == T_UNKNOWN || mone == T_UNKNOWN)
        status = GR_UNABLE;
    else
    {
        status = gr_sqr(t, y, ctx);
        status |= gr_neg(t, t, ctx);
        status |= gr_add_ui(t, t, 1, ctx);
        status |= gr_sqrt(t, t, ctx);
        status |= gr_div(t, y, t, ctx);
        if (status == GR_SUCCESS)
            status = _real_atan(res, t, ctx);
    }
    GR_TMP_CLEAR(t, ctx);
    return status;
}

static int _tca_sin_impl(tca_t res, const tca_t x, gr_ctx_t ctx);
static int _tca_cos_impl(tca_t res, const tca_t x, gr_ctx_t ctx);

/* the real forms where they apply, else the implementations through
   exp and log */
static int
_tca_sin_real(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    if (_trig_real_arg(x, ctx))
    {
        int status = _real_sin_cos_tan(res, x, 0, ctx);
        if (status == GR_SUCCESS || status == GR_DOMAIN)
            return status;      /* (GR_DOMAIN: a pole of tan) */
    }
    return _tca_sin_impl(res, x, ctx);
}

static int
_tca_cos_real(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    if (_trig_real_arg(x, ctx))
    {
        int status = _real_sin_cos_tan(res, x, 1, ctx);
        if (status == GR_SUCCESS || status == GR_DOMAIN)
            return status;      /* (GR_DOMAIN: a pole of tan) */
    }
    return _tca_cos_impl(res, x, ctx);
}

static int
_tca_tan_real(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    if (_trig_real_arg(x, ctx))
    {
        int status = _real_sin_cos_tan(res, x, 2, ctx);
        if (status == GR_SUCCESS || status == GR_DOMAIN)
            return status;      /* (GR_DOMAIN: a pole of tan) */
    }
    return _tca_tan_impl(res, x, ctx);
}

static int
_tca_atan_real(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    if (_real_arg(x, ctx))
        return _real_atan(res, x, ctx);
    return _tca_atan_impl(res, x, ctx);
}

#define _tca_sinh_real _tca_sinh_impl
#define _tca_cosh_real _tca_cosh_impl
#define _tca_tanh_real _tca_tanh_impl
#define _tca_asinh_real _tca_asinh_impl

#define ALG(ctx) ((FLAGS(ctx) & TCA_ALGEBRAIC) && _tca_outermost(ctx))
#define REAL(ctx) ((FLAGS(ctx) & TCA_REAL) && _tca_outermost(ctx))

#define ENTRY_ZERO(name, one) \
int tca_##name(tca_t res, const tca_t x, gr_ctx_t ctx) \
{ int status; _tca_lock(ctx); CA_RETRY_BEGIN \
  status = ALG(ctx) ? _alg_special_at_zero(res, x, one, ctx) : _tca_##name##_real(res, x, ctx); \
  if (status == GR_SUCCESS && REAL(ctx)) status = _tca_realify_locked(res, ctx); \
  CA_RETRY_END(status == GR_UNABLE) _tca_unlock(ctx); return status; }

ENTRY_ZERO(sinh, 0)
ENTRY_ZERO(cosh, 1)
ENTRY_ZERO(tanh, 0)
ENTRY_ZERO(sin, 0)
ENTRY_ZERO(cos, 1)
ENTRY_ZERO(tan, 0)
ENTRY_ZERO(atan, 0)
ENTRY_ZERO(asinh, 0)

int tca_atanh(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    _tca_lock(ctx);
    CA_RETRY_BEGIN
    if (ALG(ctx))
        status = _alg_special_at_zero(res, x, 0, ctx);
    else
    {
        if (REAL(ctx))
            status = _real_in_interval(x, -1, 1, 1, ctx);
        if (status == GR_SUCCESS)
            status = _tca_atanh_impl(res, x, ctx);
    }
    CA_RETRY_END(status == GR_UNABLE)
    _tca_unlock(ctx);
    return status;
}

int tca_asin(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    _tca_lock(ctx);
    CA_RETRY_BEGIN
    if (ALG(ctx))
        status = _alg_special_at_zero(res, x, 0, ctx);
    else
    {
        if (REAL(ctx))
            status = _real_in_interval(x, -1, 1, 0, ctx);
        if (status == GR_SUCCESS)
            status = (REAL(ctx) || _real_arg(x, ctx)) && (FLAGS(ctx) & TCA_REAL) && !EXPFORM(ctx) ? _real_asin(res, x, ctx) : _tca_asin_impl(res, x, ctx);
        if (status == GR_SUCCESS && REAL(ctx))
            status = _tca_realify_locked(res, ctx);
    }
    CA_RETRY_END(status == GR_UNABLE)
    _tca_unlock(ctx);
    return status;
}

int tca_acos(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    _tca_lock(ctx);
    CA_RETRY_BEGIN
    if (ALG(ctx))
        status = _alg_special_at_one(res, x, ctx);
    else
    {
        if (REAL(ctx))
            status = _real_in_interval(x, -1, 1, 0, ctx);
        if (status == GR_SUCCESS && (FLAGS(ctx) & TCA_REAL) && _real_arg(x, ctx))
        {
            /* pi/2 - asin(x) */
            gr_ptr t;
            GR_TMP_INIT(t, ctx);
            status = _real_asin(t, x, ctx);
            status |= gr_pi(res, ctx);
            status |= gr_div_ui(res, res, 2, ctx);
            status |= gr_sub(res, res, t, ctx);
            GR_TMP_CLEAR(t, ctx);
        }
        else if (status == GR_SUCCESS)
            status = _tca_acos_impl(res, x, ctx);
        if (status == GR_SUCCESS && REAL(ctx))
            status = _tca_realify_locked(res, ctx);
    }
    CA_RETRY_END(status == GR_UNABLE)
    _tca_unlock(ctx);
    return status;
}

int tca_acosh(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    _tca_lock(ctx);
    CA_RETRY_BEGIN
    if (ALG(ctx))
        status = _alg_special_at_one(res, x, ctx);
    else
    {
        if (REAL(ctx))
        {
            gr_ptr t;
            int c;
            GR_TMP_INIT(t, ctx);
            status = gr_one(t, ctx);
            status |= _tca_cmp_impl(&c, x, t, ctx);
            if (status == GR_SUCCESS && c < 0)
                status = GR_DOMAIN;
            GR_TMP_CLEAR(t, ctx);
        }
        if (status == GR_SUCCESS)
            status = _tca_acosh_impl(res, x, ctx);
    }
    CA_RETRY_END(status == GR_UNABLE)
    _tca_unlock(ctx);
    return status;
}

/* arg(x) is algebraic only when it is 0, for x > 0 */
int tca_arg(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    int status;
    _tca_lock(ctx);
    CA_RETRY_BEGIN
    if (ALG(ctx))
    {
        /* arg(x) = 0 for x >= 0 (as in the complex field, arg(0) = 0);
           otherwise a nonzero angle, which is not algebraic */
        int sgn;
        status = _tca_real_sign_impl(&sgn, x, ctx);
        if (status == GR_SUCCESS)
            status = (sgn >= 0) ? gr_zero(res, ctx) : GR_DOMAIN;
        else if (status == GR_DOMAIN)
            status = GR_DOMAIN;   /* (not real: a nonzero angle, and pi is not present) */
    }
    else
        status = _tca_arg_impl(res, x, ctx);
    CA_RETRY_END(status == GR_UNABLE)
    _tca_unlock(ctx);
    return status;
}

int tca_re(tca_t res, const tca_t x, gr_ctx_t ctx) { LOCKED_RES(_tca_re_impl(res, x, ctx)) }
int tca_im(tca_t res, const tca_t x, gr_ctx_t ctx) { LOCKED_RES(_tca_im_impl(res, x, ctx)) }
int tca_sgn(tca_t res, const tca_t x, gr_ctx_t ctx) { LOCKED_RES(_tca_sgn_impl(res, x, ctx)) }
int tca_csgn(tca_t res, const tca_t x, gr_ctx_t ctx) { LOCKED_RES(_tca_csgn_impl(res, x, ctx)) }
int tca_cmpabs(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx) { LOCKED(_tca_cmpabs_impl(res, x, y, ctx)) }
int tca_sgn_re(int * res, const tca_t x, gr_ctx_t ctx) { LOCKED(_tca_part_sign_impl(res, x, 0, ctx)) }
int tca_sgn_im(int * res, const tca_t x, gr_ctx_t ctx) { LOCKED(_tca_part_sign_impl(res, x, 1, ctx)) }
int tca_cmp_re(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx) { LOCKED(_tca_cmp_part_impl(res, x, y, 0, ctx)) }
int tca_cmp_im(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx) { LOCKED(_tca_cmp_part_impl(res, x, y, 1, ctx)) }
int tca_cmpabs_re(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx) { LOCKED(_tca_cmpabs_part_impl(res, x, y, 0, ctx)) }
int tca_cmpabs_im(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx) { LOCKED(_tca_cmpabs_part_impl(res, x, y, 1, ctx)) }
int tca_floor(tca_t res, const tca_t x, gr_ctx_t ctx) { LOCKED_RES(_tca_floor_impl(res, x, ctx)) }
int tca_ceil(tca_t res, const tca_t x, gr_ctx_t ctx) { LOCKED_RES(_tca_ceil_impl(res, x, ctx)) }
int tca_trunc(tca_t res, const tca_t x, gr_ctx_t ctx) { LOCKED_RES(_tca_trunc_impl(res, x, ctx)) }
int tca_nint(tca_t res, const tca_t x, gr_ctx_t ctx) { LOCKED_RES(_tca_nint_impl(res, x, ctx)) }
truth_t tca_is_real(const tca_t x, gr_ctx_t ctx) { truth_t status; _tca_lock(ctx); CA_RETRY_BEGIN status = (FLAGS(ctx) & TCA_REAL) && _tca_outermost(ctx) ? T_TRUE : _tca_is_real_impl(x, ctx); CA_RETRY_END(status == T_UNKNOWN) _tca_unlock(ctx); return status; }
/* the actual test, for the checks of a real context */
truth_t _tca_is_real_exact(const tca_t x, gr_ctx_t ctx) { truth_t status; _tca_lock(ctx); status = _tca_is_real_impl(x, ctx); _tca_unlock(ctx); return status; }
int _tca_real_sign_locked(int * sign, const tca_t x, gr_ctx_t ctx) { LOCKED(_tca_real_sign_impl(sign, x, ctx)) }
/* (x known to be real) */
int _tca_real_sign_known_locked(int * sign, const tca_t x, gr_ctx_t ctx) { LOCKED(_tca_real_sign_impl2(sign, x, 1, ctx)) }
int tca_cmp(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx) { LOCKED(_tca_cmp_impl(res, x, y, ctx)) }
int tca_get_d(double * res, const tca_t x, gr_ctx_t ctx) { LOCKED(_tca_get_d_impl(res, x, ctx)) }

/* -------------------------------------------------------------------- */
/* helpers of the special functions (special.c, hypgeom.c,    */
/* modular.c, dirichlet.c)                                     */
/* -------------------------------------------------------------------- */

/* the sign of the real number x: numerically if the enclosure decides,
   else exactly */
int
_tca_real_sign_fast(int * sgn, gr_srcptr x, gr_ctx_t ctx)
{
    acb_t z;
    int status;

    acb_init(z);
    status = tca_get_acb(z, x, CA_CHECK_PREC, ctx);
    if (status == GR_SUCCESS && arb_is_positive(acb_realref(z)))
        *sgn = 1;
    else if (status == GR_SUCCESS && arb_is_negative(acb_realref(z)))
        *sgn = -1;
    else
        status = _tca_real_sign_locked(sgn, x, ctx);
    acb_clear(z);
    return status;
}

/* the sign of Re(x) - c (c = NULL: 0): that of the real part of x - c */
int
_tca_re_cmp(int * sgn, gr_srcptr x, const fmpq_t c, gr_ctx_t ctx)
{
    gr_ptr t;
    int status;

    if (c == NULL || fmpq_is_zero(c))
        return tca_sgn_re(sgn, x, ctx);

    GR_TMP_INIT(t, ctx);
    status = gr_sub_fmpq(t, x, c, ctx);
    if (status == GR_SUCCESS)
        status = tca_sgn_re(sgn, t, ctx);
    GR_TMP_CLEAR(t, ctx);
    return status;
}

/* the sign of Im(x) */
int
_tca_im_sign(int * sgn, gr_srcptr x, gr_ctx_t ctx)
{
    return tca_sgn_im(sgn, x, ctx);
}

/* The view restrictions on a result: in a real view, the result must be
   real; in an algebraic view, algebraic (special function values at
   algebraic points are usually transcendental, but this is not known
   in general: GR_UNABLE). */
int
_tca_view_finish(int status, gr_ptr res, int real, int alg, gr_ctx_t ctx)
{
    if (status != GR_SUCCESS)
        return status;

    if (alg && _tca_is_algebraic_repr_locked(res, ctx) != T_TRUE)
        return GR_UNABLE;

    if (real)
    {
        truth_t t = _tca_is_real_exact(res, ctx);
        if (t == T_FALSE)
            return GR_DOMAIN;
        if (t == T_UNKNOWN)
            return GR_UNABLE;
        status = _tca_realify_locked(res, ctx);
    }

    return status;
}

POP_OPTIONS
