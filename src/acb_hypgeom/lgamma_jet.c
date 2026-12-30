/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "acb.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb_hypgeom/impl.h"

/* lower bound for min_(k<r) |x + k| (x exact), as a mag */
static void
_min_abs_shift(mag_t d, const acb_t x, ulong r)
{
    double xd;
    slong k, kc;
    acb_t t;

    acb_init(t);

    xd = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
    if (xd >= 0)
        kc = 0;
    else if (-xd >= (double) r - 1)
        kc = r - 1;
    else
        kc = (slong) floor(-xd + 0.5);

    mag_inf(d);
    for (k = FLINT_MAX(kc - 1, 0); k <= FLINT_MIN(kc + 1, (slong) r - 1); k++)
    {
        mag_t e;
        mag_init(e);
        acb_add_ui(t, x, k, 64);
        acb_get_mag_lower(e, t);
        if (mag_cmp(e, d) < 0)
            mag_set(d, e);
        mag_clear(e);
    }

    acb_clear(t);
}

/* res[i] = [eps^(j0+i)] log (x + eps)_r, i < len, j0 >= 1: the power sums
   (-1)^(j-1)/j sum_{k<r} (x+k)^(-j), which do not depend on the branch
   of the logarithm. */
void
_acb_hypgeom_log_rising_ui_jet(acb_ptr res, const acb_t x, ulong r, slong j0, slong len, slong prec)
{
    slong J = j0 + len, wp;
    acb_ptr t;

    if (len <= 0)
        return;

    if (j0 < 1)
        flint_throw(FLINT_ERROR, "(%s): j0 < 1\n", __func__);

    if (r == 0)
    {
        _acb_vec_zero(res, len);
        return;
    }

    if (arb_is_zero(acb_imagref(x)))
    {
        arb_ptr u = _arb_vec_init(len);
        slong i;
        _arb_hypgeom_log_rising_ui_jet(u, acb_realref(x), r, j0, len, prec);
        for (i = 0; i < len; i++)
        {
            arb_swap(acb_realref(res + i), u + i);
            arb_zero(acb_imagref(res + i));
        }
        _arb_vec_clear(u, len);
        return;
    }

    /* Inexact input: evaluate at the midpoint and add the propagated
       error (as in _arb_hypgeom_log_rising_ui_jet). With d a lower bound
       for |y + k|, k < r, y in x, and p = j + 1, the real parts of y + k
       are spaced by 1, and sum_k |y + k|^(-p) <= 2 (2 d^(-p) + (1 + 1/j) d^(-j)). */
    if (!acb_is_exact(x) && acb_is_finite(x))
    {
        acb_t xm;
        mag_t d, e, f, rad;
        slong i;

        acb_init(xm);
        mag_init(d);
        mag_init(e);
        mag_init(f);
        mag_init(rad);

        mag_add(rad, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
        acb_get_mid(xm, x);
        _acb_hypgeom_log_rising_ui_jet(res, xm, r, j0, len, prec);

        _min_abs_shift(d, xm, r);
        mag_sub_lower(d, d, rad);

        if (mag_is_zero(d))
        {
            _acb_vec_indeterminate(res, len);
        }
        else
        {
            for (i = 0; i < len; i++)
            {
                slong j = j0 + i;

                /* 2 (2 d^(-j-1) + (1 + 1/j) d^(-j)) */
                mag_inv(f, d);
                mag_pow_ui(e, f, j);
                mag_mul(f, f, e);
                mag_mul_2exp_si(f, f, 1);
                mag_mul_ui(e, e, j + 1);
                mag_div_ui(e, e, j);
                mag_add(e, e, f);
                mag_mul_2exp_si(e, e, 1);
                mag_mul(e, e, rad);
                acb_add_error_mag(res + i, e);
            }
        }

        acb_clear(xm);
        mag_clear(d);
        mag_clear(e);
        mag_clear(f);
        mag_clear(rad);
        return;
    }

    if (!acb_is_finite(x))
    {
        _acb_vec_indeterminate(res, len);
        return;
    }

    /* A single power sum of order j >= 3: sum the terms directly, each at
       the precision of its size relative to the largest term. */
    if (len == 1 && j0 >= 3 && (prec <= 128 || j0 >= 8) && (double) r * prec <= 67108864.0)
    {
        acb_t s, u;
        double xd, yd, lmin, ak;
        ulong k, kmin;
        slong tp, j = j0;

        acb_init(s);
        acb_init(u);

        xd = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
        yd = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR);
        if (xd >= 0)
            kmin = 0;
        else if (-xd >= r - 1)
            kmin = r - 1;
        else
            kmin = (ulong) floor(-xd + 0.5);
        lmin = 0.5 * log2((xd + kmin) * (xd + kmin) + yd * yd + ldexp(1.0, -120));

        for (k = 0; k < r; k++)
        {
            ak = 0.5 * log2((xd + k) * (xd + k) + yd * yd + ldexp(1.0, -120));
            tp = prec - (slong) (j * (ak - lmin)) + 10;
            tp = FLINT_MIN(tp, prec + 10);
            tp = FLINT_MAX(tp, 10);

            acb_add_ui(u, x, k, tp);
            acb_inv(u, u, tp);
            acb_pow_ui(u, u, j, tp);
            acb_add(s, s, u, prec + 10);
        }

        acb_div_ui(res, s, j, prec);
        if (!(j & 1))
            acb_neg(res, res);

        acb_clear(s);
        acb_clear(u);
        return;
    }

    /* the logarithm of the jet loses some accuracy to the growth of the
       error bounds; compensate partially. Near a pole (|x + k| small for
       some k < r), the factor x + k is computed with cancellation inside
       the rising factorial algorithms: add log2(1/|x + k|) bits. */
    wp = prec + 2 * J;
    {
        double xd = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
        double yd = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR);
        double dmin;

        if (xd < 0.5 && xd > -(double) r && fabs(yd) < 0.5)
        {
            dmin = xd - floor(xd + 0.5);
            dmin = sqrt(dmin * dmin + yd * yd);
            if (dmin < 0.5)
                wp += FLINT_MIN(prec, (slong) (-log2(FLINT_MAX(dmin, 1e-300)) + 1));
        }

        /* cancellation in the logarithm of the jet, as in the real case:
           about S/log(2) + j log2(m) bits with S = sum 1/|x+k| and
           m = min |x+k| (at least 1 apart from the pole term above) */
        if (J - 1 >= 2 && acb_is_finite(x))
        {
            double m, S, extra, c;

            if (xd >= 0)
                c = xd;
            else if (xd <= -(double) r)
                c = -xd - (double) r + 1.0;
            else
                c = 0.0;

            m = FLINT_MAX(sqrt(c * c + yd * yd), 1.0);
            S = 2.0 + (xd >= 0 ? 1.0 : 2.0) * log1p((double) r / m);
            extra = S / log(2.0) + (J - 1) * log2(m) + 2;
            wp += FLINT_MIN(prec, (slong) extra);
        }
    }

    t = _acb_vec_init(2 * J);

    acb_hypgeom_rising_ui_jet(t, x, r, J, wp);

    if (J == 2 && j0 == 1)
    {
        acb_div(res, t + 1, t, prec);
    }
    else
    {
        /* only the coefficients j >= 1 are used, which are independent
           of the branch of log t[0] */
        _acb_poly_log_series(t + J, t, J, J, wp);
        _acb_vec_set_round(res, t + J + j0, len, prec);
    }

    _acb_vec_clear(t, 2 * J);
}

/* [eps^j] log Gamma(x + eps), j0 <= j < j0 + len, j0 >= 1, by the Stirling
   series with argument reduction */
void
_acb_hypgeom_lgamma_jet_stirling(acb_ptr res, const acb_t x, slong j0, slong len, slong prec)
{
    int reflect;
    slong r, n, i, J, wp;
    acb_t y, z;
    acb_ptr u, v;

    J = j0 + len;
    wp = prec + FLINT_BIT_COUNT(prec) + 2 * FLINT_BIT_COUNT(J);

    _acb_hypgeom_gamma_stirling_choose_param_jet(&reflect, &r, &n, x, 1, j0, len, wp);

    acb_init(y);
    acb_init(z);
    u = _acb_vec_init(J);
    v = _acb_vec_init(J + 2);

    if (reflect)
    {
        /* log Gamma(x + eps) = log pi - log sin(pi (x + eps))
                                - log Gamma(1 - x - eps) */
        acb_sub_ui(y, x, 1, wp);
        acb_neg(y, y);
    }
    else
    {
        acb_set(y, x);
    }

    acb_add_ui(z, y, r, wp);
    _acb_hypgeom_gamma_stirling_jet_inner(u, z, j0, len, n, wp);

    if (r != 0)
    {
        _acb_hypgeom_log_rising_ui_jet(v, y, r, j0, len, wp);
        _acb_vec_sub(u, u, v, len, wp);
    }

    if (reflect)
    {
        /* [eps^j] log sin(pi (x + eps)) = pi [eps^(j-1)] cot(pi (x + eps)) / j */
        acb_set(v, x);
        acb_one(v + 1);
        _acb_poly_cot_pi_series(v + 2, v, 2, J - 1, wp);
        acb_const_pi(y, wp);

        for (i = 0; i < len; i++)
        {
            slong j = j0 + i;

            if (j & 1)
                acb_neg(u + i, u + i);

            acb_mul(z, v + 2 + j - 1, y, wp);
            acb_div_ui(z, z, j, wp);
            acb_add(u + i, u + i, z, wp);
            acb_neg(res + i, u + i);
            acb_set_round(res + i, res + i, prec);
        }
    }
    else
    {
        _acb_vec_set_round(res, u, len, prec);
    }

    acb_clear(y);
    acb_clear(z);
    _acb_vec_clear(u, J);
    _acb_vec_clear(v, J + 2);
}

static void
_acb_hypgeom_lgamma_jet_noalias(acb_ptr res, const acb_t x, slong j0, slong len, slong prec)
{
    slong i;

    if (len <= 0)
        return;

    if (j0 < 0)
        flint_throw(FLINT_ERROR, "(%s): j0 < 0\n", __func__);

    if (!acb_is_finite(x))
    {
        _acb_vec_indeterminate(res, len);
        return;
    }

    if (j0 == 0)
    {
        acb_hypgeom_lgamma(res, x, prec);
        if (len > 1)
            acb_hypgeom_lgamma_jet(res + 1, x, 1, len - 1, prec);
        return;
    }

    if (arb_is_zero(acb_imagref(x)))
    {
        arb_ptr t = _arb_vec_init(len);
        arb_hypgeom_lgamma_jet(t, acb_realref(x), j0, len, prec);
        for (i = 0; i < len; i++)
        {
            arb_swap(acb_realref(res + i), t + i);
            arb_zero(acb_imagref(res + i));
        }
        _arb_vec_clear(t, len);
        return;
    }

    /* poles */
    if (acb_contains_int(x) && !arb_is_positive(acb_realref(x)))
    {
        _acb_vec_indeterminate(res, len);
        return;
    }

    /* inexact input: the midpoint with propagated error bounds */
    if (_acb_hypgeom_lgamma_jet_ball(res, x, j0, len, prec))
        return;

    _acb_hypgeom_lgamma_jet_stirling(res, x, j0, len, prec);
}

void
acb_hypgeom_lgamma_jet(acb_ptr res, const acb_t x, slong j0, slong len, slong prec)
{
    acb_t t;

    if (len <= 0)
        return;

    /* (x may alias an entry of res, which is written before x is
       read for the last time) */
    acb_init(t);
    acb_set(t, x);
    _acb_hypgeom_lgamma_jet_noalias(res, t, j0, len, prec);
    acb_clear(t);
}

void
acb_hypgeom_polygamma_ui(acb_t res, ulong m, const acb_t x, slong prec)
{
    if (m == 0)
    {
        acb_digamma(res, x, prec);
    }
    else if (arb_is_zero(acb_imagref(x)))
    {
        arb_hypgeom_polygamma_ui(acb_realref(res), m, acb_realref(x), prec);
        arb_zero(acb_imagref(res));
    }
    else if (_acb_hypgeom_polygamma_ball(res, m, x, prec))
    {
        return;
    }
    else
    {
        arb_t t;
        arb_init(t);
        /* psi^(m)(x) = (m+1)! [eps^(m+1)] log Gamma(x + eps) */
        acb_hypgeom_lgamma_jet(res, x, m + 1, 1, prec + 2 * FLINT_BIT_COUNT(m));
        arb_fac_ui(t, m + 1, prec + 2 * FLINT_BIT_COUNT(m));
        acb_mul_arb(res, res, t, prec);
        arb_clear(t);
    }
}

/* whether jets of length len of log Gamma at a non-real point are best
   computed by acb_hypgeom_lgamma_jet (rather than the power series
   Stirling algorithm of acb_poly); measured crossovers, which are
   somewhat higher than in the real case */
int
_acb_hypgeom_lgamma_jet_use(slong len, slong prec)
{
    slong L;

    if (_arb_hypgeom_lgamma_jet_cutoff_override != 0)
        L = _arb_hypgeom_lgamma_jet_cutoff_override;
    else if (prec <= 64)
        L = 5;
    else if (prec <= 128)
        L = 8;
    else if (prec <= 256)
        L = 16;
    else if (prec <= 512)
        L = 30;
    else if (prec <= 1024)
        L = 64;
    else if (prec <= 2048)
        L = 90;
    else if (prec <= 4096)
        L = 140;
    else
        L = 240;

    return len <= L;
}
