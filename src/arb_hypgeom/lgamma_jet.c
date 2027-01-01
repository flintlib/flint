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
#include "fmpq.h"
#include "arb.h"
#include "arb_poly.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb.h"
#include "acb_hypgeom/impl.h"

/* res[i] = [eps^(j0+i)] log (x + eps)_r, i < len (for j0 = 0 the
   constant term is log |(x)_r|). For j >= 1 these are the harmonic-type
   sums (-1)^(j-1)/j sum_{k<r} (x+k)^(-j). */
void
_arb_hypgeom_log_rising_ui_jet(arb_ptr res, const arb_t x, ulong r, slong j0, slong len, slong prec)
{
    slong J = j0 + len, wp;
    arb_ptr t;

    if (len <= 0)
        return;

    if (r == 0)
    {
        _arb_vec_zero(res, len);
        return;
    }

    /* Inexact input: evaluate at the midpoint and add the propagated
       error. The coefficients of order >= 2 are cancellation-prone
       combinations of the jet of the rising factorial, for x < 0 the
       rising factorial algorithms themselves cancel, and for a wide ball
       the rising factorial may contain zero, so ball arithmetic would
       amplify the input radius (or give no finite result). With
       d a lower bound for |y + k|, k < r, y in x, and j >= 1,
       |d/dy [eps^j] log (y + eps)_r| = |sum_k (y + k)^(-j-1)|
           <= 2 (d^(-j-1) + d^(-j) / j),
       and for j = 0, |sum_k 1/(y + k)| <= 2 (1/d + log(1 + (r-1)/d)). */
    if (!arb_is_exact(x) && arb_is_finite(x) &&
        (J > 2 || arf_sgn(arb_midref(x)) < 0 || !_arb_hypgeom_ball_is_narrow(x, prec)))
    {
        arb_t xm, t;
        mag_t d, e, f, g, rad;
        double xd;
        slong k, kc, i;

        arb_init(xm);
        arb_init(t);
        mag_init(d);
        mag_init(e);
        mag_init(f);
        mag_init(g);
        mag_init(rad);

        mag_set(rad, arb_radref(x));
        arb_get_mid_arb(xm, x);
        _arb_hypgeom_log_rising_ui_jet(res, xm, r, j0, len, prec);

        /* d = min_k |mid + k| - rad (lower bound) */
        xd = arf_get_d(arb_midref(x), ARF_RND_NEAR);
        if (xd >= 0)
            kc = 0;
        else if (-xd >= (double) r - 1)
            kc = r - 1;
        else
            kc = (slong) floor(-xd + 0.5);

        mag_inf(d);
        for (k = FLINT_MAX(kc - 1, 0); k <= FLINT_MIN(kc + 1, (slong) r - 1); k++)
        {
            arb_add_ui(t, xm, k, 64);
            arb_get_mag_lower(e, t);
            if (mag_cmp(e, d) < 0)
                mag_set(d, e);
        }
        mag_sub_lower(d, d, rad);

        if (mag_is_zero(d))
        {
            _arb_vec_indeterminate(res, len);
        }
        else
        {
            for (i = 0; i < len; i++)
            {
                slong j = j0 + i;

                if (j == 0)
                {
                    mag_set_ui(e, r - 1);
                    mag_div(e, e, d);
                    mag_log1p(e, e);
                    mag_inv(f, d);
                    mag_add(e, e, f);
                }
                else
                {
                    /* d^(-j) (1/d + 1/j) */
                    mag_inv(f, d);
                    mag_pow_ui(e, f, j);
                    mag_set_ui_lower(g, j);
                    mag_inv(g, g);
                    mag_add(f, f, g);
                    mag_mul(e, e, f);
                }

                mag_mul_2exp_si(e, e, 1);
                mag_mul(e, e, rad);
                arb_add_error_mag(res + i, e);
            }
        }

        arb_clear(xm);
        arb_clear(t);
        mag_clear(d);
        mag_clear(e);
        mag_clear(f);
        mag_clear(g);
        mag_clear(rad);
        return;
    }

    /* A single power sum of order j >= 3: sum the terms directly, each at
       the precision of its size relative to the largest term. This avoids
       the growth of the error bounds in the logarithm of a long jet. */
    if (len == 1 && j0 >= 3 && (prec <= 128 || j0 >= 8) && arb_is_finite(x) && (double) r * prec <= 67108864.0)
    {
        arb_t s, u;
        double xd, minabs, lmin;
        ulong k, kmin;
        slong tp, j = j0;

        arb_init(s);
        arb_init(u);

        xd = arf_get_d(arb_midref(x), ARF_RND_NEAR);
        if (xd >= 0)
            kmin = 0;
        else if (-xd >= r - 1)
            kmin = r - 1;
        else
            kmin = (ulong) floor(-xd + 0.5);
        minabs = fabs(xd + kmin);
        minabs = FLINT_MAX(minabs, ldexp(1.0, -60));
        lmin = log2(minabs);

        for (k = 0; k < r; k++)
        {
            tp = prec - (slong) (j * (log2(fabs(xd + k) + ldexp(1.0, -60)) - lmin)) + 10;
            tp = FLINT_MIN(tp, prec + 10);
            tp = FLINT_MAX(tp, 10);

            arb_add_ui(u, x, k, tp);
            arb_inv(u, u, tp);
            arb_pow_ui(u, u, j, tp);
            arb_add(s, s, u, prec + 10);
        }

        /* (-1)^(j-1) s / j */
        arb_div_ui(res, s, j, prec);
        if (!(j & 1))
            arb_neg(res, res);

        arb_clear(s);
        arb_clear(u);
        return;
    }

    /* the logarithm of the jet loses some accuracy to the growth of the
       error bounds; compensate partially. Near a pole (|x + k| small for
       some k < r), the factor x + k is computed with cancellation inside
       the rising factorial algorithms: add log2(1/|x + k|) bits. */
    wp = prec + 2 * J;
    {
        double xd = arf_get_d(arb_midref(x), ARF_RND_NEAR), dmin;

        if (xd < 0 && xd > -(double) r)
        {
            dmin = fabs(xd - floor(xd + 0.5));
            if (dmin < 0.5)
                wp += FLINT_MIN(prec, (slong) (-log2(FLINT_MAX(dmin, 1e-300)) + 1));
        }

        /* The coefficients of the normalized jet (x+t)_r / (x)_r are the
           elementary symmetric sums e_k of the 1/(x+k), at most
           exp(S) with S = sum 1/|x+k|, while the power sum of order j
           recovered from them is at least 1/m^j where m = min |x+k|
           (m >= 1 apart from the pole term handled above). The logarithm
           therefore cancels about S/log(2) + j log2(m) bits. */
        if (J - 1 >= 2 && arf_is_finite(arb_midref(x)))
        {
            double m, S, extra;

            if (xd >= 0)
                m = FLINT_MAX(xd, 1.0);
            else if (xd <= -(double) r)
                m = FLINT_MAX(-xd - (double) r + 1.0, 1.0);
            else
                m = 1.0;

            S = 2.0 + (xd >= 0 ? 1.0 : 2.0) * log1p((double) r / m);
            extra = S / log(2.0) + (J - 1) * log2(m) + 2;
            wp += FLINT_MIN(prec, (slong) extra);
        }
    }

    t = _arb_vec_init(2 * J);

    arb_hypgeom_rising_ui_jet(t, x, r, J, wp);

    /* the log-derivative does not depend on the sign */
    if (arb_is_negative(t))
        _arb_vec_neg(t, t, J);

    if (J == 2 && j0 == 1)
    {
        arb_div(res, t + 1, t, prec);
    }
    else
    {
        _arb_poly_log_series(t + J, t, J, J, wp);
        _arb_vec_set_round(res, t + J + j0, len, prec);
    }

    _arb_vec_clear(t, 2 * J);
}

/* [eps^j] log Gamma(x + eps), j0 <= j < j0 + len, j0 >= 1, by the Stirling
   series with argument reduction */
static void
_arb_hypgeom_lgamma_jet_stirling(arb_ptr res, const arb_t x, slong j0, slong len, slong prec)
{
    int reflect;
    slong r, n, i, J, wp;
    arb_t y, z;
    arb_ptr u, v;

    J = j0 + len;
    wp = prec + FLINT_BIT_COUNT(prec) + 2 * FLINT_BIT_COUNT(J);

    _arb_hypgeom_gamma_stirling_choose_param_jet(&reflect, &r, &n, x, 1, j0, len, wp);

    arb_init(y);
    arb_init(z);
    u = _arb_vec_init(J);
    v = _arb_vec_init(J + 2);

    if (reflect)
    {
        /* log Gamma(x + eps) = log pi - log sin(pi (x + eps))
                                - log Gamma(1 - x - eps) */
        arb_sub_ui(y, x, 1, wp);
        arb_neg(y, y);
    }
    else
    {
        arb_set(y, x);
    }

    /* jet of log Gamma at y (only j >= j0 is used) */
    arb_add_ui(z, y, r, wp);
    _arb_hypgeom_gamma_stirling_jet_inner(u, z, j0, len, n, wp);

    if (r != 0)
    {
        _arb_hypgeom_log_rising_ui_jet(v, y, r, j0, len, wp);
        _arb_vec_sub(u, u, v, len, wp);
    }

    if (reflect)
    {
        /* [eps^j] log sin(pi (x + eps)) = pi [eps^(j-1)] cot(pi (x + eps)) / j */
        arb_set(v, x);
        arb_one(v + 1);
        _arb_poly_cot_pi_series(v + 2, v, 2, J - 1, wp);
        arb_const_pi(y, wp);

        for (i = 0; i < len; i++)
        {
            slong j = j0 + i;

            /* (-1)^j from 1 - x - eps */
            if (j & 1)
                arb_neg(u + i, u + i);

            arb_mul(z, v + 2 + j - 1, y, wp);
            arb_div_ui(z, z, j, wp);
            arb_add(u + i, u + i, z, wp);
            arb_neg(res + i, u + i);
            arb_set_round(res + i, res + i, prec);
        }
    }
    else
    {
        _arb_vec_set_round(res, u, len, prec);
    }

    arb_clear(y);
    arb_clear(z);
    _arb_vec_clear(u, J);
    _arb_vec_clear(v, J + 2);
}

static int _arb_hypgeom_exact_fmpq_use(fmpq_t q, const arb_t x, slong j0, slong len, slong prec);

static void
_arb_hypgeom_lgamma_jet_noalias(arb_ptr res, const arb_t x, slong j0, slong len, slong prec)
{
    if (len <= 0)
        return;

    if (j0 < 0)
    {
        flint_throw(FLINT_ERROR, "(%s): j0 < 0\n", __func__);
    }

    if (!arb_is_finite(x))
    {
        _arb_vec_indeterminate(res, len);
        return;
    }

    /* poles */
    if (arb_contains_int(x) && !arb_is_positive(x))
    {
        _arb_vec_indeterminate(res, len);
        return;
    }

    /* inexact input (except narrow balls, for which ball arithmetic is
       accurate): the midpoint with propagated error bounds */
    if (!arb_is_exact(x) && !_arb_hypgeom_ball_is_narrow(x, prec))
    {
        if (j0 == 0)
        {
            if (arb_is_positive(x))
                arb_hypgeom_lgamma(res, x, prec);
            else
                arb_indeterminate(res);

            if (len == 1 || _arb_hypgeom_lgamma_jet_ball(res + 1, x, 1, len - 1, prec))
                return;
        }
        else if (_arb_hypgeom_lgamma_jet_ball(res, x, j0, len, prec))
        {
            return;
        }
    }

    /* exact rationals of moderate height: factorial series */
    if (j0 + len - 1 >= 2 && arb_is_exact(x))
    {
        fmpq_t q;
        int use;
        fmpq_init(q);
        use = _arb_hypgeom_exact_fmpq_use(q, x, j0, len, prec);
        if (use)
            arb_hypgeom_lgamma_fmpq_jet(res, q, j0, len, prec);
        fmpq_clear(q);
        if (use)
            return;
    }

    if (j0 == 0)
    {
        if (!arb_is_positive(x))
        {
            arb_indeterminate(res);
            arb_hypgeom_lgamma_jet(res + 1, x, 1, len - 1, prec);
            return;
        }

        /* close to the zeros at 1 and 2, arb_hypgeom_lgamma raises the
           precision for the constant term */
        if (len == 1 || (arf_cmp_d(arb_midref(x), 0.7) > 0 && arf_cmp_d(arb_midref(x), 2.3) < 0))
        {
            arb_hypgeom_lgamma(res, x, prec);
            if (len > 1)
                arb_hypgeom_lgamma_jet(res + 1, x, 1, len - 1, prec);
            return;
        }

        if (_arb_hypgeom_lgamma_fast(res, x, prec))
        {
            arb_hypgeom_lgamma_jet(res + 1, x, 1, len - 1, prec);
            return;
        }

        /* the constant term with the others from the same reduction */
        {
            slong r, n, wp, J = len;
            int reflect;
            arb_t z;
            arb_ptr v;

            wp = prec + FLINT_BIT_COUNT(prec) + 2 * FLINT_BIT_COUNT(J);
            _arb_hypgeom_gamma_stirling_choose_param_jet(&reflect, &r, &n, x, 0, 0, len, wp);

            arb_init(z);
            v = _arb_vec_init(len);

            arb_add_ui(z, x, r, wp);
            _arb_hypgeom_gamma_stirling_jet_inner(res, z, 0, len, n, wp);

            if (r != 0)
            {
                _arb_hypgeom_log_rising_ui_jet(v, x, r, 0, len, wp);
                _arb_vec_sub(res, res, v, len, prec);
            }
            else
            {
                _arb_vec_set_round(res, res, len, prec);
            }

            arb_clear(z);
            _arb_vec_clear(v, len);
            return;
        }
    }

    _arb_hypgeom_lgamma_jet_stirling(res, x, j0, len, prec);
}

void
arb_hypgeom_lgamma_jet(arb_ptr res, const arb_t x, slong j0, slong len, slong prec)
{
    arb_t t;

    if (len <= 0)
        return;

    /* (x may alias an entry of res, which is written before x is
       read for the last time) */
    arb_init(t);
    arb_set(t, x);
    _arb_hypgeom_lgamma_jet_noalias(res, t, j0, len, prec);
    arb_clear(t);
}

/* exact x of moderate height as a fraction, if the factorial series
   applies (jmax as in _arb_hypgeom_factorial_series_fmpq_use) */
static int
_arb_hypgeom_exact_fmpq_use(fmpq_t q, const arb_t x, slong j0, slong len, slong prec)
{
    if (prec < 4096 || !arb_is_exact(x) || !arb_is_finite(x) || arb_is_zero(x))
        return 0;

    /* at most about prec/16 bits including the exponent */
    if (arf_bits(arb_midref(x)) > prec / 16 ||
        arf_cmpabs_2exp_si(arb_midref(x), prec / 16) > 0 ||
        arf_cmpabs_2exp_si(arb_midref(x), -prec / 16) < 0)
        return 0;

    arf_get_fmpq(q, arb_midref(x));
    return _arb_hypgeom_factorial_series_fmpq_use_jet(q, j0, len, prec);
}

void
arb_hypgeom_polygamma_ui(arb_t res, ulong m, const arb_t x, slong prec)
{
    if (m == 0)
    {
        arb_digamma(res, x, prec);
        return;
    }

    /* inexact input: the midpoint with a propagated error bound */
    if (!arb_is_exact(x) && !_arb_hypgeom_ball_is_narrow(x, prec) &&
        _arb_hypgeom_polygamma_ball(res, m, x, prec))
        return;

    if (m < (ulong) prec && arb_is_exact(x))
    {
        fmpq_t q;
        int use;
        fmpq_init(q);
        use = _arb_hypgeom_exact_fmpq_use(q, x, m + 1, 1, prec);
        if (use)
            arb_hypgeom_polygamma_fmpq_ui(res, m, q, prec);
        fmpq_clear(q);
        if (use)
            return;
    }

    {
        arb_t t;
        arb_init(t);
        /* psi^(m)(x) = (m+1)! [eps^(m+1)] log Gamma(x + eps) */
        arb_hypgeom_lgamma_jet(res, x, m + 1, 1, prec + 2 * FLINT_BIT_COUNT(m));
        arb_fac_ui(t, m + 1, prec + 2 * FLINT_BIT_COUNT(m));
        arb_mul(res, res, t, prec);
        arb_clear(t);
    }
}

/* whether jets of length len of log Gamma at a non-integer point are best
   computed by arb_hypgeom_lgamma_jet (rather than the power series
   Stirling algorithm of arb_poly) */
slong _arb_hypgeom_lgamma_jet_cutoff_override = 0;

int
_arb_hypgeom_lgamma_jet_use(slong len, slong prec)
{
    slong L;

    if (_arb_hypgeom_lgamma_jet_cutoff_override != 0)
        L = _arb_hypgeom_lgamma_jet_cutoff_override;
    else if (prec <= 64)
        L = 3;
    else if (prec <= 128)
        L = 6;
    else if (prec <= 256)
        L = 12;
    else if (prec <= 512)
        L = 18;
    else if (prec <= 1024)
        L = 48;
    else if (prec <= 2048)
        L = 55;
    else if (prec <= 4096)
        L = 100;
    else
        L = 140;

    return len <= L;
}
