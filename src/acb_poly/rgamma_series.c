/*
    Copyright (C) 2013 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5 (jet dispatch)

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "arb_poly.h"
#include "acb_poly.h"
#include "acb_poly/impl.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

void
_acb_poly_rgamma_series(acb_ptr res, acb_srcptr h, slong hlen, slong len, slong prec)
{
    int reflect;
    slong i, rflen, r, n, wp;
    acb_ptr t, u, v;
    acb_struct f[2];

    hlen = FLINT_MIN(hlen, len);

    if (hlen == 1)
    {
        acb_rgamma(res, h, prec);
        _acb_vec_zero(res + 1, len - 1);
        return;
    }

    /* use real code for real input */
    if (_acb_vec_is_real(h, hlen))
    {
        arb_ptr tmp = _arb_vec_init(len);
        for (i = 0; i < hlen; i++)
            arb_set(tmp + i, acb_realref(h + i));
        _arb_poly_rgamma_series(tmp, tmp, hlen, len, prec);
        for (i = 0; i < len; i++)
            acb_set_arb(res + i, tmp + i);
        _arb_vec_clear(tmp, len);
        return;
    }

    wp = prec + FLINT_BIT_COUNT(prec);

    t = _acb_vec_init(len);
    u = _acb_vec_init(len);
    v = _acb_vec_init(len);
    acb_init(f);
    acb_init(f + 1);

    if (!(acb_contains_int(h) && !arb_is_positive(acb_realref(h))) && _acb_hypgeom_lgamma_jet_use(len, prec))
    {
        /* rgamma(h + eps) = rgamma(h) exp(-sum_(j>=1) [eps^j] log Gamma(h + eps) eps^j);
           close to a pole -k, where the exponential would cancel,
           rgamma(h + eps) = (h + eps)_(k+1) rgamma(h + k + 1 + eps) */
        slong k1 = 0;

        if (arf_cmp_d(arb_midref(acb_realref(h)), 0.5) < 0 &&
            arf_cmp_si(arb_midref(acb_realref(h)), -64) > 0 &&
            arf_cmpabs_2exp_si(arb_midref(acb_imagref(h)), -3) < 0)
        {
            /* within 1/8 of the pole */
            acb_set_si(f, arf_get_si(arb_midref(acb_realref(h)), ARF_RND_NEAR));
            acb_sub(f, h, f, MAG_BITS);
            if (arf_cmpabs_2exp_si(arb_midref(acb_realref(f)), -3) < 0)
                k1 = 1 - arf_get_si(arb_midref(acb_realref(h)), ARF_RND_NEAR);
        }

        acb_add_ui(f + 1, h, k1, wp);
        acb_zero(t);
        acb_hypgeom_lgamma_jet(t + 1, f + 1, 1, len - 1, wp);
        _acb_vec_neg(t, t, len);
        _acb_poly_exp_series(u, t, len, len, wp);
        acb_rgamma(f, f + 1, wp);
        _acb_vec_scalar_mul(v, u, len, f, wp);

        /* times (h + eps)_(k1), one linear factor at a time */
        if (k1 > 0)
        {
            slong j, i;
            for (j = k1 - 1; j >= 0; j--)
            {
                acb_add_si(f, h, j, wp);
                for (i = len - 1; i >= 1; i--)
                {
                    acb_mul(u, v + i, f, wp);
                    acb_add(v + i, u, v + i - 1, wp);
                }
                acb_mul(v, v, f, wp);
            }
        }
    }
    else
    {
        /* otherwise use Stirling series */
        acb_hypgeom_gamma_stirling_choose_param(&reflect, &r, &n, h, 1, 0, wp);

        /* rgamma(h) = (gamma(1-h+r) sin(pi h)) / (rf(1-h, r) * pi), h = h0 + t*/
        if (reflect)
        {
            /* u = gamma(r+1-h) */
            acb_sub_ui(f, h, r + 1, wp);
            acb_neg(f, f);
            _acb_poly_gamma_stirling_eval(t, f, n, len, wp);
            _acb_poly_exp_series(u, t, len, len, wp);
            for (i = 1; i < len; i += 2)
                acb_neg(u + i, u + i);

            /* v = sin(pi x) */
            acb_set(f, h);
            acb_one(f + 1);
            _acb_poly_sin_pi_series(v, f, 2, len, wp);

            _acb_poly_mullow(t, u, len, v, len, len, wp);

            /* rf(1-h,r) * pi */
            if (r == 0)
            {
                acb_const_pi(u, wp);
                _acb_vec_scalar_div(v, t, len, u, wp);
            }
            else
            {
                acb_sub_ui(f, h, 1, wp);
                acb_neg(f, f);
                acb_set_si(f + 1, -1);
                rflen = FLINT_MIN(len, r + 1);
                _acb_poly_rising_ui_series(v, f, FLINT_MIN(2, len), r, rflen, wp);
                acb_const_pi(u, wp);
                _acb_vec_scalar_mul(v, v, rflen, u, wp);

                /* divide by rising factorial */
                /* TODO: might better to use div_series, when it has a good basecase */
                _acb_poly_inv_series(u, v, rflen, len, wp);
                _acb_poly_mullow(v, t, len, u, len, len, wp);
            }
        }
        else
        {
            /* rgamma(h) = rgamma(h+r) rf(h,r) */
            if (r == 0)
            {
                acb_add_ui(f, h, r, wp);
                _acb_poly_gamma_stirling_eval(t, f, n, len, wp);
                _acb_vec_neg(t, t, len);
                _acb_poly_exp_series(v, t, len, len, wp);
            }
            else
            {
                acb_set(f, h);
                acb_one(f + 1);
                rflen = FLINT_MIN(len, r + 1);
                _acb_poly_rising_ui_series(t, f, FLINT_MIN(2, len), r, rflen, wp);

                acb_add_ui(f, h, r, wp);
                _acb_poly_gamma_stirling_eval(v, f, n, len, wp);
                _acb_vec_neg(v, v, len);
                _acb_poly_exp_series(u, v, len, len, wp);

                _acb_poly_mullow(v, u, len, t, rflen, len, wp);
            }
        }
    }

    /* compose with nonconstant part */
    acb_zero(t);
    _acb_vec_set(t + 1, h + 1, hlen - 1);
    _acb_poly_compose_series(res, v, len, t, hlen, len, prec);

    acb_clear(f);
    acb_clear(f + 1);
    _acb_vec_clear(t, len);
    _acb_vec_clear(u, len);
    _acb_vec_clear(v, len);
}

void
acb_poly_rgamma_series(acb_poly_t res, const acb_poly_t f, slong n, slong prec)
{
    if (f->length == 0 || n == 0)
    {
        acb_poly_zero(res);
    }
    else
    {
        acb_poly_fit_length(res, n);
        _acb_poly_rgamma_series(res->coeffs, f->coeffs, f->length, n, prec);
        _acb_poly_set_length(res, n);
        _acb_poly_normalise(res);
    }
}
