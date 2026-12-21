/*
    Copyright (C) 2013 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5 (Stirling backend)

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "acb/impl.h"

void
acb_digamma(acb_t y, const acb_t x, slong prec)
{
    int reflect;
    slong r, n, wp;
    acb_t t, u, v;

    if (acb_is_real(x))
    {
        arb_digamma(acb_realref(y), acb_realref(x), prec);
        arb_zero(acb_imagref(y));
        return;
    }

    if (!acb_is_finite(x))
    {
        acb_indeterminate(y);
        return;
    }

    /* inexact input: the midpoint with a propagated error bound */
    if (_acb_hypgeom_polygamma_ball(y, 0, x, prec))
        return;

    wp = prec + FLINT_BIT_COUNT(prec);

    /* close to the zero x0 = 1.4616... of psi */
    if (acb_is_exact(x) && arf_cmp_d(arb_midref(acb_realref(x)), 1.2) > 0 &&
        arf_cmp_d(arb_midref(acb_realref(x)), 1.8) < 0 &&
        arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), -2) < 0)
    {
        arb_t c;
        arb_init(c);
        arb_set_str(c, ACB_HYPGEOM_PSI_ZERO_STR, 340);
        wp += _acb_hypgeom_zero_extra_prec(x, c, FLINT_MIN(prec, 320));
        arb_clear(c);
    }

    _acb_hypgeom_gamma_stirling_choose_param_jet(&reflect, &r, &n, x, 1, 1, 1, wp);

    /* near a pole, the factor x + k of the rising factorial is computed
       with cancellation (for exact x, this loses accuracy unnecessarily) */
    if (!reflect && arf_sgn(arb_midref(acb_realref(x))) < 0 && acb_is_exact(x))
    {
        double xd = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
        double yd = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR);
        double d;

        d = xd - floor(xd + 0.5);
        d = sqrt(d * d + yd * yd);
        if (d < 0.25)
            wp += FLINT_MIN(prec, (slong) (-log2(FLINT_MAX(d, 1e-300)) + 1));
    }

    acb_init(t);
    acb_init(u);
    acb_init(v);

    if (reflect)
    {
        /* psi(x) = psi((1-x)+r) - h(1-x,r) - pi*cot(pi*x),
           h(y,r) = sum_{k<r} 1/(y+k) */
        acb_sub_ui(t, x, 1, wp);
        acb_neg(t, t);
        acb_cot_pi(v, x, wp);
        arb_const_pi(acb_realref(u), wp);
        acb_mul_arb(v, v, acb_realref(u), wp);
        if (r != 0)
        {
            _acb_hypgeom_log_rising_ui_jet(u, t, r, 1, 1, wp);
            acb_add(v, v, u, wp);
        }
        acb_add_ui(t, t, r, wp);
        if (wp <= 300)
            acb_gamma_stirling_eval(u, t, n, 1, wp);
        else
            _acb_hypgeom_gamma_stirling_jet_inner(u, t, 1, 1, n, wp);
        acb_sub(y, u, v, prec);
    }
    else
    {
        /* psi(x) = psi(x+r) - h(x,r) */
        acb_add_ui(t, x, r, wp);
        /* at low precision, Horner's rule with less overhead */
        if (wp <= 300)
            acb_gamma_stirling_eval(u, t, n, 1, wp);
        else
            _acb_hypgeom_gamma_stirling_jet_inner(u, t, 1, 1, n, wp);
        if (r != 0)
        {
            _acb_hypgeom_log_rising_ui_jet(v, x, r, 1, 1, wp);
            acb_sub(y, u, v, prec);
        }
        else
        {
            acb_set_round(y, u, prec);
        }
    }

    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}
