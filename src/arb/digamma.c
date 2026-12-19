/*
    Copyright (C) 2013 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5 (Gauss's formula, Stirling backend)

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpq.h"
#include "arb.h"
#include "arb/impl.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb.h"
#include "acb_hypgeom/impl.h"

void
arb_digamma(arb_t y, const arb_t x, slong prec)
{
    int reflect;
    slong r, n, wp;
    arb_t t, u, v;

    /* inexact input: the midpoint with a propagated error bound */
    if (!arb_is_exact(x) && !_arb_hypgeom_ball_is_narrow(x, prec) &&
        _arb_hypgeom_polygamma_ball(y, 0, x, prec))
        return;

    if (arb_is_exact(x))
    {
        const arf_struct * mid = arb_midref(x);

        if (arf_is_special(mid))
        {
            arb_indeterminate(y);
            return;
        }
        else if (arf_is_int(mid))
        {
            if (arf_sgn(mid) < 0)
            {
                arb_indeterminate(y);
                return;
            }
            else if (arf_cmpabs_ui(mid, 30 + prec / 2) < 0)
            {
                fmpq_t h;

                arb_init(t);
                fmpq_init(h);

                fmpq_harmonic_ui(h, arf_get_si(mid, ARF_RND_DOWN) - 1);
                arb_set_fmpq(y, h, prec + 2);
                arb_const_euler(t, prec + 2);
                arb_sub(y, y, t, prec);

                arb_clear(t);
                fmpq_clear(h);

                return;
            }
        }
        else if (arf_is_int_2exp_si(mid, -5) && arf_cmpabs_2exp_si(mid, 30) < 0)
        {
            /* a dyadic with a small denominator: Gauss's digamma theorem */
            fmpq_t a;
            int success;

            fmpq_init(a);
            arf_get_fmpq(a, mid);
            success = _arb_hypgeom_digamma_fmpq_gauss(y, a, prec);
            fmpq_clear(a);

            if (success)
                return;
        }

        /* other dyadics of moderate height: factorial series */
        if (prec >= 4096 && arf_bits(mid) <= prec / 16 &&
            arf_cmpabs_2exp_si(mid, prec / 16) < 0 && arf_cmpabs_2exp_si(mid, -prec / 16) > 0)
        {
            fmpq_t a;
            int use;

            fmpq_init(a);
            arf_get_fmpq(a, mid);
            use = !fmpz_is_one(fmpq_denref(a)) && _arb_hypgeom_factorial_series_fmpq_use(a, 0, prec);
            if (use)
                _arb_hypgeom_digamma_fmpq_factorial(y, a, prec);
            fmpq_clear(a);

            if (use)
                return;
        }

        /* large dyadics at very high precision: saddle-point jet */
        if (prec >= 500000 && arf_sgn(mid) > 0 && arf_bits(mid) <= 200 &&
            arf_cmpabs_2exp_si(mid, FLINT_BIT_COUNT(prec) + 4) > 0)
        {
            fmpq_t a;
            int use;

            fmpq_init(a);
            arf_get_fmpq(a, mid);
            use = _arb_hypgeom_digamma_fmpq_saddle_use(a, prec) &&
                _arb_hypgeom_digamma_fmpq_saddle(y, a, prec);
            fmpq_clear(a);

            if (use)
                return;
        }
    }

    wp = prec + FLINT_BIT_COUNT(prec);

    /* close to the zero x0 = 1.4616... the absolute error of the methods
       is relative to |x - x0| */
    if (arb_is_exact(x) && arf_cmp_d(arb_midref(x), 1.2) > 0 && arf_cmp_d(arb_midref(x), 1.8) < 0)
    {
        acb_t z;
        arb_t c;
        acb_init(z);
        arb_init(c);
        acb_set_arb(z, x);
        arb_set_str(c, ACB_HYPGEOM_PSI_ZERO_STR, 340);
        wp += _acb_hypgeom_zero_extra_prec(z, c, FLINT_MIN(prec, 320));
        acb_clear(z);
        arb_clear(c);
    }

    _arb_hypgeom_gamma_stirling_choose_param_jet(&reflect, &r, &n, x, 1, 1, 1, wp);

    /* near a pole, the factor x + k of the rising factorial is computed
       with cancellation (for exact x, this loses accuracy unnecessarily) */
    if (!reflect && arf_sgn(arb_midref(x)) < 0 && arb_is_exact(x))
    {
        double xd = arf_get_d(arb_midref(x), ARF_RND_NEAR), d;

        d = fabs(xd - floor(xd + 0.5));
        if (d < 0.25)
            wp += FLINT_MIN(prec, (slong) (-log2(FLINT_MAX(d, 1e-300)) + 1));
    }

    arb_init(t);
    arb_init(u);
    arb_init(v);

    /* at low precision, Horner's rule with less overhead */
    if (wp <= 300)
    {
        if (reflect)
        {
            arb_sub_ui(t, x, 1, wp);
            arb_neg(t, t);
            arb_cot_pi(v, x, wp);
            arb_const_pi(u, wp);
            arb_mul(v, v, u, wp);
            if (r != 0)
            {
                _arb_hypgeom_log_rising_ui_jet(u, t, r, 1, 1, wp);
                arb_add(v, v, u, wp);
            }
            arb_add_ui(t, t, r, wp);
            arb_gamma_stirling_eval(u, t, n, 1, wp);
            arb_sub(y, u, v, prec);
        }
        else
        {
            arb_add_ui(t, x, r, wp);
            arb_gamma_stirling_eval(u, t, n, 1, wp);
            if (r != 0)
            {
                _arb_hypgeom_log_rising_ui_jet(t, x, r, 1, 1, wp);
                arb_sub(y, u, t, prec);
            }
            else
            {
                arb_set_round(y, u, prec);
            }
        }
    }
    else if (reflect)
    {
        /* psi(x) = psi((1-x)+r) - h(1-x,r) - pi*cot(pi*x),
           h(y,r) = sum_{k<r} 1/(y+k) */
        arb_sub_ui(t, x, 1, wp);
        arb_neg(t, t);
        arb_cot_pi(v, x, wp);
        arb_const_pi(u, wp);
        arb_mul(v, v, u, wp);
        if (r != 0)
        {
            _arb_hypgeom_log_rising_ui_jet(u, t, r, 1, 1, wp);
            arb_add(v, v, u, wp);
        }
        arb_add_ui(t, t, r, wp);
        _arb_hypgeom_gamma_stirling_jet_inner(u, t, 1, 1, n, wp);
        arb_sub(y, u, v, prec);
    }
    else
    {
        /* psi(x) = psi(x+r) - h(x,r) */
        arb_add_ui(t, x, r, wp);
        _arb_hypgeom_gamma_stirling_jet_inner(u, t, 1, 1, n, wp);
        if (r != 0)
        {
            _arb_hypgeom_log_rising_ui_jet(v, x, r, 1, 1, wp);
            arb_sub(y, u, v, prec);
        }
        else
        {
            arb_set_round(y, u, prec);
        }
    }

    arb_clear(t);
    arb_clear(u);
    arb_clear(v);
}
