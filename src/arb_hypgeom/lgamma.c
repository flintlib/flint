/*
    Copyright (C) 2021 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb.h"
#include "acb_hypgeom/impl.h"

void
_arb_hypgeom_lgamma_stirling(arb_t y, const arb_t x, slong prec)
{
    int reflect;
    slong r, n, wp;
    arb_t t, u;
    double acc;

    /* todo: for large x (if exact or accurate enough), increase precision */
    acc = arb_rel_accuracy_bits(x);
    acc = FLINT_MAX(acc, 0);
    wp = FLINT_MIN(prec, acc + 20);
    wp = FLINT_MAX(wp, 2);
    wp = wp + FLINT_BIT_COUNT(wp);

    arb_hypgeom_gamma_stirling_choose_param(&reflect, &r, &n, x, 0, 0, wp);

    arb_init(t);
    arb_init(u);

    /* log(gamma(x)) = log(gamma(x+r)) - log(rf(x,r)) */
    arb_init(t);
    arb_init(u);

    arb_add_ui(t, x, r, wp);
    arb_hypgeom_gamma_stirling_inner(u, t, n, wp);
    arb_hypgeom_rising_ui_rec(t, x, r, wp);
    arb_log(t, t, wp);
    arb_sub(y, u, t, prec);

    arb_clear(t);
    arb_clear(u);
}

/* the exact arguments that arb_hypgeom_gamma_exact passes to
   arb_hypgeom_gamma_fmpq (see there) */
static int
_arb_hypgeom_lgamma_exact(arb_t res, const arb_t x, slong prec)
{
    const arf_struct * mid = arb_midref(x);

    if (arb_is_exact(x) && !arf_is_special(mid) &&
        arf_cmpabs_2exp_si(mid, prec) < 0 &&
        (arf_is_int_2exp_si(mid, -2) || (prec > 1000 && arf_is_int_2exp_si(mid, -_arb_hypgeom_gamma_exact_frac_bits(mid, prec)))))
    {
        fmpq_t a;
        fmpq_init(a);
        arf_get_fmpq(a, mid);
        arb_hypgeom_lgamma_fmpq(res, a, prec);
        fmpq_clear(a);
        return 1;
    }

    return 0;
}

/* log Gamma(x) for x > 0 by any method other than the generic Stirling
   series and arb_hypgeom_lgamma_fmpq; returns 0 if none applies */
static int
_arb_hypgeom_lgamma_fast_inexact(arb_t res, const arb_t x, slong prec)
{
    arb_t t;
    int success;

    /* (for a wide ball, the enclosure of Gamma may contain 0; x is still
       needed then, also when it is aliased with res) */
    arb_init(t);
    success = arb_hypgeom_gamma_taylor(t, x, 0, prec) && arb_is_positive(t);
    if (success)
        arb_log(res, t, prec);
    arb_clear(t);

    if (success)
        return 1;

    if (_arb_hypgeom_gamma_ball(res, x, 2, prec))
        return 1;

    if (_arb_hypgeom_gamma_bsgs_dispatch(res, x, 2, prec))
        return 1;

    if (_arb_hypgeom_gamma_saddle_bgs_dispatch(res, x, 2, prec))
        return 1;

    return 0;
}

/* log Gamma(x) for x > 0 by any method other than the generic Stirling
   series; returns 0 if none applies */
int
_arb_hypgeom_lgamma_fast(arb_t res, const arb_t x, slong prec)
{
    return _arb_hypgeom_lgamma_exact(res, x, prec) ||
        _arb_hypgeom_lgamma_fast_inexact(res, x, prec);
}

void
arb_hypgeom_lgamma(arb_t res, const arb_t x, slong prec)
{
    if (!arb_is_positive(x) || !arb_is_finite(x))
    {
        arb_indeterminate(res);
        return;
    }

    /* arb_hypgeom_lgamma_fmpq handles the zeros at 1 and 2 itself */
    if (_arb_hypgeom_lgamma_exact(res, x, prec))
        return;

    /* close to the zeros at 1 and 2, the absolute error of the methods
       is relative to |x - 1| or |x - 2| */
    if (arb_is_exact(x) && arf_cmp_d(arb_midref(x), 0.7) > 0 && arf_cmp_d(arb_midref(x), 2.3) < 0)
    {
        slong extra;
        acb_t z;
        arb_t c;

        acb_init(z);
        arb_init(c);
        acb_set_arb(z, x);
        arb_set_ui(c, arf_cmp_d(arb_midref(x), 1.5) < 0 ? 1 : 2);
        extra = _acb_hypgeom_zero_extra_prec(z, c, prec);
        acb_clear(z);
        arb_clear(c);

        if (extra > 0)
        {
            if (!_arb_hypgeom_lgamma_fast(res, x, prec + extra))
                _arb_hypgeom_lgamma_stirling(res, x, prec + extra);
            arb_set_round(res, res, prec);
            return;
        }
    }

    if (_arb_hypgeom_lgamma_fast_inexact(res, x, prec))
        return;

    _arb_hypgeom_lgamma_stirling(res, x, prec);
}
