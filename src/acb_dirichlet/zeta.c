/*
    Copyright (C) 2016 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpq.h"
#include "acb_poly.h"
#include "acb_dirichlet.h"

static void
acb_zeta_si(acb_t z, slong s, slong prec)
{
    if (s >= 0)
    {
        arb_zeta_ui(acb_realref(z), s, prec);
    }
    else
    {
        arb_bernoulli_ui(acb_realref(z), 1-s, prec);
        arb_div_ui(acb_realref(z), acb_realref(z), 1-s, prec);
        arb_neg(acb_realref(z), acb_realref(z));
    }

    arb_zero(acb_imagref(z));
    return;
}

/* From about here on, the Euler product is faster than Euler-Maclaurin
   summation. The Riemann-Siegel formula is only used below this. */
static int
_acb_dirichlet_zeta_use_euler_product(const acb_t s, slong prec)
{
    arf_t t;
    int res;

    if (!acb_is_finite(s))
        return 0;

    arf_init(t);
    arb_get_lbound_arf(t, acb_realref(s), MAG_BITS);
    res = arf_cmp_d(t, 10 + prec * 0.1) > 0;
    arf_clear(t);
    return res;
}

static void
_acb_dirichlet_zeta(acb_t res, const acb_t s, slong prec)
{
    /* todo: better asymptotic code, and also for hurwitz zeta */
    if (acb_is_int(s) && arf_cmp_si(arb_midref(acb_realref(s)), prec) > 0)
    {
        acb_one(res);
        mag_set_ui_2exp_si(arb_radref(acb_realref(res)), 1, -prec);
    }
    else if (_acb_dirichlet_zeta_use_euler_product(s, prec))
    {
        dirichlet_group_t G;
        dirichlet_char_t chi;

        dirichlet_group_init(G, 1);
        dirichlet_char_init(chi, G);
        acb_dirichlet_l_euler_product(res, s, G, chi, prec + 10);
        dirichlet_char_clear(chi);
        dirichlet_group_clear(G);
    }
    else
    {
        acb_t a;
        acb_init(a);
        acb_one(a);
        _acb_poly_zeta_cpx_series(res, s, a, 0, 1, prec);
        acb_clear(a);
    }
}

/* todo: check efficiency for large negative integers */
void
acb_dirichlet_zeta(acb_t res, const acb_t s, slong prec)
{
    double cutoff;

    if (acb_is_int(s) &&
        arf_cmpabs_2exp_si(arb_midref(acb_realref(s)), FLINT_BITS - 1) < 0)
    {
        acb_zeta_si(res, arf_get_si(arb_midref(acb_realref(s)), ARF_RND_DOWN), prec);
        return;
    }

    if (arb_contains_zero(acb_imagref(s)) && arb_contains_si(acb_realref(s), 1))
    {
        acb_indeterminate(res);
        return;
    }

    /* the approximate functional equation for exact rational numbers
       of small height (dyadic, since s is an acb_t) */
    if (acb_is_exact(s) && arb_is_zero(acb_imagref(s)))
    {
        fmpq_t x;
        int done = 0;

        fmpq_init(x);
        if (_acb_dirichlet_get_small_fmpq(x, s) && _acb_dirichlet_l_fmpq_use_afe(1, x, prec))
        {
            acb_dirichlet_l_fmpq_afe_jet(res, x, NULL, NULL, 0, 1, prec);
            done = acb_is_finite(res);
        }
        fmpq_clear(x);

        if (done)
            return;
    }

    cutoff = 24.0 * prec * sqrt(prec);

    if (arf_cmpabs_d(arb_midref(acb_imagref(s)), cutoff) >= 0 &&
        arf_cmpabs_d(arb_midref(acb_realref(s)), 10 + prec * 0.1) <= 0)
    {
        acb_dirichlet_zeta_rs(res, s, 0, prec);
        return;
    }

    if ((arf_sgn(arb_midref(acb_realref(s))) < 0) &&
        !acb_contains_zero(s))
    {
        acb_t t, u, v;
        slong wp = prec + 6;

        acb_init(t);
        acb_init(u);
        acb_init(v);

        acb_sub_ui(t, s, 1, wp);

        /* 2 * (2pi)^(s-1) */
        arb_const_pi(acb_realref(u), wp);
        acb_mul_2exp_si(u, u, 1);
        acb_pow(u, u, t, wp);
        acb_mul_2exp_si(u, u, 1);

        /* sin(pi*s/2) */
        acb_mul_2exp_si(v, s, -1);
        acb_sin_pi(v, v, wp);
        acb_mul(u, u, v, wp);

        /* gamma(1-s) zeta(1-s) */
        acb_neg(t, t);
        acb_gamma(v, t, wp);
        acb_mul(u, u, v, wp);
        _acb_dirichlet_zeta(v, t, prec);
        acb_mul(res, u, v, prec);

        acb_clear(t);
        acb_clear(u);
        acb_clear(v);
    }
    else
    {
        _acb_dirichlet_zeta(res, s, prec);
    }
}
