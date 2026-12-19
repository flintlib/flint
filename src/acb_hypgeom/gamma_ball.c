/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    Inexact complex input for the gamma function and its relatives, as in
    arb_hypgeom/gamma_ball.c: evaluation at the exact midpoint m and the
    propagated error

      Gamma, 1/Gamma:  |F(m)| (exp(r S_0) - 1),
      log Gamma:       r S_0,
      psi^(n), and the Taylor coefficients psi^(j-1)/j! of log Gamma:
                       r S_(n+1)  (resp. r S_j / j!),

    with r >= |x - m| and S_n >= sup |psi^(n)| on the ball
    (_acb_hypgeom_psi_bound). For a midpoint with real part below -5 the
    reflection formula is evaluated in ball arithmetic, with the reflected
    function value computed as above. For log Gamma, balls that straddle
    the branch cut (-inf, 0] are left to the caller (the function is not
    continuous there).
*/

static slong
_ball_wp(const acb_t x, slong prec)
{
    slong acc = acb_rel_accuracy_bits(x);
    return FLINT_MAX(FLINT_MIN(prec, acc + 20), FLINT_MIN(prec, 30));
}

static void
_ball_rad(mag_t r, const acb_t x)
{
    mag_hypot(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
}

/* whether to use the reflection formula: a midpoint with real part below
   -5, and a radius below 1/16 (for wider balls, the complex products in
   the reflection formula lose more than the Stirling series in ball
   arithmetic) */
static int
_use_reflection(const acb_t x)
{
    mag_t r;
    int res;

    if (arf_cmp_si(arb_midref(acb_realref(x)), -5) >= 0)
        return 0;

    mag_init(r);
    mag_hypot(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
    res = (mag_cmp_2exp_si(r, -4) <= 0);
    mag_clear(r);
    return res ? 1 : -1;
}

static int
_contains_pole(const acb_t x)
{
    return acb_contains_int(x) && !arb_is_positive(acb_realref(x));
}

int
_acb_hypgeom_gamma_ball(acb_t res, const acb_t x, int kind, slong prec)
{
    slong wp;
    acb_t m, t, u;
    mag_t S, r, e;
    int ok = 1;

    if (acb_is_exact(x) || !acb_is_finite(x) || _contains_pole(x))
        return 0;

    if (kind == 2 && !arb_is_zero(acb_imagref(x)) &&
        arb_contains_zero(acb_imagref(x)) && !arb_is_positive(acb_realref(x)))
        return 0;

    wp = _ball_wp(x, prec);

    acb_init(m);
    acb_init(t);
    acb_init(u);
    mag_init(S);
    mag_init(r);
    mag_init(e);

    if (_use_reflection(x) < 0)
    {
        ok = 0;
        goto cleanup;
    }

    if (_use_reflection(x) > 0)
    {
        acb_sub_ui(t, x, 1, wp + 10);
        acb_neg(t, t);

        if (kind == 2)
        {
            /* log Gamma(x) = log pi - log sin(pi x) - log Gamma(1 - x) */
            acb_hypgeom_lgamma(t, t, wp + 10);
            acb_log_sin_pi(u, x, wp + 10);
            acb_add(t, t, u, wp + 10);
            acb_neg(t, t);
            arb_const_pi(acb_realref(u), wp + 10);
            arb_log(acb_realref(u), acb_realref(u), wp + 10);
            arb_add(acb_realref(res), acb_realref(t), acb_realref(u), prec);
            arb_set_round(acb_imagref(res), acb_imagref(t), prec);
        }
        else
        {
            /* Gamma(x) = pi / (sin(pi x) Gamma(1 - x)) */
            acb_hypgeom_gamma(t, t, wp + 10);
            acb_sin_pi(u, x, wp + 10);
            acb_mul(t, t, u, wp + 10);
            arb_const_pi(acb_realref(u), wp + 10);
            arb_zero(acb_imagref(u));
            if (kind == 0)
                acb_div(res, u, t, prec);
            else
                acb_div(res, t, u, prec);
        }

        goto cleanup;
    }

    _acb_hypgeom_psi_bound(S, x, 0);

    if (mag_is_inf(S))
    {
        ok = 0;
        goto cleanup;
    }

    acb_get_mid(m, x);
    if (kind == 0)
        acb_hypgeom_gamma(t, m, wp);
    else if (kind == 1)
        acb_hypgeom_rgamma(t, m, wp);
    else
        acb_hypgeom_lgamma(t, m, wp);

    _ball_rad(r, x);
    mag_mul(e, S, r);

    if (mag_cmp_2exp_si(e, -4) <= 0)
    {
        /* |F(z) - F(m)| <= |F(m)| (exp(|L|) - 1), |L| <= r S */
        if (kind != 2)
        {
            mag_expm1(e, e);
            acb_get_mag(S, t);
            mag_mul(e, e, S);
        }
        acb_add_error_mag(t, e);
    }
    else
    {
        /* wide ball: also |F(z) - F(m)| <= |F(m)| (exp(sup Re L) + 1),
           with the sharper bounds for Re L and Im L */
        mag_t up, dn, im;
        mag_init(up);
        mag_init(dn);
        mag_init(im);

        _acb_hypgeom_lgamma_diff_bound(up, dn, im, x);

        if (kind == 2)
        {
            if (mag_cmp(dn, up) > 0)
                mag_swap(dn, up);
            if (mag_cmp(up, e) > 0)
                mag_set(up, e);
            if (mag_cmp(im, e) > 0)
                mag_set(im, e);
            arb_add_error_mag(acb_realref(t), up);
            arb_add_error_mag(acb_imagref(t), im);
        }
        else
        {
            mag_expm1(e, e);
            mag_exp(up, kind == 0 ? up : dn);
            mag_one(dn);
            mag_add(up, up, dn);
            if (mag_cmp(up, e) < 0)
                mag_swap(up, e);
            acb_get_mag(S, t);
            mag_mul(e, e, S);
            acb_add_error_mag(t, e);
        }

        mag_clear(up);
        mag_clear(dn);
        mag_clear(im);
    }

    acb_set_round(res, t, prec);

cleanup:
    acb_clear(m);
    acb_clear(t);
    acb_clear(u);
    mag_clear(S);
    mag_clear(r);
    mag_clear(e);
    return ok;
}

int
_acb_hypgeom_polygamma_ball(acb_t res, ulong n, const acb_t x, slong prec)
{
    slong wp;
    acb_t m, t, u;
    mag_t S, r;
    int ok = 1;

    if (acb_is_exact(x) || !acb_is_finite(x) || _contains_pole(x))
        return 0;

    wp = _ball_wp(x, prec);

    acb_init(m);
    acb_init(t);
    acb_init(u);
    mag_init(S);
    mag_init(r);

    if (_use_reflection(x) < 0)
    {
        ok = 0;
        goto cleanup;
    }

    if (_use_reflection(x) > 0)
    {
        /* psi^(n)(x) = (-1)^n psi^(n)(1-x) - pi n! [t^n] cot(pi (x + t)) */
        acb_sub_ui(t, x, 1, wp + 10);
        acb_neg(t, t);
        if (n == 0)
            acb_digamma(t, t, wp + 10);
        else
            acb_hypgeom_polygamma_ui(t, n, t, wp + 10);
        if (n & 1)
            acb_neg(t, t);

        if (n == 0)
        {
            acb_cot_pi(u, x, wp + 10);
        }
        else
        {
            acb_ptr v = _acb_vec_init(n + 3);
            acb_set(v, x);
            acb_one(v + 1);
            _acb_poly_cot_pi_series(v + 2, v, 2, n + 1, wp + 10);
            acb_swap(u, v + 2 + n);
            arb_fac_ui(acb_realref(m), n, wp + 10);
            acb_mul_arb(u, u, acb_realref(m), wp + 10);
            _acb_vec_clear(v, n + 3);
        }

        arb_const_pi(acb_realref(m), wp + 10);
        acb_mul_arb(u, u, acb_realref(m), wp + 10);
        acb_sub(res, t, u, prec);
        goto cleanup;
    }

    _acb_hypgeom_psi_diff_bound(S, x, n);

    if (mag_is_inf(S))
    {
        ok = 0;
        goto cleanup;
    }

    acb_get_mid(m, x);
    if (n == 0)
        acb_digamma(t, m, wp);
    else
        acb_hypgeom_polygamma_ui(t, n, m, wp);

    acb_add_error_mag(t, S);
    acb_set_round(res, t, prec);

cleanup:
    acb_clear(m);
    acb_clear(t);
    acb_clear(u);
    mag_clear(S);
    mag_clear(r);
    return ok;
}

int
_acb_hypgeom_lgamma_jet_ball(acb_ptr res, const acb_t x, slong j0, slong len, slong prec)
{
    slong wp, i, J = j0 + len;
    acb_t m, t;
    acb_ptr u, v;
    mag_t S, r, d;
    int ok = 1;

    if (acb_is_exact(x) || !acb_is_finite(x) || j0 < 1 || _contains_pole(x))
        return 0;

    wp = _ball_wp(x, prec);

    acb_init(m);
    acb_init(t);
    mag_init(S);
    mag_init(r);
    mag_init(d);
    u = _acb_vec_init(J + 2);
    v = _acb_vec_init(J + 2);

    if (_use_reflection(x) < 0)
    {
        ok = 0;
        goto cleanup;
    }

    if (_use_reflection(x) > 0)
    {
        acb_sub_ui(t, x, 1, wp + 10);
        acb_neg(t, t);
        acb_hypgeom_lgamma_jet(u, t, j0, len, wp + 10);

        acb_set(v, x);
        acb_one(v + 1);
        _acb_poly_cot_pi_series(v + 2, v, 2, J - 1, wp + 10);
        acb_const_pi(t, wp + 10);

        for (i = 0; i < len; i++)
        {
            slong j = j0 + i;
            if (j & 1)
                acb_neg(u + i, u + i);
            acb_mul(m, v + 2 + j - 1, t, wp + 10);
            acb_div_ui(m, m, j, wp + 10);
            acb_add(u + i, u + i, m, wp + 10);
            acb_neg(u + i, u + i);
            acb_set_round(res + i, u + i, prec);
        }
        goto cleanup;
    }

    acb_get_mid(m, x);
    _ball_rad(r, x);
    acb_hypgeom_lgamma_jet(u, m, j0, len, wp);

    for (i = 0; i < len; i++)
    {
        slong j = j0 + i;

        _acb_hypgeom_psi_diff_bound(S, x, j - 1);
        if (mag_is_inf(S))
        {
            ok = 0;
            break;
        }
        mag_rfac_ui(d, j);
        mag_mul(S, S, d);
        acb_add_error_mag(u + i, S);
        acb_set_round(res + i, u + i, prec);
    }

cleanup:
    acb_clear(m);
    acb_clear(t);
    mag_clear(S);
    mag_clear(r);
    mag_clear(d);
    _acb_vec_clear(u, J + 2);
    _acb_vec_clear(v, J + 2);
    return ok;
}
