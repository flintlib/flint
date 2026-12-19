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
#include "arb_poly.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb_hypgeom/impl.h"

/*
    Inexact input for the gamma function and its relatives: the function is
    evaluated at the (exact) midpoint m of x, and the radius r of x is
    propagated by mag bounds instead of ball arithmetic, which suffers from
    the dependency problem (in the Stirling formula, in the argument
    reduction and in the reflection formula):

      Gamma, 1/Gamma:  |F(x) - F(m)| <= |F(m)| (exp(r S_0) - 1),
      log Gamma:       |F(x) - F(m)| <= r S_0,
      psi^(n):         |F(x) - F(m)| <= r S_(n+1),

    with S_n >= sup |psi^(n)| over the ball (_acb_hypgeom_psi_bound, or for
    x > 0 and n = 0 the endpoint values of psi, since |psi| has its
    maximum at an endpoint). Wide intervals, or intervals close to the
    minimum x0 = 1.4616... of Gamma on (0, inf), use monotonicity: Gamma,
    1/Gamma and log Gamma are monotone on (0, x0] and [x0, inf), psi on
    every interval free of poles, and psi^(n) on (0, inf).

    For a midpoint below -5, the reflection formula is evaluated in ball
    arithmetic, with the reflected function value computed tightly as
    above.

    The midpoint is evaluated at the working precision
    min(prec, acc + 20) where acc is the relative accuracy of x (as in the
    Stirling series code), so that the rounding error is typically
    2^-15 or less of the propagated error.
*/

#define GAMMA_X0_STR "1.4616321449683623412626595423257213284681962040064463512959884085987864403538018102430749927337255927"

static slong
_ball_wp(const arb_t x, slong prec)
{
    slong acc = arb_rel_accuracy_bits(x);
    return FLINT_MAX(FLINT_MIN(prec, acc + 20), FLINT_MIN(prec, 30));
}

/* use monotonicity (two evaluations) rather than the derivative bound */
static int
_ball_is_wide(const arb_t x)
{
    mag_t t;
    int wide;
    mag_init(t);
    arb_get_mag_lower(t, x);
    mag_mul_2exp_si(t, t, -6);
    wide = (mag_cmp(arb_radref(x), t) > 0);
    mag_clear(t);
    return wide;
}

/* res = union of F(a), F(b) (and F(x0) if c = 1), for the endpoints a, b */
/* outward-rounded endpoints; exact endpoints could need a huge number of
   bits when the exponents of the midpoint and the radius are far apart */
static void
_ball_endpoints(arf_t a, arf_t b, const arb_t x, slong prec)
{
    arb_get_lbound_arf(a, x, prec + 64);
    arb_get_ubound_arf(b, x, prec + 64);
}

/* the midpoint evaluation is for moderate arguments; huge ones (where the
   exponent itself is large) are left to the ball algorithms */
static int
_ball_is_huge(const arb_t x, slong prec)
{
    return arf_cmpabs_2exp_si(arb_midref(x), FLINT_MAX(prec, 64) + 64) > 0;
}

/* product (or quotient, if div is set) of balls in interval form, which
   is tighter than midpoint-radius multiplication for wide balls; falls
   back to ball arithmetic if a factor contains zero */
static void
_arb_mul_div_interval(arb_t res, const arb_t a, const arb_t b, int div, slong prec)
{
    arf_t alo, ahi, blo, bhi, t, lo, hi;
    int i;

    if (arb_contains_zero(a) || arb_contains_zero(b) || !arb_is_finite(a) || !arb_is_finite(b))
    {
        if (div)
            arb_div(res, a, b, prec);
        else
            arb_mul(res, a, b, prec);
        return;
    }

    arf_init(alo); arf_init(ahi); arf_init(blo); arf_init(bhi);
    arf_init(t); arf_init(lo); arf_init(hi);

    arb_get_lbound_arf(alo, a, prec);
    arb_get_ubound_arf(ahi, a, prec);
    arb_get_lbound_arf(blo, b, prec);
    arb_get_ubound_arf(bhi, b, prec);

    for (i = 0; i < 4; i++)
    {
        arf_srcptr u = (i & 1) ? ahi : alo;
        arf_srcptr v = (i & 2) ? bhi : blo;

        if (div)
            arf_div(t, u, v, prec, ARF_RND_FLOOR);
        else
            arf_mul(t, u, v, prec, ARF_RND_FLOOR);
        if (i == 0 || arf_cmp(t, lo) < 0)
            arf_set(lo, t);

        if (div)
            arf_div(t, u, v, prec, ARF_RND_CEIL);
        else
            arf_mul(t, u, v, prec, ARF_RND_CEIL);
        if (i == 0 || arf_cmp(t, hi) > 0)
            arf_set(hi, t);
    }

    arb_set_interval_arf(res, lo, hi, prec);

    arf_clear(alo); arf_clear(ahi); arf_clear(blo); arf_clear(bhi);
    arf_clear(t); arf_clear(lo); arf_clear(hi);
}

static void
_gamma_kind(arb_t res, const arb_t x, int kind, slong prec)
{
    if (kind == 0)
        arb_hypgeom_gamma(res, x, prec);
    else if (kind == 1)
        arb_hypgeom_rgamma(res, x, prec);
    else
        arb_hypgeom_lgamma(res, x, prec);
}

int
_arb_hypgeom_gamma_ball(arb_t res, const arb_t x, int kind, slong prec)
{
    slong wp;
    arb_t m, t, u;
    mag_t S, e;
    int ok = 1;

    if (arb_is_exact(x) || !arb_is_finite(x) || _ball_is_huge(x, prec))
        return 0;

    if (kind == 2 && !arb_is_positive(x))
        return 0;

    if (arb_contains_int(x) && !arb_is_positive(x))
        return 0;

    wp = _ball_wp(x, prec);

    arb_init(m);
    arb_init(t);
    arb_init(u);
    mag_init(S);
    mag_init(e);

    if (arf_cmp_si(arb_midref(x), -5) < 0)
    {
        /* Gamma(x) = pi / (sin(pi x) Gamma(1-x)) */
        arb_sub_ui(t, x, 1, wp + 10);
        arb_neg(t, t);
        arb_hypgeom_gamma(t, t, wp + 10);
        arb_sin_pi(u, x, wp + 10);
        _arb_mul_div_interval(t, t, u, 0, wp + 10);
        arb_const_pi(u, wp + 10);
        if (kind == 0)
            _arb_mul_div_interval(res, u, t, 1, prec);
        else
            _arb_mul_div_interval(res, t, u, 1, prec);
    }
    else if (arb_is_positive(x))
    {
        arb_t x0;
        arf_t a, b;
        int mono;

        arb_init(x0);
        arf_init(a);
        arf_init(b);
        arb_set_str(x0, GAMMA_X0_STR, 340);
        _ball_endpoints(a, b, x, wp);

        /* close to x0, where psi vanishes, or wide: monotonicity */
        arb_sub(t, x, x0, 30);
        mono = _ball_is_wide(x) || arf_cmpabs_2exp_si(arb_midref(t), -4) < 0;

        if (!mono)
        {
            /* |psi| has its maximum on [a, b] at an endpoint */
            arb_set_arf(t, a);
            arb_digamma(t, t, 40);
            arb_get_mag(S, t);
            arb_set_arf(t, b);
            arb_digamma(t, t, 40);
            arb_get_mag(e, t);
            if (mag_cmp(e, S) > 0)
                mag_swap(e, S);

            /* the error |F| (exp(r S) - 1) is pessimistic once r S is not
               small */
            mag_mul(e, S, arb_radref(x));
            if (mag_cmp_2exp_si(e, -6) > 0)
                mono = 1;
        }

        if (mono)
        {
            /* monotone on (0, x0] and [x0, inf) */
            mag_zero(S);

            arb_set_arf(t, a);
            _gamma_kind(t, t, kind, prec + 10);
            arb_set_arf(u, b);
            _gamma_kind(u, u, kind, prec + 10);
            arb_union(t, t, u, prec + 10);

            if (arb_overlaps(x, x0))
            {
                /* the minimum at x0 in [a, b] (x0 itself is not needed):
                   for t >= a, |psi(t)| <= C |t - x0| with
                   C = psi'(a) <= 1/a^2 + 1/a, so
                   |log Gamma(x0) - log Gamma(a)| <= C w^2, w = b - a;
                   extend the enclosure by the corresponding amount */
                mag_t C, w2, g;
                mag_init(C);
                mag_init(w2);
                mag_init(g);
                arf_get_mag_lower(C, a);
                mag_inv(C, C);
                mag_mul(w2, C, C);
                mag_add(C, C, w2);
                arf_sub(b, b, a, MAG_BITS, ARF_RND_UP);
                arf_get_mag(w2, b);
                mag_mul(w2, w2, w2);
                mag_mul(C, C, w2);   /* e = C w^2 */

                if (kind == 2)
                {
                    arb_add_error_mag(t, C);
                }
                else
                {
                    /* Gamma(x0) >= Gamma(a) exp(-e) >= Gamma(a) (1 - e),
                       1/Gamma(x0) <= exp(e) / Gamma(a) <= (1 + 2e) / Gamma(a)
                       for e <= 1 */
                    if (mag_cmp_2exp_si(C, 0) > 0)
                        mag_inf(C);
                    mag_mul_2exp_si(C, C, 1);
                    arb_get_mag(g, t);
                    mag_mul(C, C, g);
                    arb_add_error_mag(t, C);
                }

                mag_clear(C);
                mag_clear(w2);
                mag_clear(g);
            }

            arb_set_round(res, t, prec);
        }

        arb_clear(x0);
        arf_clear(a);
        arf_clear(b);
    }
    else
    {
        acb_t z;
        acb_init(z);
        acb_set_arb(z, x);
        _acb_hypgeom_psi_bound(S, z, 0);
        acb_clear(z);

        if (mag_is_inf(S))
            ok = 0;
    }

    if (ok && !mag_is_zero(S))
    {
        /* evaluation at the midpoint plus the propagated error */
        arf_set(arb_midref(m), arb_midref(x));
        _gamma_kind(t, m, kind, wp);

        mag_mul(e, S, arb_radref(x));
        if (kind == 2)
        {
            arb_add_error_mag(t, e);
        }
        else
        {
            mag_expm1(e, e);

            if (mag_cmp_2exp_si(e, -4) > 0 && !arb_is_positive(x))
            {
                /* wide ball between poles: also |F(m)| (exp(sup Re L) + 1),
                   with the pole factors bounded directly */
                mag_t up, dn, im;
                acb_t z;
                mag_init(up);
                mag_init(dn);
                mag_init(im);
                acb_init(z);
                acb_set_arb(z, x);
                _acb_hypgeom_lgamma_diff_bound(up, dn, im, z);
                mag_exp(up, kind == 0 ? up : dn);
                mag_one(dn);
                mag_add(up, up, dn);
                if (mag_cmp(up, e) < 0)
                    mag_swap(up, e);
                mag_clear(up);
                mag_clear(dn);
                mag_clear(im);
                acb_clear(z);
            }

            arb_get_mag(S, t);
            mag_mul(e, e, S);
            arb_add_error_mag(t, e);
        }

        arb_set_round(res, t, prec);
    }

    arb_clear(m);
    arb_clear(t);
    arb_clear(u);
    mag_clear(S);
    mag_clear(e);
    return ok;
}

/* the distance from x to the nearest nonpositive integer, or x for x > 0
   (a lower bound); 0 if not determined */
static void
_pole_distance_lower(mag_t d, const arb_t x)
{
    if (arb_is_positive(x))
    {
        arb_get_mag_lower(d, x);
    }
    else
    {
        arb_t t;
        fmpz_t n;
        arb_init(t);
        fmpz_init(n);
        arf_get_fmpz(n, arb_midref(x), ARF_RND_NEAR);
        if (fmpz_sgn(n) > 0)
            fmpz_zero(n);
        arb_sub_fmpz(t, x, n, 30);
        arb_get_mag_lower(d, t);
        arb_clear(t);
        fmpz_clear(n);
    }
}

/* Fast bound for sup |psi^(n)(y) - psi^(n)(m)| over a ball x = [m +/- r]
   contained in (0, inf), with m the midpoint. With k = n + 1,
   |psi^(k)(y)| = k! sum_{j >= 0} (y + j)^(-k-1) is decreasing in y, and
   bounding the sum by its first term plus an integral, or (convexity,
   midpoint rule) by the integral from y - 1/2 when y > 1/2, gives
   |psi^(k)(y)| <= min(k!/y^(k+1) + (k-1)!/y^k, (k-1)!/(y - 1/2)^k).
   The bound is r times this at the lower endpoint a. Returns 0 when not
   applicable. */
static int
_polygamma_diff_bound_positive_d(mag_t res, ulong n, const arb_t x)
{
    double m, a, u, v, f, ia;
    ulong k, i;

    if (n > 30 || arf_cmpabs_2exp_si(arb_midref(x), 40) > 0 ||
        mag_cmp_2exp_si(arb_radref(x), -2) > 0)
        return 0;

    m = arf_get_d(arb_midref(x), ARF_RND_NEAR);
    a = (m - mag_get_d(arb_radref(x))) - (fabs(m) + 1) * ldexp(1.0, -50);

    if (!(a >= ldexp(1.0, -20)))
        return 0;

    /* not wide (see below): r <= a / 64 */
    if (!(mag_get_d(arb_radref(x)) * 64 <= a * (1 - 1e-10)))
        return 0;

    k = n + 1;

    /* f = (k-1)! */
    f = 1.0;
    for (i = 2; i < k; i++)
        f *= i;

    ia = 1.0 / a;
    u = f;
    for (i = 0; i < k; i++)
        u *= ia;
    /* u = (k-1)!/a^k */
    v = u + u * k * ia;

    if (a > 0.5 + ldexp(1.0, -20))
    {
        ia = 1.0 / (a - 0.5);
        u = f;
        for (i = 0; i < k; i++)
            u *= ia;
        v = FLINT_MIN(u, v);
    }

    mag_set_d(res, v * (1 + 1e-12));
    mag_mul(res, res, arb_radref(x));
    return 1;
}

/* psi^(n)(x), n >= 0, for inexact x */
int
_arb_hypgeom_polygamma_ball(arb_t res, ulong n, const arb_t x, slong prec)
{
    slong wp;
    arb_t m, t, u;
    mag_t S, d;
    int ok = 1;

    if (arb_is_exact(x) || !arb_is_finite(x) || _ball_is_huge(x, prec))
        return 0;

    wp = _ball_wp(x, prec);

    arb_init(m);
    arb_init(t);
    arb_init(u);
    mag_init(S);
    mag_init(d);

    /* quick path: a moderate ball in (0, inf) that is not wide */
    if (_polygamma_diff_bound_positive_d(S, n, x))
        goto midpoint;

    if (!arb_is_positive(x) && arb_contains_int(x))
    {
        ok = 0;
        goto cleanup;
    }

    if (arf_cmp_si(arb_midref(x), -5) < 0)
    {
        /* psi^(n)(x) = (-1)^n psi^(n)(1-x) - pi n! [t^n] cot(pi (x + t)) */
        arb_sub_ui(t, x, 1, wp + 10);
        arb_neg(t, t);
        if (n == 0)
            arb_digamma(t, t, wp + 10);
        else
            arb_hypgeom_polygamma_ui(t, n, t, wp + 10);
        if (n & 1)
            arb_neg(t, t);

        if (n == 0)
        {
            arb_cot_pi(u, x, wp + 10);
        }
        else
        {
            arb_ptr v = _arb_vec_init(n + 3);
            arb_set(v, x);
            arb_one(v + 1);
            _arb_poly_cot_pi_series(v + 2, v, 2, n + 1, wp + 10);
            arb_swap(u, v + 2 + n);
            arb_fac_ui(m, n, wp + 10);
            arb_mul(u, u, m, wp + 10);
            _arb_vec_clear(v, n + 3);
        }

        arb_const_pi(m, wp + 10);
        arb_mul(u, u, m, wp + 10);
        arb_sub(res, t, u, prec);
        goto cleanup;
    }

    _pole_distance_lower(d, x);
    mag_mul_2exp_si(d, d, -6);

    if (mag_cmp(arb_radref(x), d) > 0 && (n == 0 || arb_is_positive(x)))
    {
        /* psi increases on every interval free of poles, psi^(n) is
           monotone on (0, inf) */
        arf_t a, b;
        arf_init(a);
        arf_init(b);
        _ball_endpoints(a, b, x, wp);
        arb_set_arf(t, a);
        arb_set_arf(u, b);
        if (n == 0)
        {
            arb_digamma(t, t, prec + 10);
            arb_digamma(u, u, prec + 10);
        }
        else
        {
            arb_hypgeom_polygamma_ui(t, n, t, prec + 10);
            arb_hypgeom_polygamma_ui(u, n, u, prec + 10);
        }
        arb_union(t, t, u, prec + 10);
        arb_set_round(res, t, prec);
        arf_clear(a);
        arf_clear(b);
        goto cleanup;
    }

    {
        acb_t z;
        acb_init(z);
        acb_set_arb(z, x);
        _acb_hypgeom_psi_diff_bound(S, z, n);
        acb_clear(z);
    }

    if (mag_is_inf(S))
    {
        ok = 0;
        goto cleanup;
    }

midpoint:
    arf_set(arb_midref(m), arb_midref(x));
    if (n == 0)
        arb_digamma(t, m, wp);
    else
        arb_hypgeom_polygamma_ui(t, n, m, wp);

    arb_add_error_mag(t, S);
    arb_set_round(res, t, prec);

cleanup:
    arb_clear(m);
    arb_clear(t);
    arb_clear(u);
    mag_clear(S);
    mag_clear(d);
    return ok;
}

/* [eps^j] log Gamma(x + eps), j0 <= j < j0 + len, j0 >= 1, for inexact x */
int
_arb_hypgeom_lgamma_jet_ball(arb_ptr res, const arb_t x, slong j0, slong len, slong prec)
{
    slong wp, i, J = j0 + len;
    arb_t m, t;
    arb_ptr u, v;
    mag_t S, d;
    int ok = 1;

    if (arb_is_exact(x) || !arb_is_finite(x) || j0 < 1 || _ball_is_huge(x, prec))
        return 0;

    if (arb_contains_int(x) && !arb_is_positive(x))
        return 0;

    wp = _ball_wp(x, prec);

    arb_init(m);
    arb_init(t);
    mag_init(S);
    mag_init(d);
    u = _arb_vec_init(J + 2);
    v = _arb_vec_init(J + 2);

    if (arf_cmp_si(arb_midref(x), -5) < 0)
    {
        /* log Gamma(x + eps) = log pi - log sin(pi (x + eps)) - log Gamma(1 - x - eps),
           [eps^j] log sin(pi (x + eps)) = pi [eps^(j-1)] cot(pi (x + eps)) / j */
        arb_sub_ui(t, x, 1, wp + 10);
        arb_neg(t, t);
        arb_hypgeom_lgamma_jet(u, t, j0, len, wp + 10);

        arb_set(v, x);
        arb_one(v + 1);
        _arb_poly_cot_pi_series(v + 2, v, 2, J - 1, wp + 10);
        arb_const_pi(t, wp + 10);

        for (i = 0; i < len; i++)
        {
            slong j = j0 + i;
            if (j & 1)
                arb_neg(u + i, u + i);
            arb_mul(m, v + 2 + j - 1, t, wp + 10);
            arb_div_ui(m, m, j, wp + 10);
            arb_add(u + i, u + i, m, wp + 10);
            arb_neg(u + i, u + i);
            arb_set_round(res + i, u + i, prec);
        }
        goto cleanup;
    }

    _pole_distance_lower(d, x);
    mag_mul_2exp_si(d, d, -6);

    if (mag_cmp(arb_radref(x), d) > 0 && arb_is_positive(x))
    {
        /* each coefficient psi^(j-1)/j! is monotone on (0, inf) */
        arf_t a, b;
        arf_init(a);
        arf_init(b);
        _ball_endpoints(a, b, x, wp);
        arb_set_arf(t, a);
        arb_hypgeom_lgamma_jet(u, t, j0, len, prec + 10);
        arb_set_arf(t, b);
        arb_hypgeom_lgamma_jet(v, t, j0, len, prec + 10);
        for (i = 0; i < len; i++)
        {
            arb_union(u + i, u + i, v + i, prec + 10);
            arb_set_round(res + i, u + i, prec);
        }
        arf_clear(a);
        arf_clear(b);
        goto cleanup;
    }

    arf_set(arb_midref(m), arb_midref(x));
    arb_hypgeom_lgamma_jet(u, m, j0, len, wp);

    {
        acb_t z;
        acb_init(z);
        acb_set_arb(z, x);

        for (i = 0; i < len && ok; i++)
        {
            slong j = j0 + i;

            /* the variation of psi^(j-1)/j! */
            _acb_hypgeom_psi_diff_bound(S, z, j - 1);
            if (mag_is_inf(S))
            {
                ok = 0;
                break;
            }
            mag_rfac_ui(d, j);
            mag_mul(S, S, d);
            arb_add_error_mag(u + i, S);
            arb_set_round(res + i, u + i, prec);
        }

        acb_clear(z);
    }

cleanup:
    arb_clear(m);
    arb_clear(t);
    mag_clear(S);
    mag_clear(d);
    _arb_vec_clear(u, J + 2);
    _arb_vec_clear(v, J + 2);
    return ok;
}
