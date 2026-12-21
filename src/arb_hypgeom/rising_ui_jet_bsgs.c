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
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "arb.h"
#include "arb_poly.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    Jet (x + eps)_n mod eps^len by the baby-step giant-step algorithm of
    arb_hypgeom_rising_ui_bsgs, applied to each derivative of the giant-step
    polynomial: with Q(t) = (g t)_g and m = g (t0 + a),

        (m + eps)_(g w) = prod_(k<w) Q(t0 + a + k + eps/g),

    and the Taylor coefficients Q^(d)(t)/d!, d < len, are integer
    polynomials of degree g - d with integer values at integers, whose
    values at t0 + a + k are obtained by the same Newton shift and binomial
    transform as Q itself. Since Q has positive coefficients, so do all its
    derivatives, and their forward differences at t0 >= 0 are positive: the
    shifts have no cancellation, as for the value. The product of the w
    factor jets is a balanced product tree of truncated polynomial products.
*/

/* exact jet prod_(l<g) (y + l + g delta) mod delta^len */
static void
_rising_jet_exact(fmpz * res, const fmpz_t y, slong l0, slong l1, slong g, slong len)
{
    if (l1 - l0 == 1)
    {
        fmpz_add_ui(res, y, l0);
        if (len > 1)
            fmpz_set_ui(res + 1, g);
        if (len > 2)
            _fmpz_vec_zero(res + 2, len - 2);
    }
    else
    {
        fmpz *A, *B;
        slong m = l0 + (l1 - l0) / 2;

        A = _fmpz_vec_init(len);
        B = _fmpz_vec_init(len);

        _rising_jet_exact(A, y, l0, m, g, len);
        _rising_jet_exact(B, y, m, l1, g, len);
        _fmpz_poly_mullow(res, A, len, B, len, len);

        _fmpz_vec_clear(A, len);
        _fmpz_vec_clear(B, len);
    }
}

/* product of the jets V + i * len, i in [a, b) */
static void
_jet_prod_tree(arb_ptr res, arb_srcptr V, slong a, slong b, slong len, slong prec)
{
    if (b - a == 1)
    {
        _arb_vec_set_round(res, V + a * len, len, prec);
    }
    else
    {
        arb_ptr t, u;
        slong m = a + (b - a) / 2;

        t = _arb_vec_init(len);
        u = _arb_vec_init(len);

        _jet_prod_tree(t, V, a, m, len, prec);
        _jet_prod_tree(u, V, m, b, len, prec);
        _arb_poly_mullow(res, t, len, u, len, len, prec);

        _arb_vec_clear(t, len);
        _arb_vec_clear(u, len);
    }
}

/* log2 of (y + d)_g / (y)_g for y >= 1 */
static double
_log2_rising_ratio(double y, double d, slong g)
{
    double s = 0.0;
    slong i;

    for (i = 0; i < g; i++)
        s += log1p(d / (y + i));

    return s * 1.4426950408889634;
}

/* (m + eps)_n mod eps^len for an exact m >= 1, with g w <= n, w >= 2 */
static void
_arb_hypgeom_rising_ui_jet_bsgs_mid(arb_ptr res, const arf_t m, ulong n, slong g, slong len, slong prec)
{
    slong w, W, i, k, d, tail, wp;
    double md, margin;
    fmpz_t t0, y, f, SF, D;
    fmpz *vals, *ej;
    arb_ptr V, Vd, T;
    arb_t a, t;

    w = n / g;
    W = w - 1;
    tail = n - g * w;

    /* as for the value; the derivatives grow no faster than the value */
    md = arf_get_d(m, ARF_RND_DOWN);
    margin = _log2_rising_ratio(md, (double) g * W, g);
    margin += g + 1.6 * W + 2 * FLINT_BIT_COUNT(n) + 30 + 4 * len;
    wp = prec + (slong) margin;

    fmpz_init(t0);
    fmpz_init(y);
    fmpz_init(f);
    fmpz_init(SF);
    fmpz_init(D);
    arb_init(a);
    arb_init(t);
    vals = _fmpz_vec_init((g + 1) * len);
    ej = _fmpz_vec_init(len);
    V = _arb_vec_init(w * len);
    Vd = _arb_vec_init(w);
    T = _arb_vec_init(2 * len);

    arf_get_fmpz(t0, m, ARF_RND_FLOOR);
    fmpz_fdiv_q_ui(t0, t0, g);

    /* exact Q^(d)(t0 + i)/d! g^(-d) ... stored as coefficient d of
       prod_(l<g) (g (t0 + i) + l + g delta), i.e. Q^(d)(t0 + i)/d! */
    for (i = 0; i <= g; i++)
    {
        fmpz_add_ui(y, t0, i);
        fmpz_mul_ui(y, y, g);
        _rising_jet_exact(ej, y, 0, g, g, len);
        for (d = 0; d < len; d++)
            fmpz_swap(vals + d * (g + 1) + i, ej + d);
    }

    arb_set_arf(a, m);
    fmpz_mul_ui(y, t0, g);
    arb_sub_fmpz(a, a, y, wp);
    arb_div_ui(a, a, g, wp);

    /* V[k * len + d] = Q^(d)(t0 + a + k)/d! g! W!/k! */
    for (d = 0; d < len && d <= g; d++)
    {
        _arb_hypgeom_bsgs_values(Vd, vals + d * (g + 1), g, a, w, wp);
        for (k = 0; k < w; k++)
            arb_swap(V + k * len + d, Vd + k);
    }

    /* prod_k F_k(eta), eta = eps/g */
    _jet_prod_tree(res, V, 0, w, len, wp);

    /* prod_k k! / (g! W!)^w */
    fmpz_one(SF);
    fmpz_one(f);
    for (k = 1; k < w; k++)
    {
        fmpz_mul_ui(f, f, k);
        fmpz_mul(SF, SF, f);
    }
    fmpz_fac_ui(D, g);
    fmpz_fac_ui(f, W);
    fmpz_mul(D, D, f);
    fmpz_pow_ui(D, D, w);
    arb_set_fmpz(t, SF);
    arb_div_fmpz(t, t, D, wp);
    _arb_vec_scalar_mul(res, res, len, t, wp);

    /* eta^d = eps^d / g^d */
    fmpz_one(f);
    for (d = 1; d < len; d++)
    {
        fmpz_mul_ui(f, f, g);
        arb_div_fmpz(res + d, res + d, f, wp);
    }

    if (tail > 0)
    {
        arb_set_arf(t, m);
        arb_add_ui(t, t, g * w, wp);
        arb_hypgeom_rising_ui_jet(T, t, tail, len, wp);
        _arb_poly_mullow(T + len, res, len, T, len, len, wp);
        _arb_vec_swap(res, T + len, len);
    }

    _arb_vec_set_round(res, res, len, prec);

    fmpz_clear(t0);
    fmpz_clear(y);
    fmpz_clear(f);
    fmpz_clear(SF);
    fmpz_clear(D);
    arb_clear(a);
    arb_clear(t);
    _fmpz_vec_clear(vals, (g + 1) * len);
    _fmpz_vec_clear(ej, len);
    _arb_vec_clear(V, w * len);
    _arb_vec_clear(Vd, w);
    _arb_vec_clear(T, 2 * len);
}

void
arb_hypgeom_rising_ui_jet_bsgs(arb_ptr res, const arb_t x, ulong n, slong len, slong prec)
{
    slong wp, i;
    arb_ptr u, v;
    arb_t y;

    if (len <= 0)
        return;

    if (len == 1)
    {
        arb_hypgeom_rising_ui_bsgs(res, x, n, prec);
        return;
    }

    if ((ulong) len > n + 1)
    {
        _arb_vec_zero(res + n + 1, len - n - 1);
        len = n + 1;
    }

    if (n <= 1)
    {
        if (n == 0)
            arb_one(res);
        else
        {
            arb_set_round(res, x, prec);
            arb_one(res + 1);
        }
        return;
    }

    if (!arb_is_finite(x))
    {
        _arb_vec_indeterminate(res, len);
        return;
    }

    wp = prec + 2 * FLINT_BIT_COUNT(n) + 10;

    arb_init(y);
    u = _arb_vec_init(len);
    v = _arb_vec_init(len);

    if (arf_sgn(arb_midref(x)) < 0)
    {
        /* (x + eps)_n = (x + eps)_j (x + j + eps)_(n - j) with
           (x + eps)_j = (-1)^j (y - eps)_j, y = -x - j + 1 */
        ulong j;

        if (arf_cmpabs_ui(arb_midref(x), n) >= 0)
        {
            j = n;
        }
        else
        {
            fmpz_t jj;
            fmpz_init(jj);
            arf_get_fmpz(jj, arb_midref(x), ARF_RND_FLOOR);
            fmpz_neg(jj, jj);
            j = FLINT_MIN(fmpz_get_ui(jj), n);
            fmpz_clear(jj);
        }

        arb_neg(y, x);
        arb_sub_ui(y, y, j - 1, wp);
        arb_hypgeom_rising_ui_jet_bsgs(u, y, j, len, wp);
        for (i = 0; i < len; i++)
            if ((i + j) & 1)
                arb_neg(u + i, u + i);

        if (j < n)
        {
            arb_add_ui(y, x, j, wp);
            arb_hypgeom_rising_ui_jet_bsgs(v, y, n - j, len, wp);
            _arb_poly_mullow(res, u, len, v, len, len, prec);
        }
        else
        {
            _arb_vec_set_round(res, u, len, prec);
        }
    }
    else if (arf_cmp_si(arb_midref(x), 1) < 0)
    {
        /* (x + eps)_n = (x + eps) (x + 1 + eps)_(n - 1) */
        arb_add_ui(y, x, 1, wp);
        arb_hypgeom_rising_ui_jet_bsgs(u, y, n - 1, len, wp);
        /* multiply by x + eps */
        for (i = len - 1; i >= 1; i--)
        {
            arb_mul(res + i, u + i, x, wp);
            arb_add(res + i, res + i, u + i - 1, prec);
        }
        arb_mul(res, u, x, prec);
    }
    else
    {
        arf_t m;
        mag_t r, S, S0, e, rho, tt;
        slong g = (slong) sqrt((double) n);

        arf_init(m);
        mag_init(r);
        mag_init(S);
        mag_init(S0);
        mag_init(e);
        mag_init(rho);
        mag_init(tt);

        mag_set(r, arb_radref(x));
        if (arf_set_round(m, arb_midref(x), wp, ARF_RND_DOWN))
            arf_mag_add_ulp(r, r, m, wp);

        if (g < 2 || n / g < 2 || arf_cmpabs_2exp_si(m, 64 + 2 * FLINT_BIT_COUNT(n)) > 0)
        {
            arb_set_arf(y, m);
            arb_hypgeom_rising_ui_jet_rs(res, y, n, 0, len, prec);
        }
        else
        {
            _arb_hypgeom_rising_ui_jet_bsgs_mid(res, m, n, g, len, prec);
        }

        if (!mag_is_zero(r))
        {
            /* With f(eps) = (m + eps)_n, for |e| <= r and |eps| = rho,
               |f(e + eps) - f(eps)| <= f(rho) (exp(r S_rho) - 1),
               S_rho = sum_(k<n) 1/(m + k - rho) <= 1/(m - rho) + log(1 + (n-1)/(m - rho)),
               f(rho) <= (m)_n exp(rho S_0); by Cauchy's estimate the error
               of coefficient d is that divided by rho^d. We take
               rho = min(1/2, 1/S_0). */
            arf_get_mag_lower(tt, m);

            mag_set_ui(S0, n - 1);
            mag_div(S0, S0, tt);
            mag_log1p(S0, S0);
            mag_inv(e, tt);
            mag_add(S0, S0, e);

            mag_inv(rho, S0);
            if (mag_cmp_2exp_si(rho, -1) > 0)
                mag_one(rho), mag_mul_2exp_si(rho, rho, -1);
            /* rho is an upper bound for its exact value; use rho_lo = rho/2
               as the radius actually employed, which is safe */
            mag_mul_2exp_si(rho, rho, -1);

            /* tt = m - rho (lower bound) */
            mag_sub_lower(tt, tt, rho);
            mag_set_ui(S, n - 1);
            mag_div(S, S, tt);
            mag_log1p(S, S);
            mag_inv(e, tt);
            mag_add(S, S, e);
            mag_mul(S, S, r);
            mag_expm1(S, S);

            /* times (m)_n exp(rho S_0) */
            arb_get_mag(e, res);
            mag_mul(S, S, e);
            mag_mul(e, rho, S0);
            mag_exp(e, e);
            mag_mul(S, S, e);

            for (i = 0; i < len; i++)
            {
                arb_add_error_mag(res + i, S);
                mag_div(S, S, rho);
            }
        }

        arf_clear(m);
        mag_clear(r);
        mag_clear(S);
        mag_clear(S0);
        mag_clear(e);
        mag_clear(rho);
        mag_clear(tt);
    }

    arb_clear(y);
    _arb_vec_clear(u, len);
    _arb_vec_clear(v, len);
}
