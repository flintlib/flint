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
#include "fmpzi.h"
#include "arb.h"
#include "acb.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    Rising factorial (x)_n and its jet (x + eps)_n mod eps^len for complex
    x by the baby-step giant-step algorithm of arb_hypgeom_rising_ui_bsgs
    (see there): with Q(t) = (g t)_g, the midpoint m of x is written as
    m = g (t0 + a) with a node t0 = floor(Re(m)/g) + i s0 and a complex
    shift a, Re(a) in [0, 1), and

        (m + eps)_(g w) = prod_(k<w) Q(t0 + a + k + eps/g).

    The exact values of Q (or of its Taylor coefficients Q^(d)/d!) at the
    nodes t0 + i, i = 0..g, are Gaussian integers, real when s0 = 0. The
    Newton shift to t0 + a and the binomial transform to t0 + a + k are
    products of a Gaussian integer vector by a complex ball vector, done in
    fixed point by a single Gaussian integer polynomial product. With
    s0 = 0 (|Im(m)| < 4 g), |Im(a)| < 4 and the binomial coefficients
    binom(a, l) grow at most like l^|Im(a)|; for larger imaginary parts
    the node is moved to the nearest Gaussian integer multiple of g.
*/

/* res[k] = sum_i A[i] B[k - i], k < len, A exact Gaussian integers, B
   complex balls, by one Gaussian integer polynomial product in fixed
   point: B_i = (M_i + e_i) 2^e with |e_i 2^e| <= rad(Re B_i) + rad(Im B_i)
   + 2^(e+1), so the error of res[k] is bounded by max_i |e_i 2^e| times
   the sum of |A_i| over the window of k */
void
_acb_hypgeom_bsgs_mul_fixed(acb_ptr res, const fmpzi_struct * A, slong lenA,
    acb_srcptr B, slong lenB, slong len, slong prec)
{
    fmpzi_struct *M, *C;
    fmpz *P;
    slong i, k, e, emax = WORD_MIN;
    mag_t errB, t;
    fmpz_t ws;

    M = flint_calloc(lenB, sizeof(fmpzi_struct));
    C = flint_calloc(len, sizeof(fmpzi_struct));
    P = _fmpz_vec_init(lenA + 1);
    mag_init(errB);
    mag_init(t);
    fmpz_init(ws);

    for (i = 0; i < lenB; i++)
    {
        if (!acb_is_zero(B + i))
        {
            acb_get_mag(t, B + i);
            if (MAG_EXP(t) > emax)
                emax = MAG_EXP(t);
        }
    }

    if (emax == WORD_MIN)
    {
        _acb_vec_zero(res, len);
        goto cleanup;
    }

    e = emax - prec - 4;

    for (i = 0; i < lenB; i++)
    {
        arf_get_fmpz_fixed_si(fmpzi_realref(M + i), arb_midref(acb_realref(B + i)), e);
        arf_get_fmpz_fixed_si(fmpzi_imagref(M + i), arb_midref(acb_imagref(B + i)), e);
        mag_add(t, arb_radref(acb_realref(B + i)), arb_radref(acb_imagref(B + i)));
        if (mag_cmp(errB, t) < 0)
            mag_set(errB, t);
    }
    mag_one(t);
    mag_mul_2exp_si(t, t, e + 1);
    mag_add(errB, errB, t);

    if (lenA >= lenB)
        _fmpzi_poly_mulmid(C, A, lenA, M, lenB, 0, len);
    else
        _fmpzi_poly_mulmid(C, M, lenB, A, lenA, 0, len);

    /* prefix sums of |Re A| + |Im A| >= |A| */
    for (i = 0; i < lenA; i++)
    {
        fmpz_abs(ws, fmpzi_realref(A + i));
        fmpz_add(P + i + 1, P + i, ws);
        fmpz_abs(ws, fmpzi_imagref(A + i));
        fmpz_add(P + i + 1, P + i + 1, ws);
    }

    for (k = 0; k < len; k++)
    {
        slong lo = FLINT_MAX(0, k - lenB + 1), hi = FLINT_MIN(k, lenA - 1);

        arb_set_round_fmpz(acb_realref(res + k), fmpzi_realref(C + k), prec);
        arb_set_round_fmpz(acb_imagref(res + k), fmpzi_imagref(C + k), prec);
        acb_mul_2exp_si(res + k, res + k, e);

        if (lo <= hi)
        {
            fmpz_sub(ws, P + hi + 1, P + lo);
            mag_set_fmpz(t, ws);
            mag_mul(t, t, errB);
            acb_add_error_mag(res + k, t);
        }
    }

cleanup:
    for (i = 0; i < lenB; i++)
        fmpzi_clear(M + i);
    for (i = 0; i < len; i++)
        fmpzi_clear(C + i);
    flint_free(M);
    flint_free(C);
    _fmpz_vec_clear(P, lenA + 1);
    mag_clear(errB);
    mag_clear(t);
    fmpz_clear(ws);
}

/* product of the jets V + i * len, i in [a, b) */
void
_acb_hypgeom_bsgs_prod_tree(acb_ptr res, acb_srcptr V, slong a, slong b, slong len, slong prec)
{
    if (b - a == 1)
    {
        _acb_vec_set_round(res, V + a * len, len, prec);
    }
    else if (b - a == 2 && len == 1)
    {
        acb_mul(res, V + a, V + a + 1, prec);
    }
    else
    {
        acb_ptr t, u;
        slong m = a + (b - a) / 2;

        t = _acb_vec_init(len);
        u = _acb_vec_init(len);

        _acb_hypgeom_bsgs_prod_tree(t, V, a, m, len, prec);
        _acb_hypgeom_bsgs_prod_tree(u, V, m, b, len, prec);
        if (len == 1)
            acb_mul(res, t, u, prec);
        else
            _acb_poly_mullow(res, t, len, u, len, len, prec);

        _acb_vec_clear(t, len);
        _acb_vec_clear(u, len);
    }
}

/* Giant-step values of a polynomial with Gaussian integer values: given
   the exact values vals[i] = R(t0 + i), i = 0..g, of a polynomial R of
   degree <= g, and a complex ball a, sets V[k] = R(t0 + a + k) g! W! / k!,
   k = 0..W = w - 1, as _arb_hypgeom_bsgs_values. The array vals is
   overwritten by the forward differences. */
void
_acb_hypgeom_bsgs_values(acb_ptr V, fmpzi_struct * vals, slong g, const acb_t a,
    slong w, slong wp)
{
    slong i, j, k, W = w - 1;
    fmpz_t f;
    fmpzi_struct *Q, *c;
    acb_ptr b, gam, u;
    acb_t t;

    fmpz_init(f);
    acb_init(t);
    Q = flint_calloc(g + 1, sizeof(fmpzi_struct));
    c = flint_calloc(w, sizeof(fmpzi_struct));
    b = _acb_vec_init(g + 1);
    gam = _acb_vec_init(g + 1);
    u = _acb_vec_init(g + 1);

    /* forward differences */
    for (j = 1; j <= g; j++)
        for (i = g; i >= j; i--)
            fmpzi_sub(vals + i, vals + i, vals + i - 1);

    /* binom(a, l), l = 0..g, and gamma_j = (rev(beta) * b)_(g - j) */
    acb_one(b);
    for (i = 0; i < g; i++)
    {
        acb_sub_ui(t, a, i, wp);
        acb_mul(b + i + 1, b + i, t, wp);
        acb_div_ui(b + i + 1, b + i + 1, i + 1, wp);
    }

    for (i = 0; i <= g; i++)
        fmpzi_set(Q + i, vals + g - i);
    _acb_hypgeom_bsgs_mul_fixed(u, Q, g + 1, b, g + 1, g + 1, wp);
    for (j = 0; j <= g; j++)
        acb_swap(gam + j, u + g - j);

    /* u_j = gamma_j g!/j!, c_l = W!/l!, V_k = (u * c)_k */
    fmpz_one(f);
    for (j = g; j >= 0; j--)
    {
        acb_mul_fmpz(u + j, gam + j, f, wp);
        fmpz_mul_ui(f, f, j);
    }
    fmpz_one(f);
    for (i = W; i >= 0; i--)
    {
        fmpz_set(fmpzi_realref(c + i), f);
        fmpz_mul_ui(f, f, FLINT_MAX(i, 1));
    }

    /* balance geometrically decaying u_j by an exact scaling (see
       _arb_hypgeom_bsgs_values) */
    {
        slong e0, eg, s, jmax;

        /* the last nonzero u_j (a polynomial of degree < g, such as a
           derivative in a jet, has exact zeros at the end) */
        for (jmax = g; jmax > 0 && arf_is_zero(arb_midref(acb_realref(u + jmax))) &&
            arf_is_zero(arb_midref(acb_imagref(u + jmax))); jmax--) ;

        e0 = FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(u + 0))),
                       arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(u + 0))));
        eg = FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(u + jmax))),
                       arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(u + jmax))));
        s = (jmax == 0 || acb_contains_zero(u + 0)) ? 0 : (e0 - eg) / jmax;

        if (s > 0)
        {
            for (j = 1; j <= g; j++)
                acb_mul_2exp_si(u + j, u + j, s * j);
            for (i = 1; i < w; i++)
                fmpz_mul_2exp(fmpzi_realref(c + i), fmpzi_realref(c + i), s * i);
        }

        _acb_hypgeom_bsgs_mul_fixed(V, c, w, u, g + 1, w, wp);

        if (s > 0)
            for (k = 1; k < w; k++)
                acb_mul_2exp_si(V + k, V + k, -s * k);
    }

    for (i = 0; i <= g; i++)
        fmpzi_clear(Q + i);
    for (i = 0; i < w; i++)
        fmpzi_clear(c + i);
    flint_free(Q);
    flint_free(c);
    fmpz_clear(f);
    acb_clear(t);
    _acb_vec_clear(b, g + 1);
    _acb_vec_clear(gam, g + 1);
    _acb_vec_clear(u, g + 1);
}

/* exact jet prod_(l0 <= l < l1) (y + l + g delta) mod delta^len, y a
   Gaussian integer */
static void
_rising_jet_exact(fmpzi_struct * res, const fmpzi_t y, slong l0, slong l1, slong g, slong len)
{
    slong i;

    if (l1 - l0 == 1)
    {
        fmpzi_set(res, y);
        fmpz_add_ui(fmpzi_realref(res), fmpzi_realref(res), l0);
        if (len > 1)
            fmpzi_set_si_si(res + 1, g, 0);
        for (i = 2; i < len; i++)
            fmpzi_zero(res + i);
    }
    else if (len == 1 && fmpz_is_zero(fmpzi_imagref(y)))
    {
        fmpz_add_ui(fmpzi_realref(res), fmpzi_realref(y), l0);
        fmpz_rfac_ui(fmpzi_realref(res), fmpzi_realref(res), l1 - l0);
        fmpz_zero(fmpzi_imagref(res));
    }
    else
    {
        fmpzi_struct *A, *B;
        slong m = l0 + (l1 - l0) / 2;

        A = flint_calloc(2 * len, sizeof(fmpzi_struct));
        B = A + len;

        _rising_jet_exact(A, y, l0, m, g, len);
        _rising_jet_exact(B, y, m, l1, g, len);

        if (len == 1)
            fmpzi_mul(res, A, B);
        else
            _fmpzi_poly_mulmid(res, A, len, B, len, 0, len);

        for (i = 0; i < 2 * len; i++)
            fmpzi_clear(A + i);
        flint_free(A);
    }
}

/* log2 of |(y + d)_g / (y)_g| for y = u + v i, u >= 1, without
   cancellation */
static double
_log2_rising_ratio(double u, double v, double d, slong g)
{
    double s = 0.0, x;
    slong i;

    for (i = 0; i < g; i++)
    {
        x = u + i;
        s += log1p(d * (2.0 * x + d) / (x * x + v * v));
    }

    return 0.5 * s * 1.4426950408889634;
}

/* (m + eps)_n mod eps^len for an exact m with Re(m) >= 1, with g w <= n,
   w >= 2 */
static void
_acb_hypgeom_rising_ui_jet_bsgs_mid(acb_ptr res, const acb_t m, ulong n, slong g,
    slong len, slong prec)
{
    slong w, W, i, k, d, tail, wp;
    double mr, mi, ai, margin;
    fmpz_t t0, s0, f, SF, D;
    fmpzi_t y;
    fmpzi_struct *vals, *ej;
    acb_ptr V, Vd, T;
    acb_t a, t;

    w = n / g;
    W = w - 1;
    tail = n - g * w;

    fmpz_init(t0);
    fmpz_init(s0);
    fmpz_init(f);
    fmpz_init(SF);
    fmpz_init(D);
    fmpzi_init(y);
    acb_init(a);
    acb_init(t);
    vals = flint_calloc((g + 1) * len, sizeof(fmpzi_struct));
    ej = flint_calloc(len, sizeof(fmpzi_struct));
    V = _acb_vec_init(w * len);
    Vd = _acb_vec_init(w);
    T = _acb_vec_init(2 * len);

    /* the node t0 + i s0 */
    arf_get_fmpz(t0, arb_midref(acb_realref(m)), ARF_RND_FLOOR);
    fmpz_fdiv_q_ui(t0, t0, g);

    mr = arf_get_d(arb_midref(acb_realref(m)), ARF_RND_DOWN);
    mi = arf_get_d(arb_midref(acb_imagref(m)), ARF_RND_NEAR);

    if (fabs(mi) >= 4.0 * g)
    {
        arf_get_fmpz(s0, arb_midref(acb_imagref(m)), ARF_RND_NEAR);
        fmpz_tdiv_q_ui(s0, s0, g);
    }

    /* a = m/g - t0 - i s0 (exact up to the division by g) */
    acb_set(a, m);
    fmpz_mul_ui(f, t0, g);
    arb_sub_fmpz(acb_realref(a), acb_realref(a), f, ARF_PREC_EXACT);
    fmpz_mul_ui(f, s0, g);
    arb_sub_fmpz(acb_imagref(a), acb_imagref(a), f, ARF_PREC_EXACT);
    ai = fabs(arf_get_d(arb_midref(acb_imagref(a)), ARF_RND_UP)) / g;

    /* Working precision: as for the real version (the spread of the
       giant-step values, the Newton shift and the binomial transform),
       plus the growth of binom(a, l) for complex a and the derivatives. */
    margin = _log2_rising_ratio(mr, mi, (double) g * W, g);
    margin += g + 1.6 * W + 2 * FLINT_BIT_COUNT(n) + 30 + 4 * (len - 1);
    margin += (ai + 1.0) * log2(g + 1.0);
    wp = prec + (slong) margin;

    acb_div_ui(a, a, g, wp);

    /* exact Q^(d)(t0 + i s0 + i)/d!, as the coefficients of
       prod_(l<g) (g (t0 + i s0 + i) + l + g delta) */
    for (i = 0; i <= g; i++)
    {
        fmpz_add_ui(fmpzi_realref(y), t0, i);
        fmpz_mul_ui(fmpzi_realref(y), fmpzi_realref(y), g);
        fmpz_mul_ui(fmpzi_imagref(y), s0, g);
        _rising_jet_exact(ej, y, 0, g, g, len);
        for (d = 0; d < len; d++)
            fmpzi_swap(vals + d * (g + 1) + i, ej + d);
    }

    /* V[k * len + d] = Q^(d)(t0 + a + k)/d! g! W!/k! */
    for (d = 0; d < len && d <= g; d++)
    {
        _acb_hypgeom_bsgs_values(Vd, vals + d * (g + 1), g, a, w, wp);
        for (k = 0; k < w; k++)
            acb_swap(V + k * len + d, Vd + k);
    }

    _acb_hypgeom_bsgs_prod_tree(res, V, 0, w, len, wp);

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

    if (len == 1)
    {
        acb_mul_fmpz(res, res, SF, wp);
        acb_div_fmpz(res, res, D, wp);
    }
    else
    {
        arb_set_fmpz(acb_realref(t), SF);
        arb_div_fmpz(acb_realref(t), acb_realref(t), D, wp);
        _acb_vec_scalar_mul_arb(res, res, len, acb_realref(t), wp);

        /* eta^d = eps^d / g^d */
        fmpz_one(f);
        for (d = 1; d < len; d++)
        {
            fmpz_mul_ui(f, f, g);
            acb_div_fmpz(res + d, res + d, f, wp);
        }
    }

    if (tail > 0)
    {
        acb_add_ui(t, m, g * w, wp);

        if (len == 1)
        {
            acb_hypgeom_rising_ui_rec(t, t, tail, wp);
            acb_mul(res, res, t, wp);
        }
        else
        {
            acb_hypgeom_rising_ui_jet(T, t, tail, len, wp);
            _acb_poly_mullow(T + len, res, len, T, len, len, wp);
            _acb_vec_swap(res, T + len, len);
        }
    }

    _acb_vec_set_round(res, res, len, prec);

    for (i = 0; i < (g + 1) * len; i++)
        fmpzi_clear(vals + i);
    for (i = 0; i < len; i++)
        fmpzi_clear(ej + i);
    flint_free(vals);
    flint_free(ej);
    fmpz_clear(t0);
    fmpz_clear(s0);
    fmpz_clear(f);
    fmpz_clear(SF);
    fmpz_clear(D);
    fmpzi_clear(y);
    acb_clear(a);
    acb_clear(t);
    _acb_vec_clear(V, w * len);
    _acb_vec_clear(Vd, w);
    _acb_vec_clear(T, 2 * len);
}

void
acb_hypgeom_rising_ui_jet_bsgs(acb_ptr res, const acb_t x, ulong n, slong len, slong prec)
{
    slong wp, i;
    acb_ptr u, v;
    acb_t y;

    if (len <= 0)
        return;

    if ((ulong) len > n + 1)
    {
        _acb_vec_zero(res + n + 1, len - n - 1);
        len = n + 1;
    }

    if (n <= 1)
    {
        if (n == 0)
            acb_one(res);
        else
        {
            acb_set_round(res, x, prec);
            if (len > 1)
                acb_one(res + 1);
        }
        return;
    }

    if (!acb_is_finite(x))
    {
        _acb_vec_indeterminate(res, len);
        return;
    }

    if (arb_is_zero(acb_imagref(x)))
    {
        if (len == 1)
        {
            arb_hypgeom_rising_ui_bsgs(acb_realref(res), acb_realref(x), n, prec);
            arb_zero(acb_imagref(res));
        }
        else
        {
            arb_ptr r = _arb_vec_init(len);
            arb_hypgeom_rising_ui_jet_bsgs(r, acb_realref(x), n, len, prec);
            for (i = 0; i < len; i++)
            {
                arb_swap(acb_realref(res + i), r + i);
                arb_zero(acb_imagref(res + i));
            }
            _arb_vec_clear(r, len);
        }
        return;
    }

    /* shifts of x by integers are rounded to wp bits */
    wp = prec + 2 * FLINT_BIT_COUNT(n) + 10;

    acb_init(y);
    u = _acb_vec_init(len);
    v = _acb_vec_init(len);

    if (arf_sgn(arb_midref(acb_realref(x))) < 0)
    {
        /* (x + eps)_n = (x + eps)_j (x + j + eps)_(n - j) with
           (x + eps)_j = (-1)^j (y - eps)_j, y = -x - j + 1, where
           j = min(n, -floor(Re(x))) */
        ulong j;

        if (arf_cmpabs_ui(arb_midref(acb_realref(x)), n) >= 0)
        {
            j = n;
        }
        else
        {
            fmpz_t jj;
            fmpz_init(jj);
            arf_get_fmpz(jj, arb_midref(acb_realref(x)), ARF_RND_FLOOR);
            fmpz_neg(jj, jj);
            j = FLINT_MIN(fmpz_get_ui(jj), n);
            fmpz_clear(jj);
        }

        acb_neg(y, x);
        acb_sub_ui(y, y, j - 1, wp);
        acb_hypgeom_rising_ui_jet_bsgs(u, y, j, len, wp);
        for (i = 0; i < len; i++)
            if ((i + j) & 1)
                acb_neg(u + i, u + i);

        if (j < n)
        {
            acb_add_ui(y, x, j, wp);
            acb_hypgeom_rising_ui_jet_bsgs(v, y, n - j, len, wp);
            if (len == 1)
                acb_mul(res, u, v, prec);
            else
                _acb_poly_mullow(res, u, len, v, len, len, prec);
        }
        else
        {
            _acb_vec_set_round(res, u, len, prec);
        }
    }
    else if (arf_cmp_si(arb_midref(acb_realref(x)), 1) < 0)
    {
        /* (x + eps)_n = (x + eps) (x + 1 + eps)_(n - 1) */
        acb_add_ui(y, x, 1, wp);
        acb_hypgeom_rising_ui_jet_bsgs(u, y, n - 1, len, wp);
        for (i = len - 1; i >= 1; i--)
        {
            acb_mul(res + i, u + i, x, wp);
            acb_add(res + i, res + i, u + i - 1, prec);
        }
        acb_mul(res, u, x, prec);
    }
    else
    {
        acb_t m;
        mag_t r, S, S0, e, rho, tt;
        /* the giant step g = gc sqrt(n): the measured optimum gc is
           about 0.7 (the two integer polynomial products of length g
           cost more than the w = n/g complex multiplications) */
        slong g = (slong) (0.7 * sqrt((double) n));

        acb_init(m);
        mag_init(r);
        mag_init(S);
        mag_init(S0);
        mag_init(e);
        mag_init(rho);
        mag_init(tt);

        /* exact midpoint m with Re(m) >= 1 of at most wp bits, and a
           bound r for |x - m| */
        mag_add(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
        if (arf_set_round(arb_midref(acb_realref(m)), arb_midref(acb_realref(x)), wp, ARF_RND_DOWN))
            arf_mag_add_ulp(r, r, arb_midref(acb_realref(m)), wp);
        if (arf_set_round(arb_midref(acb_imagref(m)), arb_midref(acb_imagref(x)), wp, ARF_RND_DOWN))
            arf_mag_add_ulp(r, r, arb_midref(acb_imagref(m)), wp);

        if (g < 2 || n / g < 2 ||
            arf_cmpabs_2exp_si(arb_midref(acb_realref(m)), 64 + 2 * FLINT_BIT_COUNT(n)) > 0 ||
            arf_cmpabs_2exp_si(arb_midref(acb_imagref(m)), 64 + 2 * FLINT_BIT_COUNT(n)) > 0)
        {
            if (len == 1)
                acb_hypgeom_rising_ui_rs(res, m, n, 0, prec);
            else
                acb_hypgeom_rising_ui_jet_rs(res, m, n, 0, len, prec);
        }
        else
        {
            _acb_hypgeom_rising_ui_jet_bsgs_mid(res, m, n, g, len, prec);
        }

        if (!mag_is_zero(r))
        {
            /* With D_k = |m + k| >= D_0 >= max(Re(m), |Im(m)|) and
               S0 = sum_(k<n) 1/D_k <= min(1/Re(m) + log(1 + (n-1)/Re(m)), n/D_0):
               for len = 1, |(m + e)_n - (m)_n| <= |(m)_n| (exp(|e| S0) - 1).
               For len > 1, as in arb_hypgeom_rising_ui_jet_bsgs, with
               f(eps) = (m + eps)_n and rho <= D_0/2: on |eps| = rho,
               |f(e + eps) - f(eps)| <= f(rho) (exp(2 |e| S0) - 1), since
               |m + k + eps| >= D_k/2, and |f(eps)| <= |(m)_n| exp(rho S0);
               Cauchy's estimate divides by rho^d for coefficient d. */
            arf_get_mag_lower(tt, arb_midref(acb_realref(m)));

            mag_set_ui(S0, n - 1);
            mag_div(S0, S0, tt);
            mag_log1p(S0, S0);
            mag_inv(e, tt);
            mag_add(S0, S0, e);

            /* tt = lower bound for D_0 */
            arf_get_mag_lower(e, arb_midref(acb_imagref(m)));
            if (mag_cmp(e, tt) > 0)
                mag_swap(e, tt);
            mag_set_ui(e, n);
            mag_div(e, e, tt);
            if (mag_cmp(e, S0) < 0)
                mag_swap(e, S0);

            if (len == 1)
            {
                mag_mul(S, S0, r);
                mag_expm1(S, S);
                acb_get_mag(e, res);
                mag_mul(S, S, e);
                acb_add_error_mag(res, S);
            }
            else
            {
                /* rho = min(D_0/2, 1/S0)/2 (the halving makes up for
                   rounding upwards) */
                mag_inv(rho, S0);
                mag_mul_2exp_si(e, tt, -1);
                if (mag_cmp(rho, e) > 0)
                    mag_set(rho, e);
                mag_mul_2exp_si(rho, rho, -1);

                mag_mul(S, S0, r);
                mag_mul_2exp_si(S, S, 1);
                mag_expm1(S, S);

                acb_get_mag(e, res);
                mag_mul(S, S, e);
                mag_mul(e, rho, S0);
                mag_exp(e, e);
                mag_mul(S, S, e);

                for (i = 0; i < len; i++)
                {
                    acb_add_error_mag(res + i, S);
                    mag_div(S, S, rho);
                }
            }
        }

        acb_clear(m);
        mag_clear(r);
        mag_clear(S);
        mag_clear(S0);
        mag_clear(e);
        mag_clear(rho);
        mag_clear(tt);
    }

    acb_clear(y);
    _acb_vec_clear(u, len);
    _acb_vec_clear(v, len);
}

void
acb_hypgeom_rising_ui_bsgs(acb_t res, const acb_t x, ulong n, slong prec)
{
    acb_hypgeom_rising_ui_jet_bsgs(res, x, n, 1, prec);
}
