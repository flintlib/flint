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
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb_hypgeom/impl.h"

/*
    Gamma(z) for complex z of moderate size by the incomplete gamma split
    of _arb_hypgeom_gamma_bsgs_mid (see there),

        Gamma(z) = N^z e^-N [ 1F1(1; 1+z; N) / z + 2F0(1, 1-z; ; -1/N) / N ],

    for Re(z) in [1, 2]. The exact block entries at the integer nodes
    g (t0 + i), t0 = floor(Re(y)/g), are those of the real case; only the
    shift a = y/g - t0 is complex, and the giant-step values are computed
    by _acb_hypgeom_bsgs_values.

    Error bounds for complex z with Re(z) >= 1: the convergent series has
    |(1+z)_k| >= (1 + Re(z))_k >= k!, so its tail is bounded as in the real
    case. For the asymptotic series,
    Gamma(z, N) = N^(z-1) e^-N sum_(k<n) (1-z)_k (-1/N)^k + R_n with
    R_n = (z-1) ... (z-n) Gamma(z-n, N), and for Re(z) - n <= 1,
    |Gamma(z-n, N)| <= Gamma(Re(z)-n, N) <= N^(Re(z)-n-1) e^-N, so the
    remainder of the sum is bounded by |(1-z)_n| / N^n.

    Since |Gamma(z)| decreases like exp(-pi |Im(z)| / 2) while the largest
    terms of the split grow, the sums cancel; the working precision is
    increased by (pi / log(2)) |Im(z)| bits (the measured loss).
*/

/* the crossover with the Stirling series with the Bernoulli numbers
   cached (measured at x = 1.4 + 1.7i: 0.74x at 1e5 bits, 0.91x at 2e5,
   1.2x at 3e5, 1.4x at 4e5; 1.2-1.45x at 4e5 for |x| up to 3000) */
#define ACB_GAMMA_BSGS_PREC 300000

/* the giant-step values D_j (varying diagonal entry) and A_j (top right
   entry) at x = y + j g, j < w, times g! W! / j!, for exact y with
   Re(y) >= 1 */
static void
_block_values(acb_ptr D, acb_ptr A, int type,
    const acb_t y, const fmpz_t N, slong g, slong w, slong wp)
{
    fmpz_t t0, x;
    fmpz *vd, *va;
    fmpzi_struct * vi;
    acb_t aa;
    slong i;

    fmpz_init(t0);
    fmpz_init(x);
    vd = _fmpz_vec_init(g + 1);
    va = _fmpz_vec_init(g + 1);
    vi = flint_calloc(g + 1, sizeof(fmpzi_struct));
    acb_init(aa);

    arf_get_fmpz(t0, arb_midref(acb_realref(y)), ARF_RND_FLOOR);
    fmpz_fdiv_q_ui(t0, t0, g);
    fmpz_mul_ui(x, t0, g);
    acb_sub_fmpz(aa, y, x, wp);
    acb_div_ui(aa, aa, g, wp);

    _arb_hypgeom_gamma_bsgs_nodes(vd, va, type, t0, N, g);

    for (i = 0; i <= g; i++)
        fmpz_swap(fmpzi_realref(vi + i), vd + i);
    _acb_hypgeom_bsgs_values(D, vi, g, aa, w, wp);

    for (i = 0; i <= g; i++)
    {
        fmpz_swap(fmpzi_realref(vi + i), va + i);
        fmpz_zero(fmpzi_imagref(vi + i));
    }
    _acb_hypgeom_bsgs_values(A, vi, g, aa, w, wp);

    for (i = 0; i <= g; i++)
        fmpzi_clear(vi + i);
    flint_free(vi);
    fmpz_clear(t0);
    fmpz_clear(x);
    _fmpz_vec_clear(vd, g + 1);
    _fmpz_vec_clear(va, g + 1);
    acb_clear(aa);
}

/* the working precision of the real case for Re(y), plus the growth of
   the binomial coefficients binom(a, l) with |Im(a)| = |Im(y)|/g */
static slong
_bsgs_wp(int type, const acb_t y, const fmpz_t N, slong g, slong w, slong prec)
{
    double ai;

    ai = fabs(arf_get_d(arb_midref(acb_imagref(y)), ARF_RND_UP)) / g;

    return _arb_hypgeom_gamma_bsgs_wp(type, arf_get_d(arb_midref(acb_realref(y)), ARF_RND_DOWN),
        N, g, w, prec) + (slong) ((ai + 1.0) * log2(g + 1.0));
}

/* S = sum_(k < g w) N^k / (y)_k for exact y with Re(y) >= 1 */
static void
_sum_1f1_bsgs(acb_t S, const acb_t y, const fmpz_t N, slong g, slong w, slong prec)
{
    slong wp, j, W = w - 1;
    acb_ptr P, A;
    acb_t U, D;
    fmpz *Gj;
    fmpz_t f;

    wp = _bsgs_wp(0, y, N, g, w, prec);

    P = _acb_vec_init(w);
    A = _acb_vec_init(w);
    Gj = _fmpz_vec_init(w);
    acb_init(U);
    acb_init(D);
    fmpz_init(f);

    _block_values(P, A, 0, y, N, g, w, wp);

    /* G_j = N^g g! W! / j! */
    fmpz_pow_ui(Gj, N, g);
    fmpz_fac_ui(f, g);
    fmpz_mul(Gj, Gj, f);
    fmpz_fac_ui(f, W);
    fmpz_mul(Gj, Gj, f);
    for (j = 1; j < w; j++)
        fmpz_divexact_ui(Gj + j, Gj + j - 1, j);

    /* U_j = A_j D_(j+1) + G_j U_(j+1),  D_j = P_j D_(j+1);  S = U_0 / D_0 */
    acb_zero(U);
    acb_one(D);
    for (j = W; j >= 0; j--)
    {
        acb_mul_fmpz(U, U, Gj + j, wp);
        acb_addmul(U, A + j, D, wp);
        acb_mul(D, D, P + j, wp);
    }

    acb_div(S, U, D, prec);

    _acb_vec_clear(P, w);
    _acb_vec_clear(A, w);
    _fmpz_vec_clear(Gj, w);
    acb_clear(U);
    acb_clear(D);
    fmpz_clear(f);
}

/* S = sum_(k < g w) (y)_k (-1/N)^k for exact y with Re(y) >= 1 */
static void
_sum_2f0_bsgs(acb_t S, const acb_t y, const fmpz_t N, slong g, slong w, slong prec)
{
    slong wp, j, W = w - 1;
    acb_ptr P, B;
    acb_t U, D, t;
    fmpz_t G, f, jf;

    wp = _bsgs_wp(1, y, N, g, w, prec);

    P = _acb_vec_init(w);
    B = _acb_vec_init(w);
    acb_init(U);
    acb_init(D);
    acb_init(t);
    fmpz_init(G);
    fmpz_init(f);
    fmpz_init(jf);

    _block_values(P, B, 1, y, N, g, w, wp);

    /* as in the real case: R = U / D with
       U_j = G B_j D_(j+1) + (j+1)! P_j U_(j+1),  D_j = G D_(j+1) */
    fmpz_pow_ui(G, N, g);
    fmpz_fac_ui(f, g);
    fmpz_mul(G, G, f);
    fmpz_fac_ui(f, W);
    fmpz_mul(G, G, f);

    fmpz_fac_ui(jf, w);
    acb_zero(U);
    acb_one(D);
    for (j = W; j >= 0; j--)
    {
        acb_mul(U, U, P + j, wp);
        acb_mul_fmpz(U, U, jf, wp);
        acb_mul(t, B + j, D, wp);
        acb_mul_fmpz(t, t, G, wp);
        acb_add(U, U, t, wp);
        acb_mul_fmpz(D, D, G, wp);
        fmpz_divexact_ui(jf, jf, j + 1);
    }

    acb_div(S, U, D, wp);
    acb_div_fmpz(S, S, G, prec);

    _acb_vec_clear(P, w);
    _acb_vec_clear(B, w);
    acb_clear(U);
    acb_clear(D);
    acb_clear(t);
    fmpz_clear(G);
    fmpz_clear(f);
    fmpz_clear(jf);
}

/* Gamma(z) for exact z with Re(z) in [1, 2] */
void
_acb_hypgeom_gamma_bsgs_mid(acb_t res, const acb_t z, slong prec)
{
    slong wp, wp2, Nl, n, n2, g1, w1, g2, w2, k;
    double alpha;
    fmpz_t N;
    acb_t y, S1, S2, t, u;
    mag_t err, err2, b2, tm;

    /* the terms of the split cancel to |Gamma(z)| (measured: about
       exp(-pi |Im(z)|) relative to the largest term) */
    wp = prec + 30 + (slong) (4.54 * fabs(arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_UP)));

    _arb_hypgeom_gamma_bsgs_params(&Nl, &g1, &w1, &g2, &w2, wp);
    alpha = Nl / (0.69314718055994530942 * wp);
    n = g1 * w1;
    wp2 = FLINT_MAX(wp * (1 - alpha), 30);
    n2 = 2 + g2 * w2;

    fmpz_init(N);
    acb_init(y);
    acb_init(S1);
    acb_init(S2);
    acb_init(t);
    acb_init(u);
    mag_init(err);
    mag_init(err2);
    mag_init(b2);
    mag_init(tm);

    fmpz_set_si(N, Nl);

    /* 1F1(1; 1+z; N) = sum_k N^k / (1+z)_k */
    acb_add_ui(y, z, 1, ARF_PREC_EXACT);
    _sum_1f1_bsgs(S1, y, N, g1, w1, wp);

    /* error: N^n / n! (1 + N/n + ...) */
    mag_set_fmpz(err, N);
    mag_pow_ui(err, err, n);
    mag_rfac_ui(err2, n);
    mag_mul(err, err, err2);
    mag_set_fmpz(err2, N);
    mag_div_ui(err2, err2, n);
    mag_geom_series(err2, err2, 0);
    mag_mul(err, err, err2);
    acb_add_error_mag(S1, err);

    acb_div(S1, S1, z, wp);

    /* 2F0(1, 1-z; ; -1/N) = sum_k (1-z)_k u^k, u = -1/N
       = 1 + (1-z) u + (1-z)(2-z) u^2 sum_k (3-z)_k u^k */
    if (n2 > 2 && g2 >= 2)
    {
        acb_sub_ui(y, z, 3, ARF_PREC_EXACT);
        acb_neg(y, y);
        _sum_2f0_bsgs(S2, y, N, g2, w2, wp2);

        /* (1-z)(2-z) u^2 */
        acb_sub_ui(t, z, 1, wp2);
        acb_sub_ui(u, z, 2, wp2);
        acb_mul(t, t, u, wp2);
        acb_div_fmpz(t, t, N, wp2);
        acb_div_fmpz(t, t, N, wp2);
        acb_mul(S2, S2, t, wp2);

        /* + (1-z) u = (z - 1) / N */
        acb_sub_ui(t, z, 1, wp2);
        acb_div_fmpz(t, t, N, wp2);
        acb_add(S2, S2, t, wp2);
        acb_add_ui(S2, S2, 1, wp2);
    }
    else
    {
        acb_one(S2);
    }

    /* error: |(1-z)_n2| / N^n2, where |1 - z + k| <= sqrt(k^2 + Im(z)^2)
       for k >= 1 (as 1 <= Re(z) <= 2) and <= sqrt(1 + Im(z)^2) for k = 0 */
    arb_get_mag(b2, acb_imagref(z));
    mag_mul(b2, b2, b2);
    mag_one(err);
    for (k = 0; k < n2; k++)
    {
        mag_set_ui(tm, FLINT_MAX(k, 1));
        mag_mul(tm, tm, tm);
        mag_add(tm, tm, b2);
        mag_mul(err, err, tm);
    }
    mag_sqrt(err, err);
    mag_set_fmpz_lower(err2, N);
    mag_pow_ui_lower(err2, err2, n2);
    mag_div(err, err, err2);
    acb_add_error_mag(S2, err);
    acb_div_fmpz(S2, S2, N, wp2);

    /* N^z e^-N (S1 + S2) */
    acb_add(S1, S1, S2, wp);
    arb_log_ui(acb_realref(t), Nl, wp);
    arb_zero(acb_imagref(t));
    acb_mul(t, t, z, wp);
    acb_sub_fmpz(t, t, N, wp);
    acb_exp(t, t, wp);
    acb_mul(res, S1, t, prec);

    fmpz_clear(N);
    acb_clear(y);
    acb_clear(S1);
    acb_clear(S2);
    acb_clear(t);
    acb_clear(u);
    mag_clear(err);
    mag_clear(err2);
    mag_clear(b2);
    mag_clear(tm);
}

/*
    Gamma(x) (kind 0), 1/Gamma(x) (kind 1) or log Gamma(x) (kind 2) for
    complex x: with the midpoint m of x (rounded to the working precision)
    written as m = z + k with Re(z) in [1, 2) and an integer k, evaluates
    Gamma(z) and the rising factorial at exact arguments, and adds
    |x - m| times a bound for |F'| on the ball x (F the function), from a
    low-precision evaluation of Gamma psi, psi / Gamma or psi on the ball.
    For kind 2, the branch of log Gamma(z) is fixed by a low-precision
    evaluation of log Gamma(z), and the rising factorial contributes a sum
    of logarithms. Returns 0 (without setting res) if the reduction is not
    applicable: non-finite x, for kind 2 a ball x that straddles the
    branch cut (-inf, 0], |Re(x)| or |Im(x)| >= 2^24, a radius above
    1/8 (or above 2^(-3 - b) where b is the bit length of k), or an
    undetermined branch.
*/
int
_acb_hypgeom_gamma_bsgs(acb_t res, const acb_t x, int kind, slong prec)
{
    slong wp, k, pole_bits;
    acb_t z, m, R, G, Y;
    mag_t r, e;
    int ok = 1;

    if (!acb_is_finite(x) ||
        arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), 24) >= 0 ||
        arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), 24) >= 0 ||
        mag_cmp_2exp_si(arb_radref(acb_realref(x)), -3) > 0 ||
        mag_cmp_2exp_si(arb_radref(acb_imagref(x)), -3) > 0)
        return 0;

    /* log Gamma has a branch cut on (-inf, 0]: the propagated error
       bound below assumes analyticity on the ball (a ball on the cut,
       with zero imaginary part, takes the value from above) */
    if (kind == 2 && !arb_is_zero(acb_imagref(x)) &&
        arb_contains_zero(acb_imagref(x)) && !arb_is_positive(acb_realref(x)))
        return 0;

    k = arf_get_si(arb_midref(acb_realref(x)), ARF_RND_FLOOR) - 1;

    if (k != 0 && (mag_cmp_2exp_si(arb_radref(acb_realref(x)), -3 - FLINT_BIT_COUNT(FLINT_ABS(k))) > 0 ||
                   mag_cmp_2exp_si(arb_radref(acb_imagref(x)), -3 - FLINT_BIT_COUNT(FLINT_ABS(k))) > 0))
        return 0;

    mag_init(e);
    mag_init(r);

    /* the rising factorial of |k| factors loses about log2 |k| bits; near
       a pole (at distance d), rounding the midpoint loses log2(1/d) bits */
    wp = prec + 30 + 2 * FLINT_BIT_COUNT(FLINT_ABS(k));
    pole_bits = 0;
    if (arf_cmp_d(arb_midref(acb_realref(x)), 0.5) < 0 &&
        arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), -1) < 0)
    {
        acb_t t;
        fmpz_t n;
        acb_init(t);
        fmpz_init(n);
        arf_get_fmpz(n, arb_midref(acb_realref(x)), ARF_RND_NEAR);
        acb_get_mid(t, x);
        arb_sub_fmpz(acb_realref(t), acb_realref(t), n, ARF_PREC_EXACT);
        acb_get_mag_lower(e, t);
        if (mag_cmp_2exp_si(e, -1) < 0)
        {
            /* not beyond the resolution of the input */
            slong rexp;

            mag_add(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
            rexp = mag_is_zero(r) ? WORD_MAX : -MAG_EXP(r) + 10;

            if (mag_is_zero(e))
                pole_bits = (rexp == WORD_MAX) ? prec : rexp;
            else
                pole_bits = FLINT_MIN(-MAG_EXP(e) + 1, rexp);

            pole_bits = FLINT_MAX(pole_bits, 0);
        }
        acb_clear(t);
        fmpz_clear(n);
    }
    wp += pole_bits;

    acb_init(z);
    acb_init(m);
    acb_init(R);
    acb_init(G);
    acb_init(Y);

    /* the midpoint, rounded to wp bits, and r >= |x - m| */
    mag_add(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
    if (arf_set_round(arb_midref(acb_realref(m)), arb_midref(acb_realref(x)), wp, ARF_RND_DOWN))
        arf_mag_add_ulp(r, r, arb_midref(acb_realref(m)), wp);
    if (arf_set_round(arb_midref(acb_imagref(m)), arb_midref(acb_imagref(x)), wp, ARF_RND_DOWN))
        arf_mag_add_ulp(r, r, arb_midref(acb_imagref(m)), wp);

    /* z = m - k exactly */
    acb_sub_si(z, m, k, ARF_PREC_EXACT);

    if (arf_cmp_si(arb_midref(acb_realref(z)), 1) < 0 || arf_cmp_si(arb_midref(acb_realref(z)), 2) > 0)
    {
        ok = 0;
        goto cleanup;
    }

    _acb_hypgeom_gamma_bsgs_mid(G, z, wp);

    if (kind == 2)
    {
        /* log Gamma(z): the principal logarithm of Gamma(z) plus 2 pi i n,
           n from log Gamma at low precision */
        acb_t t;
        arb_t pi;
        fmpz_t q;

        acb_init(t);
        arb_init(pi);
        fmpz_init(q);

        acb_hypgeom_lgamma(t, z, 30);

        /* the principal logarithm, or log(-G) + pi i in the left
           half-plane, so that a ball G close to the negative real axis
           does not give an imaginary part of [-pi, pi] */
        if (arb_is_negative(acb_realref(G)))
        {
            acb_neg(G, G);
            acb_log(G, G, wp);
            arb_const_pi(pi, wp);
            arb_add(acb_imagref(G), acb_imagref(G), pi, wp);
        }
        else
        {
            acb_log(G, G, wp);
        }

        arb_sub(acb_imagref(t), acb_imagref(t), acb_imagref(G), 30);
        arb_const_pi(pi, 30);
        arb_div(acb_imagref(t), acb_imagref(t), pi, 30);
        arb_mul_2exp_si(acb_imagref(t), acb_imagref(t), -1);

        if (arb_get_unique_fmpz(q, acb_imagref(t)))
        {
            if (!fmpz_is_zero(q))
            {
                arb_const_pi(pi, wp);
                arb_mul_fmpz(pi, pi, q, wp);
                arb_mul_2exp_si(pi, pi, 1);
                arb_add(acb_imagref(G), acb_imagref(G), pi, wp);
            }

            /* log Gamma(m) = log Gamma(z) + sum_(i<k) log(z + i), or
               log Gamma(z) - sum_(i<-k) log(m + i) */
            if (k > 0)
            {
                acb_hypgeom_log_rising_ui(R, z, k, wp);
                acb_add(Y, G, R, wp);
            }
            else if (k < 0)
            {
                acb_hypgeom_log_rising_ui(R, m, -k, wp);
                acb_sub(Y, G, R, wp);
            }
            else
            {
                acb_swap(Y, G);
            }
        }
        else
        {
            ok = 0;
        }

        acb_clear(t);
        arb_clear(pi);
        fmpz_clear(q);
    }
    else
    {
        if (k > 0)
        {
            acb_hypgeom_rising_ui_rec(R, z, k, wp);
        }
        else if (k < 0)
        {
            /* (m)_j = (-1)^(j+1) t (s)_(j-1) with j = -k, t = m + j - 1 and
               s = 2 - j - m, as in the real case */
            acb_t t;
            ulong j = -k;

            acb_init(t);
            acb_add_ui(t, m, j - 1, wp);
            if (j >= 2)
            {
                acb_add_ui(R, m, j - 2, wp);
                acb_neg(R, R);
                acb_hypgeom_rising_ui_rec(R, R, j - 1, wp);
                acb_mul(R, R, t, wp);
            }
            else
            {
                acb_swap(R, t);
            }
            if (!(j & 1))
                acb_neg(R, R);
            acb_clear(t);
        }
        else
        {
            acb_one(R);
        }

        if (kind == 0)
        {
            if (k >= 0)
                acb_mul(Y, G, R, wp);
            else
                acb_div(Y, G, R, wp);
        }
        else
        {
            if (k >= 0)
            {
                acb_mul(G, G, R, wp);
                acb_inv(Y, G, wp);
            }
            else
            {
                acb_div(Y, R, G, wp);
            }
        }
    }

    if (ok && !mag_is_zero(r))
    {
        /* the derivative on the ball x: Gamma psi, -psi / Gamma or psi,
           at a low precision that resolves the distance to a pole */
        acb_t t, u, L;
        slong dprec = 30 + pole_bits;

        acb_init(t);
        acb_init(u);
        acb_init(L);

        acb_set(L, m);
        mag_set(arb_radref(acb_realref(L)), r);
        mag_set(arb_radref(acb_imagref(L)), r);

        acb_digamma(u, L, dprec);
        if (kind == 0)
        {
            acb_hypgeom_gamma(t, L, dprec);
            acb_mul(u, u, t, dprec);
        }
        else if (kind == 1)
        {
            acb_hypgeom_rgamma(t, L, dprec);
            acb_mul(u, u, t, dprec);
        }

        acb_get_mag(e, u);
        mag_mul(e, e, r);
        acb_add_error_mag(Y, e);

        /* the low-precision evaluation can fail for wide balls */
        if (!mag_is_finite(e))
            ok = 0;

        acb_clear(t);
        acb_clear(u);
        acb_clear(L);
    }

    if (ok)
        acb_set_round(res, Y, prec);

cleanup:
    acb_clear(z);
    acb_clear(m);
    acb_clear(R);
    acb_clear(G);
    acb_clear(Y);
    mag_clear(r);
    mag_clear(e);

    return ok;
}

/* Dispatch from acb_hypgeom_gamma, acb_hypgeom_rgamma and
   acb_hypgeom_lgamma: at the effective precision min(prec, acc + 20),
   from ACB_GAMMA_BSGS_PREC bits, and for |Re(x)|, |Im(x)| < wp / 64. */
int
_acb_hypgeom_gamma_bsgs_dispatch(acb_t res, const acb_t x, int kind, slong prec)
{
    slong acc, wp;

    if (prec < ACB_GAMMA_BSGS_PREC || !acb_is_finite(x))
        return 0;

    acc = acb_rel_accuracy_bits(x);
    wp = FLINT_MIN(prec, acc + 20);

    if (wp < ACB_GAMMA_BSGS_PREC ||
        arf_cmpabs_ui(arb_midref(acb_realref(x)), wp / 64) >= 0 ||
        arf_cmpabs_ui(arb_midref(acb_imagref(x)), wp / 64) >= 0)
        return 0;

    if (!_acb_hypgeom_gamma_bsgs(res, x, kind, wp))
        return 0;

    acb_set_round(res, res, prec);
    return 1;
}

void
acb_hypgeom_gamma_bsgs(acb_t res, const acb_t x, slong prec)
{
    if (!_acb_hypgeom_gamma_bsgs(res, x, 0, prec))
        acb_hypgeom_gamma(res, x, prec);
}
