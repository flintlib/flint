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
#include "double_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "arb.h"
#include "arb/impl.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    Gamma(z) for full-precision z of moderate size, by the incomplete gamma
    split (as in arb_hypgeom_gamma_fmpq_general_off1)

        Gamma(z) = N^z e^-N [ 1F1(1; 1+z; N) / z + 2F0(1, 1-z; ; -1/N) / N ]

    for z in [1, 2], with both partial sums evaluated by baby-step
    giant-step with exact giant-step polynomials.

    A block of g consecutive terms of a series with term ratio r(x + l),
    l = 0..g-1, acts on the state (partial sum, term) as an upper triangular
    2 x 2 matrix whose entries are polynomials in x with integer
    coefficients, independent of z:

        1F1:  t_(k+1) = N t_k / (y + k):    block [[P(x), A(x)], [0, N^g]] / P(x),
              P(x) = (x)_g,  A(x) = sum_(i<g) N^i (x + i)_(g - i)
        2F0:  t_(k+1) = -(y + k) t_k / N:   block [[N^g, B(x)], [0, (-1)^g P(x)]] / N^g,
              B(x) = sum_(l<g) N^(g - l) (-1)^l (x)_l

    The values of P, A (or B) at the giant-step points x = y + j g,
    j = 0..w-1, are computed by _arb_hypgeom_bsgs_values from exact values
    at integer nodes (binary splitting of the 2 x 2 products) as
    R(x) g! W! / j!, and combined by a projective Horner pass with exact
    integer multipliers.

    The working precision covers the spread of each vector of giant-step
    values (each enters the Horner pass multiplicatively, so each needs full
    relative accuracy, while the values are computed with errors relative
    to the largest), plus the growth of the binomial sums.

    The 2F0 series is shifted by two terms,
    sum_k (y)_k u^k = 1 + y u + y (y + 1) u^2 sum_k (y + 2)_k u^k,
    so that the giant steps start at y + 2 = 3 - z in [1, 2] and the values
    (x)_g stay away from zero.
*/

#define C_LOG2 0.69314718055994530942
#define C_EXP1 2.7182818284590452354

/* the split N = alpha log(2) wp and the giant step g = gc sqrt(n) */
#define GAMMA_BSGS_ALPHA 0.52
#define GAMMA_BSGS_GC 0.7

/* the crossover with the Stirling series with the Bernoulli numbers
   cached (measured: 0.8x at 1.5e5 and 2e5 bits, 0.8-1.2x at 2.5e5,
   1.2-1.5x at 3e5, 2.3x at 1e6; against the first Stirling evaluation,
   which fills the cache, 5x at 1e6); the speedup is about the same for
   |x| up to wp/64 */
#define GAMMA_BSGS_PREC ARB_HYPGEOM_GAMMA_BSGS_PREC

/* (p, a, n) ~ [[p, a], [0, n]] */
typedef void (*_ut_leaf)(fmpz_t p, fmpz_t a, fmpz_t n, const fmpz_t x, slong l, const fmpz_t N);

static void
_leaf_1f1(fmpz_t p, fmpz_t a, fmpz_t n, const fmpz_t x, slong l, const fmpz_t N)
{
    fmpz_add_ui(p, x, l);
    fmpz_set(a, p);
    fmpz_set(n, N);
}

static void
_leaf_2f0(fmpz_t p, fmpz_t a, fmpz_t n, const fmpz_t x, slong l, const fmpz_t N)
{
    fmpz_set(p, N);
    fmpz_set(a, N);
    fmpz_add_ui(n, x, l);
    fmpz_neg(n, n);
}

/* product of the steps l0..l1-1, later steps on the left */
static void
_ut_bsplit(fmpz_t p, fmpz_t a, fmpz_t n, _ut_leaf leaf, const fmpz_t x,
    slong l0, slong l1, const fmpz_t N)
{
    if (l1 - l0 == 1)
    {
        leaf(p, a, n, x, l0, N);
    }
    else
    {
        fmpz_t p2, a2, n2;
        slong m = l0 + (l1 - l0) / 2;

        fmpz_init(p2);
        fmpz_init(a2);
        fmpz_init(n2);

        _ut_bsplit(p, a, n, leaf, x, l0, m, N);
        _ut_bsplit(p2, a2, n2, leaf, x, m, l1, N);

        /* [[p2, a2], [0, n2]] [[p, a], [0, n]] */
        fmpz_mul(a, a, p2);
        fmpz_addmul(a, a2, n);
        fmpz_mul(p, p, p2);
        fmpz_mul(n, n, n2);

        fmpz_clear(p2);
        fmpz_clear(a2);
        fmpz_clear(n2);
    }
}

/* the exact values of the varying diagonal entry (P for 1F1, (-1)^g P
   for 2F0) and of the top right entry (A or B) of the block at the
   nodes x = g (t0 + i), i = 0..g (type 0: 1F1, type 1: 2F0) */
void
_arb_hypgeom_gamma_bsgs_nodes(fmpz * vd, fmpz * va, int type, const fmpz_t t0,
    const fmpz_t N, slong g)
{
    fmpz_t x, p, a, n;
    slong i;

    fmpz_init(x);
    fmpz_init(p);
    fmpz_init(a);
    fmpz_init(n);

    for (i = 0; i <= g; i++)
    {
        fmpz_add_ui(x, t0, i);
        fmpz_mul_ui(x, x, g);
        _ut_bsplit(p, a, n, (type == 0) ? _leaf_1f1 : _leaf_2f0, x, 0, g, N);
        fmpz_swap(vd + i, (type == 0) ? p : n);
        fmpz_swap(va + i, a);
    }

    fmpz_clear(x);
    fmpz_clear(p);
    fmpz_clear(a);
    fmpz_clear(n);
}

/* the giant-step values D_j (varying diagonal entry) and A_j (top right
   entry) at x = y + j g, j < w, times g! W! / j!, for exact y >= 1 */
static void
_block_values(arb_ptr D, arb_ptr A, int type,
    const arf_t y, const fmpz_t N, slong g, slong w, slong wp)
{
    fmpz_t t0, x;
    fmpz *vd, *va;
    arb_t aa;

    fmpz_init(t0);
    fmpz_init(x);
    vd = _fmpz_vec_init(g + 1);
    va = _fmpz_vec_init(g + 1);
    arb_init(aa);

    /* t0 = floor(y / g), a = y/g - t0 */
    arf_get_fmpz(t0, y, ARF_RND_FLOOR);
    fmpz_fdiv_q_ui(t0, t0, g);
    fmpz_mul_ui(x, t0, g);
    arb_set_arf(aa, y);
    arb_sub_fmpz(aa, aa, x, wp);
    arb_div_ui(aa, aa, g, wp);

    _arb_hypgeom_gamma_bsgs_nodes(vd, va, type, t0, N, g);

    _arb_hypgeom_bsgs_values(D, vd, g, aa, w, wp);
    _arb_hypgeom_bsgs_values(A, va, g, aa, w, wp);

    fmpz_clear(t0);
    fmpz_clear(x);
    _fmpz_vec_clear(vd, g + 1);
    _fmpz_vec_clear(va, g + 1);
    arb_clear(aa);
}

/* log of the block entries (x)_g and A(x) or B(x) */
static double
_log_entry_d(double x, slong g)
{
    return lgamma(x + g) - lgamma(x);
}

static double
_log_entry_a(int type, double x, double N, slong g)
{
    double la, t, logN = log(N);
    slong i;

    if (type == 0)
    {
        /* A(x) = sum_i N^i (x + i)_(g - i), positive terms */
        la = -HUGE_VAL;
        for (i = 0; i < g; i++)
        {
            t = i * logN + lgamma(x + g) - lgamma(x + i);
            la = FLINT_MAX(la, t);
        }
    }
    else
    {
        /* B(x) = N^g sum_l (x)_l (-1/N)^l, between N^g (1 - x/N)
           and N^g for x < N */
        la = g * logN + log(FLINT_MAX(1.0 - x / N, 0.01));
    }

    return la;
}

/* Bits lost in the giant-step values (in double precision, where the
   logarithms of the gamma function are below 2^32 so that the absolute
   errors are tiny): log2(max_j V_j / min_j V_j) for each vector of
   scaled values V_j = R(y + j g) g! W! / j! (sampled), since each is
   computed with an error relative to the largest; plus, when the nodes
   g (t0 + i), i <= g, extend beyond the last point y + W g, the excess
   of the largest node value over the largest value, which the forward
   differences carry. */
static double
_spread(int type, double y, double N, slong g, slong w)
{
    double dmin, dmax, amin, amax, x, ld, la, sc, ex;
    slong j, step;

    dmin = amin = HUGE_VAL;
    dmax = amax = -HUGE_VAL;
    step = FLINT_MAX(1, w / 64);

    for (j = 0; ; j += step)
    {
        if (j >= w)
            j = w - 1;

        x = y + (double) j * g;
        sc = -lgamma(j + 1.0);
        ld = _log_entry_d(x, g) + sc;
        la = _log_entry_a(type, x, N, g) + sc;

        dmin = FLINT_MIN(dmin, ld);
        dmax = FLINT_MAX(dmax, ld);
        amin = FLINT_MIN(amin, la);
        amax = FLINT_MAX(amax, la);

        if (j == w - 1)
            break;
    }

    /* the entries increase with x */
    x = (double) g * (floor(y / g) + g);
    ex = _log_entry_d(x, g) - _log_entry_d(y + (double) (w - 1) * g, g);
    ex = FLINT_MAX(ex, _log_entry_a(type, x, N, g) - _log_entry_a(type, y + (double) (w - 1) * g, N, g));
    ex = FLINT_MAX(ex, 0.0);

    return (FLINT_MAX(dmax - dmin, amax - amin) + ex) / C_LOG2;
}

slong
_arb_hypgeom_gamma_bsgs_wp(int type, double y, const fmpz_t N, slong g, slong w, slong prec)
{
    double margin;

    margin = _spread(type, y, fmpz_get_d(N), g, w);
    margin += g + 1.6 * w + 2 * FLINT_BIT_COUNT(g * w) + 30;

    return prec + (slong) margin;
}

/* S = sum_(k < g w) N^k / (y)_k for exact y >= 1 */
static void
_sum_1f1_bsgs(arb_t S, const arf_t y, const fmpz_t N, slong g, slong w, slong prec)
{
    slong wp, j, W = w - 1;
    arb_ptr P, A;
    arb_t U, D;
    fmpz *Gj;
    fmpz_t f;

    wp = _arb_hypgeom_gamma_bsgs_wp(0, arf_get_d(y, ARF_RND_DOWN), N, g, w, prec);

    P = _arb_vec_init(w);
    A = _arb_vec_init(w);
    Gj = _fmpz_vec_init(w);
    arb_init(U);
    arb_init(D);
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
    arb_zero(U);
    arb_one(D);
    for (j = W; j >= 0; j--)
    {
        arb_mul_fmpz(U, U, Gj + j, wp);
        arb_addmul(U, A + j, D, wp);
        arb_mul(D, D, P + j, wp);
    }

    arb_div(S, U, D, prec);

    _arb_vec_clear(P, w);
    _arb_vec_clear(A, w);
    _fmpz_vec_clear(Gj, w);
    arb_clear(U);
    arb_clear(D);
    fmpz_clear(f);
}

/* S = sum_(k < g w) (y)_k (-1/N)^k for exact y >= 1 */
static void
_sum_2f0_bsgs(arb_t S, const arf_t y, const fmpz_t N, slong g, slong w, slong prec)
{
    slong wp, j, W = w - 1;
    arb_ptr P, B;
    arb_t U, D, t;
    fmpz_t G, f, jf;

    wp = _arb_hypgeom_gamma_bsgs_wp(1, arf_get_d(y, ARF_RND_DOWN), N, g, w, prec);

    P = _arb_vec_init(w);
    B = _arb_vec_init(w);
    arb_init(U);
    arb_init(D);
    arb_init(t);
    fmpz_init(G);
    fmpz_init(f);
    fmpz_init(jf);

    /* P_j = (-1)^g (x)_g g! W! / j!,  B_j = B(x) g! W! / j! */
    _block_values(P, B, 1, y, N, g, w, wp);

    /* S = (1 / (g! W! N^g)) R_0 with R_j = B_j + P_j (j+1)! R_(j+1) / G,
       G = g! W! N^g, as R = U / D:
       U_j = G B_j D_(j+1) + (j+1)! P_j U_(j+1),  D_j = G D_(j+1) */
    fmpz_pow_ui(G, N, g);
    fmpz_fac_ui(f, g);
    fmpz_mul(G, G, f);
    fmpz_fac_ui(f, W);
    fmpz_mul(G, G, f);

    fmpz_fac_ui(jf, w);
    arb_zero(U);
    arb_one(D);
    for (j = W; j >= 0; j--)
    {
        arb_mul(U, U, P + j, wp);
        arb_mul_fmpz(U, U, jf, wp);
        arb_mul(t, B + j, D, wp);
        arb_mul_fmpz(t, t, G, wp);
        arb_add(U, U, t, wp);
        arb_mul_fmpz(D, D, G, wp);
        fmpz_divexact_ui(jf, jf, j + 1);
    }

    arb_div(S, U, D, wp);
    arb_div_fmpz(S, S, G, prec);

    _arb_vec_clear(P, w);
    _arb_vec_clear(B, w);
    arb_clear(U);
    arb_clear(D);
    arb_clear(t);
    fmpz_clear(G);
    fmpz_clear(f);
    fmpz_clear(jf);
}

/* the number of terms and the giant step for a series of n terms */
static void
_choose_gw(slong * g, slong * w, slong n)
{
    *g = FLINT_MAX(2, (slong) (GAMMA_BSGS_GC * sqrt((double) n)));
    *w = FLINT_MAX(2, (n + *g - 1) / *g);
}

/* The parameters for working precision wp: the split N, and the giant
   steps and numbers of giant steps of the convergent series (g1 w1 terms)
   and of the asymptotic series (2 + g2 w2 terms, at most N so as to stop
   before the smallest term). */
void
_arb_hypgeom_gamma_bsgs_params(slong * Nl, slong * g1, slong * w1, slong * g2, slong * w2, slong wp)
{
    slong n, n2;
    double alpha;

    alpha = GAMMA_BSGS_ALPHA;
    *Nl = FLINT_MAX(alpha * C_LOG2 * wp, 8);
    alpha = *Nl / (C_LOG2 * wp);

    n = (1 - alpha) / d_lambertw((1 - alpha) / (alpha * C_EXP1)) * C_LOG2 * wp;
    n = FLINT_MAX(n, 4);
    _choose_gw(g1, w1, n);

    n2 = (alpha - 1) / d_lambertw_branch1((alpha - 1) / (alpha * C_EXP1)) * C_LOG2 * wp;
    n2 = FLINT_MAX(n2, 6);
    _choose_gw(g2, w2, n2 - 2);
    if (2 + *g2 * *w2 > *Nl)
        *w2 = FLINT_MAX(2, (*Nl - 2) / *g2);
    while (2 + *g2 * *w2 > *Nl && *g2 > 2)
        (*g2)--;
}

/* Gamma(z) for exact z in [1, 2] */
void
_arb_hypgeom_gamma_bsgs_mid(arb_t res, const arf_t z, slong prec)
{
    slong wp, wp2, Nl, n, n2, g1, w1, g2, w2;
    double alpha;
    fmpz_t N;
    arf_t y;
    arb_t S1, S2, t, u;
    mag_t err, err2;

    wp = prec + 30;

    _arb_hypgeom_gamma_bsgs_params(&Nl, &g1, &w1, &g2, &w2, wp);
    alpha = Nl / (C_LOG2 * wp);
    n = g1 * w1;
    wp2 = FLINT_MAX(wp * (1 - alpha), 30);
    n2 = 2 + g2 * w2;

    fmpz_init(N);
    arf_init(y);
    arb_init(S1);
    arb_init(S2);
    arb_init(t);
    arb_init(u);
    mag_init(err);
    mag_init(err2);

    fmpz_set_si(N, Nl);

    /* 1F1(1; 1+z; N) = sum_k N^k / (1+z)_k */
    arf_add_ui(y, z, 1, ARF_PREC_EXACT, ARF_RND_DOWN);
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
    arb_add_error_mag(S1, err);

    arb_set_arf(t, z);
    arb_div(S1, S1, t, wp);

    /* 2F0(1, 1-z; ; -1/N) = sum_k (1-z)_k u^k, u = -1/N
       = 1 + (1-z) u + (1-z)(2-z) u^2 sum_k (3-z)_k u^k */
    if (n2 > 2 && g2 >= 2)
    {
        arf_sub_ui(y, z, 3, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_neg(y, y);
        _sum_2f0_bsgs(S2, y, N, g2, w2, wp2);

        /* (1-z)(2-z) u^2 */
        arb_set_arf(t, z);
        arb_sub_ui(t, t, 1, wp2);
        arb_set_arf(u, z);
        arb_sub_ui(u, u, 2, wp2);
        arb_mul(t, t, u, wp2);
        arb_div_fmpz(t, t, N, wp2);
        arb_div_fmpz(t, t, N, wp2);
        arb_mul(S2, S2, t, wp2);

        /* + (1-z) u = (z - 1) / N */
        arb_set_arf(t, z);
        arb_sub_ui(t, t, 1, wp2);
        arb_div_fmpz(t, t, N, wp2);
        arb_add(S2, S2, t, wp2);
        arb_add_ui(S2, S2, 1, wp2);
    }
    else
    {
        arb_one(S2);
    }

    /* error: the first omitted term, |(1-z)_n2| / N^n2 <= n2! / N^n2 */
    mag_fac_ui(err, n2);
    mag_set_fmpz_lower(err2, N);
    mag_pow_ui_lower(err2, err2, n2);
    mag_div(err, err, err2);
    arb_add_error_mag(S2, err);
    arb_div_fmpz(S2, S2, N, wp2);

    /* N^z e^-N (S1 + S2) */
    arb_add(S1, S1, S2, wp);
    arb_log_fmpz(t, N, wp);
    arb_mul_arf(t, t, z, wp);
    arb_sub_fmpz(t, t, N, wp);
    arb_exp(t, t, wp);
    arb_mul(res, S1, t, prec);

    fmpz_clear(N);
    arf_clear(y);
    arb_clear(S1);
    arb_clear(S2);
    arb_clear(t);
    arb_clear(u);
    mag_clear(err);
    mag_clear(err2);
}

/*
    Gamma(x) (kind 0), 1/Gamma(x) (kind 1) or log Gamma(x) (kind 2, x > 0):
    reduces x = z + k with z in [1, 2) and an integer k, evaluates Gamma at
    the midpoint of the ball z, and propagates the radius r of z by
    |Gamma(z + e) - Gamma(z)| <= |Gamma(z)| (exp(2 |e|) - 1), valid since
    |psi| <= 2 on [1/2, 5/2]; the rising factorial (z)_k or (x)_(-k)
    is evaluated on the ball itself (for k < 0 by reflecting the factors
    that are negative). Returns 0 (without setting res) if
    the reduction is not applicable: non-finite x, |x| >= 2^24, radius
    above 1/8 (or above 2^(-3 - b) where b is the bit length of k), or
    x <= 0 for kind 2.
*/
int
_arb_hypgeom_gamma_bsgs(arb_t res, const arb_t x, int kind, slong prec)
{
    slong wp, k;
    arb_t z, R, G;
    mag_t e;
    int ok = 1;

    if (!arb_is_finite(x) || arf_cmpabs_2exp_si(arb_midref(x), 24) >= 0 ||
        mag_cmp_2exp_si(arb_radref(x), -3) > 0)
        return 0;

    if (kind == 2 && !arb_is_positive(x))
        return 0;

    wp = prec + 30;

    k = arf_get_si(arb_midref(x), ARF_RND_FLOOR) - 1;

    /* the radius of the rising factorial is about r log |k| relative;
       keep it well below 1 */
    if (k != 0 && mag_cmp_2exp_si(arb_radref(x), -3 - FLINT_BIT_COUNT(FLINT_ABS(k))) > 0)
        return 0;

    arb_init(z);
    arb_init(R);
    arb_init(G);
    mag_init(e);

    arb_sub_si(z, x, k, wp);

    if (arf_cmp_si(arb_midref(z), 1) < 0 || arf_cmp_si(arb_midref(z), 2) > 0)
    {
        /* rounding at the boundaries */
        ok = 0;
        goto cleanup;
    }

    _arb_hypgeom_gamma_bsgs_mid(G, arb_midref(z), wp);

    if (!mag_is_zero(arb_radref(z)))
    {
        mag_t t;
        mag_init(t);
        mag_mul_2exp_si(e, arb_radref(z), 1);
        mag_expm1(e, e);
        arb_get_mag(t, G);
        mag_mul(e, e, t);
        arb_add_error_mag(G, e);
        mag_clear(t);
    }

    if (k > 0)
    {
        arb_hypgeom_rising_ui_rec(R, z, k, wp);
    }
    else if (k < 0)
    {
        /* (x)_j = (-1)^(j+1) t (s)_(j-1) with j = -k, t = x + j - 1 in
           [0, 1) and s = 2 - j - x in (0, 1], both computed from x so that
           they have full relative accuracy near the poles, and with
           positive factors so that the rising factorial is evaluated
           without cancellation */
        arb_t t;
        ulong j = -k;

        arb_init(t);
        arb_add_ui(t, x, j - 1, wp);
        if (j >= 2)
        {
            arb_add_ui(R, x, j - 2, wp);
            arb_neg(R, R);
            arb_hypgeom_rising_ui_rec(R, R, j - 1, wp);
            arb_mul(R, R, t, wp);
        }
        else
        {
            arb_swap(R, t);
        }
        if (!(j & 1))
            arb_neg(R, R);
        arb_clear(t);
    }
    else
    {
        arb_one(R);
    }

    if (kind == 0)
    {
        if (k >= 0)
            arb_mul(res, G, R, prec);
        else
            arb_div(res, G, R, prec);
    }
    else if (kind == 1)
    {
        if (k >= 0)
        {
            arb_mul(G, G, R, wp);
            arb_inv(res, G, prec);
        }
        else
        {
            arb_div(res, R, G, prec);
        }
    }
    else
    {
        arb_log(G, G, wp);
        if (k != 0)
        {
            arb_log(R, R, wp);
            if (k > 0)
                arb_add(res, G, R, prec);
            else
                arb_sub(res, G, R, prec);
        }
        else
        {
            arb_set_round(res, G, prec);
        }
    }

cleanup:
    arb_clear(z);
    arb_clear(R);
    arb_clear(G);
    mag_clear(e);

    return ok;
}

/* Dispatch from arb_hypgeom_gamma, arb_hypgeom_rgamma and
   arb_hypgeom_lgamma: at the effective precision min(prec, acc + 20),
   from GAMMA_BSGS_PREC bits, and for |x| < wp / 64. */
int
_arb_hypgeom_gamma_bsgs_dispatch(arb_t res, const arb_t x, int kind, slong prec)
{
    slong acc, wp;

    if (prec < GAMMA_BSGS_PREC || !arb_is_finite(x))
        return 0;

    acc = arb_rel_accuracy_bits(x);
    wp = FLINT_MIN(prec, acc + 20);

    if (wp < GAMMA_BSGS_PREC || arf_cmpabs_ui(arb_midref(x), wp / 64) >= 0)
        return 0;

    if (!_arb_hypgeom_gamma_bsgs(res, x, kind, wp))
        return 0;

    arb_set_round(res, res, prec);
    return 1;
}

/* The number of fractional bits up to which an exact x is passed to
   arb_hypgeom_gamma_fmpq: prec / 50, but where the BSGS algorithm applies,
   prec / 400 (at 3e5 bits, the binary splitting with a denominator of
   2^b costs 1.5 s for b = 300 and 2.9 s for b = 800, against 2.6-3 s for
   the BSGS algorithm). */
slong
_arb_hypgeom_gamma_exact_frac_bits(const arf_t x, slong prec)
{
    if (prec >= GAMMA_BSGS_PREC && arf_cmpabs_ui(x, prec / 64) < 0)
        return prec / 400;

    return prec / 50;
}

void
arb_hypgeom_gamma_bsgs(arb_t res, const arb_t x, slong prec)
{
    if (!_arb_hypgeom_gamma_bsgs(res, x, 0, prec))
        arb_hypgeom_gamma(res, x, prec);
}
