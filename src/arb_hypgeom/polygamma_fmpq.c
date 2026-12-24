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
#include "fmpq.h"
#include "arb.h"
#include "arb_poly.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    Factorial series (Nielsen)

        psi(z) - psi(z - a - eps) = sum_{n>=1} (a + eps)_n / (n (z)_n),

    which for a = 0 gives psi^(m)(z) = (-1)^(m+1) m! [eps^m] of the sum. It
    is the expansion of psi^(m)(z) = -int_0^1 x^(z-1) log^m(x)/(1-x) dx in
    powers of 1 - x. For z > 0 and a >= 0 all terms of all coefficients are
    nonnegative.

    Binary splitting with z = Az/b, a = Aa/b: the term ratio is
    (Aa + (n-1) b + b eps) / (Az + (n-1) b) times (n-1)/n, so with
    P_n = b (n-1) + Aa + b eps, Q_n = Az + (n-1) b, B_n = n, the sum over
    [n0, n1) is T / (B Q) with T = B_R Q_R T_L + B_L P_L T_R. The products
    are exact while they are small and in ball arithmetic above (no
    cancellation occurs: all quantities are nonnegative).
*/

typedef struct
{
    const fmpz * Aa;
    const fmpz * Az;
    const fmpz * b;
    slong len;
    int drop;       /* a = 0: (eps)_n = eps (1 + eps)_(n-1), drop the factor eps */
}
fs_ctx_struct;

/* leaf n: P = Aa + (n-1) b + b eps (P = b if drop and n = 1),
   Q = Az + (n-1) b, B = n */
static void
_fs_leaf(fmpz * P, fmpz_t Q, fmpz_t B, const fs_ctx_struct * C, slong n)
{
    slong len = C->len;

    _fmpz_vec_zero(P, len);

    if (C->drop && n == 1)
    {
        fmpz_set(P, C->b);
    }
    else
    {
        fmpz_mul_si(P, C->b, n - 1);
        fmpz_add(P, P, C->Aa);
        if (len > 1)
            fmpz_set(P + 1, C->b);
    }

    fmpz_mul_si(Q, C->b, n - 1);
    fmpz_add(Q, Q, C->Az);
    fmpz_set_si(B, n);
}

/* res = A * (c0 + c1 eps) mod eps^len */
static void
_fmpz_jet_mul_linear(fmpz * res, const fmpz * A, const fmpz_t c0, const fmpz_t c1, slong len)
{
    slong i;

    for (i = len - 1; i >= 1; i--)
    {
        fmpz_mul(res + i, A + i, c0);
        if (!fmpz_is_zero(c1))
            fmpz_addmul(res + i, A + i - 1, c1);
    }
    fmpz_mul(res, A, c0);
}

static void
_fs_bsplit_exact(fmpz * P, fmpz * T, fmpz_t Q, fmpz_t B, const fs_ctx_struct * C, slong n0, slong n1, int need_P)
{
    slong len = C->len;

    if (n1 - n0 <= 8)
    {
        /* direct accumulation: T = B_R Q_R T + B P T_R with leaves */
        fmpz *p, *t;
        fmpz_t q, bb, c;
        slong n;

        p = _fmpz_vec_init(len);
        t = _fmpz_vec_init(len);
        fmpz_init(q);
        fmpz_init(bb);
        fmpz_init(c);

        _fs_leaf(P, Q, B, C, n0);
        _fmpz_vec_set(T, P, len);

        for (n = n0 + 1; n < n1; n++)
        {
            _fs_leaf(p, q, bb, C, n);

            /* T = bb q T + B (P p) */
            _fmpz_jet_mul_linear(P, P, p, (len > 1) ? p + 1 : c, len);
            fmpz_mul(c, bb, q);
            _fmpz_vec_scalar_mul_fmpz(T, T, len, c);
            _fmpz_vec_scalar_addmul_fmpz(T, P, len, B);

            fmpz_mul(Q, Q, q);
            fmpz_mul(B, B, bb);
            fmpz_zero(c);
        }

        _fmpz_vec_clear(p, len);
        _fmpz_vec_clear(t, len);
        fmpz_clear(q);
        fmpz_clear(bb);
        fmpz_clear(c);
    }
    else
    {
        fmpz *P2, *T2, *t;
        fmpz_t Q2, B2, c;
        slong m = n0 + (n1 - n0) / 2;

        P2 = _fmpz_vec_init(len);
        T2 = _fmpz_vec_init(len);
        t = _fmpz_vec_init(len);
        fmpz_init(Q2);
        fmpz_init(B2);
        fmpz_init(c);

        _fs_bsplit_exact(P, T, Q, B, C, n0, m, 1);
        _fs_bsplit_exact(P2, T2, Q2, B2, C, m, n1, need_P);

        /* T = B2 Q2 T + B P T2 */
        if (len == 1)
            fmpz_mul(t, P, T2);
        else
            _fmpz_poly_mullow(t, P, len, T2, len, len);
        _fmpz_vec_scalar_mul_fmpz(t, t, len, B);
        fmpz_mul(c, B2, Q2);
        _fmpz_vec_scalar_mul_fmpz(T, T, len, c);
        _fmpz_vec_add(T, T, t, len);

        if (need_P)
        {
            if (len == 1)
                fmpz_mul(P, P, P2);
            else
            {
                _fmpz_poly_mullow(t, P, len, P2, len, len);
                _fmpz_vec_swap(P, t, len);
            }
        }

        fmpz_mul(Q, Q, Q2);
        fmpz_mul(B, B, B2);

        _fmpz_vec_clear(P2, len);
        _fmpz_vec_clear(T2, len);
        _fmpz_vec_clear(t, len);
        fmpz_clear(Q2);
        fmpz_clear(B2);
        fmpz_clear(c);
    }
}

/* shift target z >= FS_ALPHA prec (the total cost is flat around 0.7) */
#define FS_ALPHA 0.7

static void
_fs_bsplit(arb_ptr P, arb_ptr T, arb_t Q, arb_t B, const fs_ctx_struct * C, slong n0, slong n1, int need_P, slong prec)
{
    slong len = C->len;
    double bits;

    /* estimated size of the exact node */
    bits = (double) (n1 - n0) * (2 * (FLINT_BIT_COUNT(n1) + fmpz_bits(C->b)) +
        FLINT_MAX(fmpz_bits(C->Az), fmpz_bits(C->Aa)) + 2);

    if (bits < 2 * prec || n1 - n0 <= 8)
    {
        fmpz *eP, *eT;
        fmpz_t eQ, eB;
        slong i;

        eP = _fmpz_vec_init(len);
        eT = _fmpz_vec_init(len);
        fmpz_init(eQ);
        fmpz_init(eB);

        _fs_bsplit_exact(eP, eT, eQ, eB, C, n0, n1, need_P);

        for (i = 0; i < len; i++)
        {
            if (need_P)
                arb_set_round_fmpz(P + i, eP + i, prec);
            arb_set_round_fmpz(T + i, eT + i, prec);
        }
        arb_set_round_fmpz(Q, eQ, prec);
        arb_set_round_fmpz(B, eB, prec);

        _fmpz_vec_clear(eP, len);
        _fmpz_vec_clear(eT, len);
        fmpz_clear(eQ);
        fmpz_clear(eB);
    }
    else
    {
        arb_ptr P2, T2, t;
        arb_t Q2, B2, c;
        slong m = n0 + (n1 - n0) / 2;

        P2 = _arb_vec_init(len);
        T2 = _arb_vec_init(len);
        t = _arb_vec_init(len);
        arb_init(Q2);
        arb_init(B2);
        arb_init(c);

        _fs_bsplit(P, T, Q, B, C, n0, m, 1, prec);
        _fs_bsplit(P2, T2, Q2, B2, C, m, n1, need_P, prec);

        _arb_poly_mullow(t, P, len, T2, len, len, prec);
        _arb_vec_scalar_mul(t, t, len, B, prec);
        arb_mul(c, B2, Q2, prec);
        _arb_vec_scalar_mul(T, T, len, c, prec);
        _arb_vec_add(T, T, t, len, prec);

        if (need_P)
        {
            _arb_poly_mullow(t, P, len, P2, len, len, prec);
            _arb_vec_swap(P, t, len);
        }

        arb_mul(Q, Q, Q2, prec);
        arb_mul(B, B, B2, prec);

        _arb_vec_clear(P2, len);
        _arb_vec_clear(T2, len);
        _arb_vec_clear(t, len);
        arb_clear(Q2);
        arb_clear(B2);
        arb_clear(c);
    }
}

/*
    Tail bound. For 0 <= a + rho < z and n >= K,
    [eps^j] (a + eps)_n / (n (z)_n) <= rho^(-j) (a + rho)_n / (n (z)_n),
    the ratio of consecutive terms of the right side is at most
    (K + a + rho)/(K + z), and
    (a + rho)_K / (z)_K <= exp(-(z - a - rho) sum_{k<K} 1/(z + k))
                        <= (z / (z + K))^(z - a - rho).
    Hence the tail from K is at most
    rho^(-j) (z/(z+K))^(z-a-rho) (z+K) / (K (z - a - rho)).
    For j = 0 take rho = 0.
*/
static double
_fs_log2_tail(double z, double a, double K, slong j)
{
    double L, rho, best, v;
    int i;

    L = log1p(K / z);

    if (j == 0)
        return ((z - a) * log(z / (z + K)) + log((z + K) / (K * (z - a)))) * 1.4426950408889634;

    best = HUGE_VAL;
    for (i = 0; i < 3; i++)
    {
        rho = (i == 0) ? j / L : ((i == 1) ? 0.5 * (z - a) : 0.25 * (z - a));
        rho = FLINT_MIN(rho, 0.75 * (z - a));
        if (rho <= 0)
            continue;
        v = -j * log(rho) + (z - a - rho) * log(z / (z + K)) + log((z + K) / (K * (z - a - rho)));
        if (v < best)
            best = v;
    }

    return best * 1.4426950408889634;
}

/* rigorous version of the bound for given rho (as a double, used exactly) */
static void
_fs_tail_mag(mag_t res, const arb_t z, const arb_t a, ulong K, slong j, double rhod)
{
    arb_t t, u, rho;

    arb_init(t);
    arb_init(u);
    arb_init(rho);

    if (j == 0)
        rhod = 0.0;
    arb_set_d(rho, rhod);

    /* u = z - a - rho > 0 required */
    arb_sub(u, z, a, 53);
    arb_sub(u, u, rho, 53);

    if (!arb_is_positive(u))
    {
        mag_inf(res);
    }
    else
    {
        /* (z/(z+K))^(z-a-rho) = exp(-(z-a-rho) log1p(K/z)) */
        arb_set_ui(t, K);
        arb_div(t, t, z, 53);
        arb_log1p(t, t, 53);
        arb_mul(t, t, u, 53);
        arb_neg(t, t);
        arb_exp(t, t, 53);

        /* (z + K) / (K (z - a - rho)) */
        arb_add_ui(rho, z, K, 53);
        arb_mul(t, t, rho, 53);
        arb_div_ui(t, t, K, 53);
        arb_div(t, t, u, 53);

        if (j > 0)
        {
            arb_set_d(rho, rhod);
            arb_pow_ui(u, rho, j, 53);
            arb_div(t, t, u, 53);
        }

        arb_get_mag(res, t);
    }

    arb_clear(t);
    arb_clear(u);
    arb_clear(rho);
}

static double
_fs_best_rho(double z, double a, double K, slong j)
{
    double L, rho, best, v, bestrho;
    int i;

    L = log1p(K / z);
    best = HUGE_VAL;
    bestrho = 0.25 * (z - a);

    for (i = 0; i < 3; i++)
    {
        rho = (i == 0) ? j / L : ((i == 1) ? 0.5 * (z - a) : 0.25 * (z - a));
        rho = FLINT_MIN(rho, 0.75 * (z - a));
        if (rho <= 0)
            continue;
        v = -j * log(rho) + (z - a - rho) * log(z / (z + K)) + log((z + K) / (K * (z - a - rho)));
        if (v < best)
        {
            best = v;
            bestrho = rho;
        }
    }

    return bestrho;
}

/*
    S(eps) = sum_{n>=1} (a + eps)_n / (n (z)_n) mod eps^len, with a = Aa/b >= 0,
    z = Az/b > a; the terms are summed up to the least K with tail at most
    2^(-prec) times target_j = 1/(max(j,1) (z+j)^j) for every j < len (for
    a > 0 and j = 0, relative to the first term a/z), and the tail bound is
    added.
*/
void
_arb_hypgeom_factorial_series_fmpq(arb_ptr res, const fmpz_t Aa, const fmpz_t Az, const fmpz_t b,
    slong len, slong prec)
{
    fs_ctx_struct C;
    double zd, ad, lt, tg;
    slong K, j, wp, lo, hi;
    arb_ptr P, T;
    arb_t Q, B, za, aa;
    mag_t e;

    zd = fmpz_get_d(Az) / fmpz_get_d(b);
    ad = fmpz_get_d(Aa) / fmpz_get_d(b);

    /* least K by doubling and bisection */
    lo = 0;
    hi = 8;
    for (;;)
    {
        int ok = 1;
        for (j = 0; j < len && ok; j++)
        {
            if (j == 0 && fmpz_is_zero(Aa))
                continue;
            lt = _fs_log2_tail(zd, ad, (double) hi, j);
            tg = (j == 0) ? log2(ad / zd) : -log2((double) j) - j * log2(zd + j);
            if (lt > tg - prec)
                ok = 0;
        }
        if (ok)
            break;
        lo = hi;
        hi *= 2;
    }
    while (hi - lo > 1)
    {
        slong mid = lo + (hi - lo) / 2;
        int ok = 1;
        for (j = 0; j < len && ok; j++)
        {
            if (j == 0 && fmpz_is_zero(Aa))
                continue;
            lt = _fs_log2_tail(zd, ad, (double) mid, j);
            tg = (j == 0) ? log2(ad / zd) : -log2((double) j) - j * log2(zd + j);
            if (lt > tg - prec)
                ok = 0;
        }
        if (ok)
            hi = mid;
        else
            lo = mid;
    }
    K = hi;

    wp = prec + 2 * FLINT_BIT_COUNT(K) + 10;

    C.Aa = Aa;
    C.Az = Az;
    C.b = b;
    C.drop = fmpz_is_zero(Aa);
    C.len = C.drop ? len - 1 : len;

    P = _arb_vec_init(len);
    T = _arb_vec_init(len);
    arb_init(Q);
    arb_init(B);
    arb_init(za);
    arb_init(aa);
    mag_init(e);

    if (C.len > 0)
        _fs_bsplit(P, T, Q, B, &C, 1, K + 1, 0, wp);

    arb_mul(Q, Q, B, wp);
    if (C.drop)
    {
        arb_zero(res);
        for (j = 1; j < len; j++)
            arb_div(res + j, T + j - 1, Q, prec);
    }
    else
    {
        for (j = 0; j < len; j++)
            arb_div(res + j, T + j, Q, prec);
    }

    /* tail from K + 1 */
    arb_set_fmpz(za, Az);
    arb_div_fmpz(za, za, b, 53);
    arb_set_fmpz(aa, Aa);
    arb_div_fmpz(aa, aa, b, 53);

    for (j = 0; j < len; j++)
    {
        if (j == 0 && fmpz_is_zero(Aa))
            continue;
        _fs_tail_mag(e, za, aa, K + 1, j, _fs_best_rho(zd, ad, (double) (K + 1), j));
        arb_add_error_mag(res + j, e);
    }

    _arb_vec_clear(P, len);
    _arb_vec_clear(T, len);
    arb_clear(Q);
    arb_clear(B);
    arb_clear(za);
    arb_clear(aa);
    mag_clear(e);
}

/* prod_(i<r) (a + i b - b eps) mod eps^len, exact below about prec/4 bits */
static void
_shift_jet(arb_ptr res, const fmpz_t a, const fmpz_t b, slong i0, slong i1, slong len, slong prec)
{
    double bits = (double) (i1 - i0) * (FLINT_BIT_COUNT(FLINT_ABS(i1) + 1) + fmpz_bits(b) + 1) + fmpz_bits(a);

    if (bits < prec / 4 || i1 - i0 == 1)
    {
        fmpz *R, *f;
        slong i;

        R = _fmpz_vec_init(2 * len);
        f = _fmpz_vec_init(len);

        fmpz_one(R);
        for (i = i0; i < i1; i++)
        {
            fmpz_mul_si(f, b, i);
            fmpz_add(f, f, a);
            if (len > 1)
                fmpz_neg(f + 1, b);
            _fmpz_poly_mullow(R + len, R, len, f, FLINT_MIN(len, 2), len);
            _fmpz_vec_swap(R, R + len, len);
        }

        for (i = 0; i < len; i++)
            arb_set_round_fmpz(res + i, R + i, prec);

        _fmpz_vec_clear(R, 2 * len);
        _fmpz_vec_clear(f, len);
    }
    else
    {
        arb_ptr U, W;
        slong m = i0 + (i1 - i0) / 2;

        U = _arb_vec_init(len);
        W = _arb_vec_init(len);
        _shift_jet(U, a, b, i0, m, len, prec);
        _shift_jet(W, a, b, m, i1, len, prec);
        _arb_poly_mullow(res, U, len, W, len, len, prec);
        _arb_vec_clear(U, len);
        _arb_vec_clear(W, len);
    }
}

/* res[s] = sum_{i<r} (x + i)^(-s) for 2 <= s < len (other entries unused),
   x = a/b exact, not a nonpositive integer */
static void
_power_sums_fmpq(arb_ptr res, const fmpz_t a, const fmpz_t b, ulong r, slong len, slong prec)
{
    arb_ptr R, L;
    double xd, m, H;
    slong wp, s;

    /* the logarithm of the jet cancels by about (H m)^s, where m = min |x+i|
       and H = sum 1/|x+i| <= 2/m + 2 log(1 + r/m) */
    xd = fmpz_get_d(a) / fmpz_get_d(b);
    if (xd >= 0)
        m = xd;
    else
        m = fabs(xd - floor(xd + 0.5));
    m = FLINT_MAX(m, 1e-300);
    H = 2.0 / m + 2.0 * log1p(r / m);
    wp = prec + (slong) (len * log2(2.0 + H * FLINT_MAX(m, 1.0))) + 2 * FLINT_BIT_COUNT(r) + 20;

    R = _arb_vec_init(len);
    L = _arb_vec_init(len);

    _shift_jet(R, a, b, 0, r, len, wp);
    if (arb_is_negative(R))
        _arb_vec_neg(R, R, len);
    _arb_poly_log_series(L, R, len, len, wp);

    /* [eps^s] log prod (x + i - eps) = -sum (x+i)^(-s) / s; the factor
       b^r only affects the constant term */
    for (s = 2; s < len; s++)
        arb_mul_si(res + s, L + s, -s, prec);

    _arb_vec_clear(R, len);
    _arb_vec_clear(L, len);
}

/* Whether the factorial series (with the coefficients of index up to
   jmax, jmax >= 1 for polygamma, 0 for the digamma function) is faster
   than the Stirling series at the rational x. Crossovers measured against
   the improved Stirling series: about 7000 bits for psi' at small x of
   small height, 18000 bits for psi^(5), 10000 bits for psi, higher for
   larger heights and for x beyond the shift target. */
int
_arb_hypgeom_factorial_series_fmpq_use(const fmpq_t x, slong jmax, slong prec)
{
    double T, h, xd;

    if (prec < 4096)
        return 0;

    h = fmpz_bits(fmpq_numref(x)) + fmpz_bits(fmpq_denref(x));
    xd = fabs(fmpq_get_d(x));

    if (jmax == 0)
    {
        /* needs a harmonic number of length about x */
        if (xd > 2.0 * prec)
            return 0;
        T = 10000.0;
    }
    else
    {
        T = 4500.0 + 2700.0 * jmax;
    }

    T *= 1.0 + h / 50.0;

    if (xd > FS_ALPHA * prec)
        T *= 1.0 + log2(xd / (FS_ALPHA * prec));

    return prec >= T;
}

/* res[m] = [eps^m] (psi(x) - psi(x - eps)) for 1 <= m < len, res[0] = 0;
   x rational, not a nonpositive integer */
void
_arb_hypgeom_psi_diff_fmpq_jet(arb_ptr res, const fmpq_t x, slong len, slong prec)
{
    fmpz_t A, zero;
    double xd;
    slong r, wp, m;
    arb_ptr S, Pw;

    if (len <= 0)
        return;

    arb_zero(res);
    if (len == 1)
        return;

    xd = fmpq_get_d(x);
    r = 0;
    if (xd < FS_ALPHA * prec)
        r = (slong) ceil(FS_ALPHA * prec - xd);

    wp = prec + 2 * FLINT_BIT_COUNT(prec) + 10;

    fmpz_init(A);
    fmpz_init(zero);
    S = _arb_vec_init(len);
    Pw = _arb_vec_init(len + 1);

    /* z = x + r */
    fmpz_set(A, fmpq_numref(x));
    fmpz_addmul_ui(A, fmpq_denref(x), r);

    _arb_hypgeom_factorial_series_fmpq(S, zero, A, fmpq_denref(x), len, wp);

    if (r != 0)
    {
        /* F_x[m] = F_z[m] + sum_{i<r} (x+i)^(-m-1) */
        _power_sums_fmpq(Pw, fmpq_numref(x), fmpq_denref(x), r, len + 1, wp);
        for (m = 1; m < len; m++)
            arb_add(S + m, S + m, Pw + m + 1, wp);
    }

    for (m = 1; m < len; m++)
        arb_set_round(res + m, S + m, prec);

    fmpz_clear(A);
    fmpz_clear(zero);
    _arb_vec_clear(S, len);
    _arb_vec_clear(Pw, len + 1);
}

/* psi(x) for rational x, 0 < x <= about prec, by
   psi(x) = H_{c-1} - gamma - sum_{i<r} 1/(x+i) + sum_{n>=1} (f)_n/(n (z)_n),
   z = x + r >= prec/2, c = floor(z), f = z - c */
void
_arb_hypgeom_digamma_fmpq_factorial(arb_t res, const fmpq_t x, slong prec)
{
    fmpz_t A, c, f, P, Q;
    fmpq_t h;
    double xd;
    slong r, wp;
    arb_t s, t;

    xd = fmpq_get_d(x);
    r = 0;
    if (xd < FS_ALPHA * prec)
        r = (slong) ceil(FS_ALPHA * prec - xd);

    wp = prec + 2 * FLINT_BIT_COUNT(prec) + 10;

    fmpz_init(A);
    fmpz_init(c);
    fmpz_init(f);
    fmpz_init(P);
    fmpz_init(Q);
    fmpq_init(h);
    arb_init(s);
    arb_init(t);

    fmpz_set(A, fmpq_numref(x));
    fmpz_addmul_ui(A, fmpq_denref(x), r);
    fmpz_fdiv_qr(c, f, A, fmpq_denref(x));    /* z = c + f/b */

    /* sum (f)_n / (n (z)_n) */
    _arb_hypgeom_factorial_series_fmpq(s, f, A, fmpq_denref(x), 1, wp);

    /* H_{c-1} - gamma */
    fmpq_harmonic_ui(h, fmpz_get_ui(c) - 1);
    arb_set_fmpq(t, h, wp);
    arb_add(s, s, t, wp);
    arb_const_euler(t, wp);
    arb_sub(s, s, t, wp);

    if (r != 0)
    {
        /* sum_{i<r} 1/(x+i) via the logarithmic derivative of the product;
           for x < 0 the derivative of the product cancels somewhat */
        arb_ptr R;
        slong wp2 = wp;
        if (xd < 0)
        {
            double m = fabs(xd - floor(xd + 0.5));
            m = FLINT_MAX(m, 1e-300);
            wp2 += (slong) log2(2.0 + (2.0 / m + 2.0 * log1p(r / m))) + 10;
        }
        R = _arb_vec_init(2);
        _shift_jet(R, fmpq_numref(x), fmpq_denref(x), 0, r, 2, wp2);
        /* [eps] log prod (x + i - eps) = -sum 1/(x+i) */
        arb_div(t, R + 1, R, wp);
        arb_add(s, s, t, wp);
        _arb_vec_clear(R, 2);
    }

    arb_set_round(res, s, prec);

    fmpz_clear(A);
    fmpz_clear(c);
    fmpz_clear(f);
    fmpz_clear(P);
    fmpz_clear(Q);
    fmpq_clear(h);
    arb_clear(s);
    arb_clear(t);
}

void
arb_hypgeom_polygamma_fmpq_ui(arb_t res, ulong m, const fmpq_t x, slong prec)
{
    if (m == 0)
    {
        arb_hypgeom_digamma_fmpq(res, x, prec);
        return;
    }

    if (fmpz_is_one(fmpq_denref(x)) && fmpz_sgn(fmpq_numref(x)) <= 0)
    {
        arb_indeterminate(res);
        return;
    }

    if (m < (ulong) prec && _arb_hypgeom_factorial_series_fmpq_use(x, m, prec))
    {
        arb_ptr F;
        arb_t f;
        slong wp = prec + 2 * FLINT_BIT_COUNT(m) + 5;

        F = _arb_vec_init(m + 1);
        arb_init(f);

        /* psi^(m)(x) = (-1)^(m+1) m! [eps^m] (psi(x) - psi(x - eps)) */
        _arb_hypgeom_psi_diff_fmpq_jet(F, x, m + 1, wp);
        arb_fac_ui(f, m, wp);
        arb_mul(res, F + m, f, prec);
        if (m % 2 == 0)
            arb_neg(res, res);

        _arb_vec_clear(F, m + 1);
        arb_clear(f);
    }
    else
    {
        arb_t t;
        arb_init(t);
        arb_set_fmpq(t, x, prec + 20);
        arb_hypgeom_polygamma_ui(res, m, t, prec);
        arb_clear(t);
    }
}

/* The same for the jet j0 <= j < j0 + len of log Gamma (j >= 2 from the
   factorial series). The Stirling jet costs about len times the series
   while the factorial series of length jmax costs much less per
   coefficient, so for len >= 2 the crossover is about 6000 bits whatever
   the length. If j0 <= 1, log Gamma(x) and psi(x) must be computed
   separately, which is cheap only for the special denominators. */
int
_arb_hypgeom_factorial_series_fmpq_use_jet(const fmpq_t x, slong j0, slong len, slong prec)
{
    double T, h, xd;
    ulong q;

    if (j0 + len - 1 < 2)
        return 0;

    if (len == 1 || (len == 2 && j0 <= 1))
        return _arb_hypgeom_factorial_series_fmpq_use(x, j0 + len - 2, prec);

    if (prec < 4096)
        return 0;

    h = fmpz_bits(fmpq_numref(x)) + fmpz_bits(fmpq_denref(x));
    xd = fabs(fmpq_get_d(x));

    T = 6000.0 * (1.0 + h / 50.0);

    if (xd > FS_ALPHA * prec)
        T *= 1.0 + log2(xd / (FS_ALPHA * prec));

    q = fmpz_fits_si(fmpq_denref(x)) ? fmpz_get_ui(fmpq_denref(x)) : 0;
    if (j0 <= 1 && !(q == 1 || q == 2 || q == 3 || q == 4 || q == 6))
        T *= 2.0;

    return prec >= T;
}

void
arb_hypgeom_lgamma_fmpq_jet(arb_ptr res, const fmpq_t x, slong j0, slong len, slong prec)
{
    slong i, jtop, wp;

    if (len <= 0)
        return;

    if (j0 < 0)
        flint_throw(FLINT_ERROR, "(%s): j0 < 0\n", __func__);

    if (fmpz_is_one(fmpq_denref(x)) && fmpz_sgn(fmpq_numref(x)) <= 0)
    {
        _arb_vec_indeterminate(res, len);
        return;
    }

    jtop = j0 + len - 1;

    /* coefficients of index >= 2 from the factorial series when faster */
    if (_arb_hypgeom_factorial_series_fmpq_use_jet(x, j0, len, prec))
    {
        arb_ptr F;
        slong N = jtop;     /* [eps^m] F for m < N */

        wp = prec + 2 * FLINT_BIT_COUNT(jtop) + 5;
        F = _arb_vec_init(N);

        /* [eps^j] log Gamma(x + eps) = psi^(j-1)(x)/j! = (-1)^j F[j-1] / j */
        _arb_hypgeom_psi_diff_fmpq_jet(F, x, N, wp);

        for (i = 0; i < len; i++)
        {
            slong j = j0 + i;

            if (j == 0)
            {
                if (fmpq_sgn(x) > 0)
                    arb_hypgeom_lgamma_fmpq(res + i, x, prec);
                else
                    arb_indeterminate(res + i);
            }
            else if (j == 1)
            {
                arb_hypgeom_digamma_fmpq(res + i, x, prec);
            }
            else
            {
                arb_div_ui(res + i, F + j - 1, j, prec);
                if (j & 1)
                    arb_neg(res + i, res + i);
            }
        }

        _arb_vec_clear(F, N);
    }
    else
    {
        arb_t t;
        arb_init(t);
        wp = prec + 20 + 2 * FLINT_BIT_COUNT(jtop);

        ulong q = fmpz_fits_si(fmpq_denref(x)) ? fmpz_get_ui(fmpq_denref(x)) : 0;

        if (j0 <= 1 && (q == 1 || q == 2 || q == 3 || q == 4 || q == 6))
        {
            /* the special methods for log Gamma and psi at rationals with
               these denominators are much cheaper than the Stirling jet */
            for (i = 0; i < len && j0 + i <= 1; i++)
            {
                if (j0 + i == 0)
                {
                    if (fmpq_sgn(x) > 0)
                        arb_hypgeom_lgamma_fmpq(res + i, x, prec);
                    else
                        arb_indeterminate(res + i);
                }
                else
                    arb_hypgeom_digamma_fmpq(res + i, x, prec);
            }

            if (i < len)
            {
                arb_set_fmpq(t, x, wp);
                arb_hypgeom_lgamma_jet(res + i, t, j0 + i, len - i, prec);
            }
        }
        else
        {
            arb_set_fmpq(t, x, wp);
            arb_hypgeom_lgamma_jet(res, t, j0, len, prec);
        }

        arb_clear(t);
    }
}
