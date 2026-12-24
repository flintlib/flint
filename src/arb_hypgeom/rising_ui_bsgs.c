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
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    Rising factorial (x)_n by baby-step giant-step with an exact giant-step
    polynomial and shifts of its values (fast multipoint evaluation on an
    arithmetic progression).

    With P_g(y) = (y)_g and Q(t) = P_g(g t), a polynomial of degree g with
    integer coefficients independent of x, (m)_(g w) = prod_(k<w) Q(t0 + a + k)
    where t0 = floor(m/g) and a = m/g - t0 in [0, 1), for the midpoint m of x.

    1. The exact values Q(t0 + i), i = 0..g, and their forward differences
       beta_l = Delta^l Q(t0) (integers).
    2. The Newton shift gamma_j = Delta^j Q(t0 + a) = sum_l beta_l binom(a, l - j),
       one product of an exact integer vector by a ball vector.
    3. The values V_k = Q(t0 + a + k) = sum_j binom(k, j) gamma_j
       = k!/(g! W!) sum_j [gamma_j g!/j!] [W!/(k - j)!], k = 0..W = w - 1,
       a second product with an exact integer kernel.
    4. The product of the V_k (a balanced product tree), times the exact
       integers prod k! / (g! W!)^w, and the remaining n - g w factors.

    Each step is ball arithmetic, so the result is rigorous at any working
    precision; the working precision is raised by the cancellation in step 3
    (bounded by log2 of max V_k / min V_k, plus the growth of the binomial
    sums) so that the result has the accuracy of a numerically stable
    product. The input radius is not passed through these steps: the
    midpoint is evaluated as an exact number, and the propagated error is
    added at the end with |(m + e)_n - (m)_n| <= |(m)_n| (exp(|e| S) - 1),
    S = sum_(k<n) 1/|m + k|.

    With g about sqrt(n), the cost is about sqrt(n) full multiplications
    (step 4) plus two integer polynomial products of length about sqrt(n)
    with entries of about the working precision (steps 2 and 3), against
    n/m full multiplications with m <= 60 for rectangular splitting. The
    exact integers of step 1 have about g log2(m + n) bits, which is why
    the algorithm is only used when m is not much larger than n.
*/

/* res[k] = sum_i A[i] B[k - i], k < len, A exact integers, B balls, by one
   integer polynomial product in fixed point: B_i = (M_i + e_i) 2^e with
   |e_i 2^e| <= rad(B_i) + 2^e, so the error of res[k] is bounded by
   max_i |e_i 2^e| times the sum of |A_i| over the window of k */
void
_arb_hypgeom_bsgs_mul_fixed(arb_ptr res, const fmpz * A, slong lenA, arb_srcptr B,
    slong lenB, slong len, slong prec)
{
    fmpz *M, *C, *P;
    slong i, k, e, emax = WORD_MIN;
    mag_t errB, t;
    fmpz_t ws;

    M = _fmpz_vec_init(lenB);
    C = _fmpz_vec_init(len);
    P = _fmpz_vec_init(lenA + 1);
    mag_init(errB);
    mag_init(t);
    fmpz_init(ws);

    for (i = 0; i < lenB; i++)
    {
        if (!arb_is_zero(B + i))
        {
            arb_get_mag(t, B + i);
            if (MAG_EXP(t) > emax)
                emax = MAG_EXP(t);
        }
    }

    if (emax == WORD_MIN)
    {
        _arb_vec_zero(res, len);
        goto cleanup;
    }

    e = emax - prec - 4;

    for (i = 0; i < lenB; i++)
    {
        arf_get_fmpz_fixed_si(M + i, arb_midref(B + i), e);
        if (mag_cmp(errB, arb_radref(B + i)) < 0)
            mag_set(errB, arb_radref(B + i));
    }
    mag_one(t);
    mag_mul_2exp_si(t, t, e);
    mag_add(errB, errB, t);

    _fmpz_poly_mulmid(C, (lenA >= lenB) ? A : M, FLINT_MAX(lenA, lenB),
        (lenA >= lenB) ? M : A, FLINT_MIN(lenA, lenB), 0, len);

    /* prefix sums of |A| */
    for (i = 0; i < lenA; i++)
    {
        if (fmpz_sgn(A + i) >= 0)
            fmpz_add(P + i + 1, P + i, A + i);
        else
            fmpz_sub(P + i + 1, P + i, A + i);
    }

    for (k = 0; k < len; k++)
    {
        slong lo = FLINT_MAX(0, k - lenB + 1), hi = FLINT_MIN(k, lenA - 1);

        arb_set_round_fmpz(res + k, C + k, prec);
        arb_mul_2exp_si(res + k, res + k, e);

        if (lo <= hi)
        {
            fmpz_sub(ws, P + hi + 1, P + lo);
            mag_set_fmpz(t, ws);
            mag_mul(t, t, errB);
            arb_add_error_mag(res + k, t);
        }
    }

cleanup:
    _fmpz_vec_clear(M, lenB);
    _fmpz_vec_clear(C, len);
    _fmpz_vec_clear(P, lenA + 1);
    mag_clear(errB);
    mag_clear(t);
    fmpz_clear(ws);
}

void
_arb_hypgeom_bsgs_prod_tree(arb_t res, arb_srcptr v, slong a, slong b, slong prec)
{
    if (b - a == 1)
    {
        arb_set_round(res, v + a, prec);
    }
    else if (b - a == 2)
    {
        arb_mul(res, v + a, v + a + 1, prec);
    }
    else
    {
        arb_t t;
        slong m = a + (b - a) / 2;
        arb_init(t);
        _arb_hypgeom_bsgs_prod_tree(res, v, a, m, prec);
        _arb_hypgeom_bsgs_prod_tree(t, v, m, b, prec);
        arb_mul(res, res, t, prec);
        arb_clear(t);
    }
}

/* log2 of (y + d)_g / (y)_g for y >= 1, computed without cancellation */
static double
_log2_rising_ratio(double y, double d, slong g)
{
    double s = 0.0;
    slong i;

    for (i = 0; i < g; i++)
        s += log1p(d / (y + i));

    return s * 1.4426950408889634;
}

/* Giant-step values of an integer polynomial: given the exact values
   vals[i] = R(t0 + i), i = 0..g, of a polynomial R of degree <= g with
   integer values, and a ball a (normally in [0, 1)), sets
   V[k] = R(t0 + a + k) g! W! / k!, k = 0..W = w - 1. The array vals is
   overwritten by the forward differences.

   With beta_l = Delta^l R(t0), the Newton shift
   gamma_j = Delta^j R(t0 + a) = sum_l beta_l binom(a, l - j) and the
   binomial transform R(t0 + a + k) = sum_j binom(k, j) gamma_j
   = k!/(g! W!) sum_j [gamma_j g!/j!] [W!/(k - j)!] are two products of an
   exact integer vector by a ball vector, done in fixed point. Each V[k]
   has an error relative to the largest entries of the vectors involved;
   the caller chooses wp accordingly. */
void
_arb_hypgeom_bsgs_values(arb_ptr V, fmpz * vals, slong g, const arb_t a,
    slong w, slong wp)
{
    slong i, j, k, W = w - 1;
    fmpz_t f;
    fmpz *Q, *c;
    arb_ptr b, gam, u;
    arb_t t;

    fmpz_init(f);
    arb_init(t);
    Q = _fmpz_vec_init(g + 1);
    c = _fmpz_vec_init(w);
    b = _arb_vec_init(g + 1);
    gam = _arb_vec_init(g + 1);
    u = _arb_vec_init(g + 1);

    /* forward differences */
    for (j = 1; j <= g; j++)
        for (i = g; i >= j; i--)
            fmpz_sub(vals + i, vals + i, vals + i - 1);

    /* binom(a, l), l = 0..g, and gamma_j = (rev(beta) * b)_(g - j) */
    arb_one(b);
    for (i = 0; i < g; i++)
    {
        arb_sub_ui(t, a, i, wp);
        arb_mul(b + i + 1, b + i, t, wp);
        arb_div_ui(b + i + 1, b + i + 1, i + 1, wp);
    }

    for (i = 0; i <= g; i++)
        fmpz_set(Q + i, vals + g - i);
    _arb_hypgeom_bsgs_mul_fixed(u, Q, g + 1, b, g + 1, g + 1, wp);
    for (j = 0; j <= g; j++)
        arb_swap(gam + j, u + g - j);

    /* u_j = gamma_j g!/j!, c_l = W!/l!, V_k = (u * c)_k */
    fmpz_one(f);
    for (j = g; j >= 0; j--)
    {
        arb_mul_fmpz(u + j, gam + j, f, wp);
        fmpz_mul_ui(f, f, j);
    }
    fmpz_one(f);
    for (i = W; i >= 0; i--)
    {
        fmpz_set(c + i, f);
        fmpz_mul_ui(f, f, FLINT_MAX(i, 1));
    }

    /* For a polynomial with positive differences (such as the rising
       factorial for t0 >> g), the u_j can decay geometrically, and fixed
       point relative to the largest u_j would lose about log2(k!) bits on
       V_k. Balance them with an exact scaling: u_j 2^(s j), c_l 2^(s l),
       V_k = 2^(-s k) (u' * c')_k. */
    {
        slong e0, eg, s, jmax;

        /* the last nonzero u_j (a polynomial of degree < g, such as a
           derivative in a jet, has exact zeros at the end) */
        for (jmax = g; jmax > 0 && arf_is_zero(arb_midref(u + jmax)); jmax--) ;

        e0 = arf_abs_bound_lt_2exp_si(arb_midref(u + 0));
        eg = arf_abs_bound_lt_2exp_si(arb_midref(u + jmax));
        s = (jmax == 0 || arb_contains_zero(u + 0)) ? 0 : (e0 - eg) / jmax;

        if (s > 0)
        {
            for (j = 1; j <= g; j++)
                arb_mul_2exp_si(u + j, u + j, s * j);
            for (i = 1; i < w; i++)
                fmpz_mul_2exp(c + i, c + i, s * i);
        }

        _arb_hypgeom_bsgs_mul_fixed(V, c, w, u, g + 1, w, wp);

        if (s > 0)
            for (k = 1; k < w; k++)
                arb_mul_2exp_si(V + k, V + k, -s * k);
    }

    fmpz_clear(f);
    arb_clear(t);
    _fmpz_vec_clear(Q, g + 1);
    _fmpz_vec_clear(c, w);
    _arb_vec_clear(b, g + 1);
    _arb_vec_clear(gam, g + 1);
    _arb_vec_clear(u, g + 1);
}

/* (m)_n for an exact m >= 1, with g w <= n, w >= 2 */
static void
_arb_hypgeom_rising_ui_bsgs_mid(arb_t res, const arf_t m, ulong n, slong g, slong prec)
{
    slong w, W, i, k, tail, wp;
    double md, margin;
    fmpz_t t0, y, f, SF, D;
    fmpz * vals;
    arb_ptr V;
    arb_t a, t;

    w = n / g;
    W = w - 1;
    tail = n - g * w;

    /* Working precision: the values V_k range from (m)_g to (m + g W)_g,
       and each is computed with an error relative to the largest; the
       Newton shift and the binomial transform are alternating sums of
       up to g + 1 and w terms whose sizes exceed the result by up to
       2^g and about 3^W. All of it is lost at worst. */
    md = arf_get_d(m, ARF_RND_DOWN);
    margin = _log2_rising_ratio(md, (double) g * W, g);
    margin += g + 1.6 * W + 2 * FLINT_BIT_COUNT(n) + 30;
    wp = prec + (slong) margin;

    fmpz_init(t0);
    fmpz_init(y);
    fmpz_init(f);
    fmpz_init(SF);
    fmpz_init(D);
    arb_init(a);
    arb_init(t);
    vals = _fmpz_vec_init(g + 1);
    V = _arb_vec_init(w);

    /* t0 = floor(m / g) */
    arf_get_fmpz(t0, m, ARF_RND_FLOOR);
    fmpz_fdiv_q_ui(t0, t0, g);

    /* 1. exact node values Q(t0 + i) = (g t0 + g i)_g */
    for (i = 0; i <= g; i++)
    {
        fmpz_add_ui(y, t0, i);
        fmpz_mul_ui(y, y, g);
        fmpz_rfac_ui(vals + i, y, g);
    }

    /* a = m/g - t0 (m is dyadic: a = (m - g t0)/g) */
    arb_set_arf(a, m);
    fmpz_mul_ui(y, t0, g);
    arb_sub_fmpz(a, a, y, wp);
    arb_div_ui(a, a, g, wp);

    /* 2, 3. V_k = Q(t0 + a + k) g! W! / k! (the differences of Q are
       positive, so these sums have no cancellation) */
    _arb_hypgeom_bsgs_values(V, vals, g, a, w, wp);

    /* 4. prod_k V_k * prod_k k! / (g! W!)^w, then the tail */
    _arb_hypgeom_bsgs_prod_tree(res, V, 0, w, wp);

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
    arb_mul_fmpz(res, res, SF, wp);
    arb_div_fmpz(res, res, D, wp);

    if (tail > 0)
    {
        arb_set_arf(t, m);
        arb_add_ui(t, t, g * w, wp);
        arb_hypgeom_rising_ui_rec(t, t, tail, wp);
        arb_mul(res, res, t, wp);
    }

    arb_set_round(res, res, prec);

    fmpz_clear(t0);
    fmpz_clear(y);
    fmpz_clear(f);
    fmpz_clear(SF);
    fmpz_clear(D);
    arb_clear(a);
    arb_clear(t);
    _fmpz_vec_clear(vals, g + 1);
    _arb_vec_clear(V, w);
}

/* the giant step: g = gc sqrt(n), measured optimum gc about 1 */
static slong
_rising_bsgs_g(ulong n)
{
    return (slong) (1.0 * sqrt((double) n));
}

/* (m)_n for an exact m >= 1 */
static void
_arb_hypgeom_rising_ui_bsgs_exact(arb_t res, const arf_t m, ulong n, slong prec)
{
    slong g = _rising_bsgs_g(n);

    /* the node values have about g log2(m + n) bits and their forward
       differences cost g^2 times that: for m much larger than n the
       giant step does not pay off (and rectangular splitting is
       accurate anyway) */
    if (g < 2 || n / g < 2 || arf_cmpabs_2exp_si(m, 64 + 2 * FLINT_BIT_COUNT(n)) > 0)
    {
        arb_t t;
        arb_init(t);
        arb_set_arf(t, m);
        arb_hypgeom_rising_ui_rs(res, t, n, 0, prec);
        arb_clear(t);
        return;
    }

    _arb_hypgeom_rising_ui_bsgs_mid(res, m, n, g, prec);
}

void
arb_hypgeom_rising_ui_bsgs(arb_t res, const arb_t x, ulong n, slong prec)
{
    slong wp;
    arb_t y, z;

    if (n <= 1)
    {
        if (n == 0)
            arb_one(res);
        else
            arb_set_round(res, x, prec);
        return;
    }

    if (!arb_is_finite(x))
    {
        arb_indeterminate(res);
        return;
    }

    /* shifts of x by integers are rounded to wp bits, the rounding errors
       going into the radius (exact shifts of a midpoint with a large
       exponent range would be huge) */
    wp = prec + 2 * FLINT_BIT_COUNT(n) + 10;

    arb_init(y);
    arb_init(z);

    if (arf_sgn(arb_midref(x)) < 0)
    {
        /* the factors x + k with mid(x) + k < 0, k < j = min(n, ceil(-mid(x))),
           are -(y + j - 1 - k) with y = -x - j + 1 (midpoint in (0, 1]):
           (x)_n = (-1)^j (y)_j (x + j)_(n - j) */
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
        arb_hypgeom_rising_ui_bsgs(z, y, j, wp);
        if (j & 1)
            arb_neg(z, z);

        if (j < n)
        {
            arb_add_ui(y, x, j, wp);
            arb_hypgeom_rising_ui_bsgs(res, y, n - j, wp);
            arb_mul(res, res, z, prec);
        }
        else
        {
            arb_set_round(res, z, prec);
        }
    }
    else if (arf_cmp_si(arb_midref(x), 1) < 0)
    {
        /* (x)_n = x (x + 1)_(n - 1), which keeps the values V_k of the
           giant steps away from 0 */
        arb_add_ui(y, x, 1, wp);
        arb_hypgeom_rising_ui_bsgs(z, y, n - 1, wp);
        arb_mul(res, z, x, prec);
    }
    else
    {
        arf_t m;
        mag_t r, S, e, t;

        arf_init(m);
        mag_init(r);
        mag_init(S);
        mag_init(e);
        mag_init(t);

        /* exact midpoint m >= 1 of at most wp bits, radius r */
        mag_set(r, arb_radref(x));
        if (arf_set_round(m, arb_midref(x), wp, ARF_RND_DOWN))
            arf_mag_add_ulp(r, r, m, wp);

        _arb_hypgeom_rising_ui_bsgs_exact(res, m, n, prec);

        if (!mag_is_zero(r))
        {
            /* |(m + e)_n - (m)_n| <= |(m)_n| (exp(|e| S) - 1),
               S = sum_(k<n) 1/(m + k) <= 1/m + log(1 + (n - 1)/m) */
            arf_get_mag_lower(t, m);
            mag_set_ui(S, n - 1);
            mag_div(S, S, t);
            mag_log1p(S, S);
            mag_inv(e, t);
            mag_add(S, S, e);
            mag_mul(S, S, r);
            mag_expm1(S, S);
            arb_get_mag(e, res);
            mag_mul(S, S, e);
            arb_add_error_mag(res, S);
        }

        arf_clear(m);
        mag_clear(r);
        mag_clear(S);
        mag_clear(e);
        mag_clear(t);
    }

    arb_clear(y);
    arb_clear(z);
}
