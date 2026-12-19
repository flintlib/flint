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
#include "fmpz_mat.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    Gamma(s) for huge full-precision real s by the Gaussian-factored saddle
    series (P3) of gamma_fmpq_saddle.c, summed by baby-step giant-step in
    the value domain (Bostan-Gaudry-Schost doubling).

    With sigma = 1/s and lambda_j = (2j-1)!!/s^j, the state
    u_j = (beta_j, S_j), beta_j = lambda_j (b_2j, b_2j-1, b_2j-2),
    S_j = sum_(i<j) (beta_i)_1, satisfies u_(j+1) = T(j) u_j / q(j) with
    q(j) = 2j + 2 and

        T(j) = [ A(j)  0 ]    A(j) = [  a sigma   b1  -b2 ]   a = (2j+1)(2j+2)
               [ c(j)  q ]           [ -a sigma   0    b2 ]   b1 = 2j+1
                                     [  a sigma   0    0  ]   b2 = 2j+2
               c(j) = (q, 0, 0),

    and Gamma*(s) = S_J + error (Theorem 5.7). The matrix P_d(x) =
    T(x+d-1) ... T(x) has 12 nontrivial entries (A: 9, c: 3), polynomials
    of degree <= 2d in x whose coefficients depend on sigma, and the exact
    scalar entry Q_d(x) = prod_l q(x+l) = 2^d (x+1)_d.

    The values P_d(i d), i = 0..2d, on the progression of step d are
    doubled by P_2d(2d j) = P_d((2j+1) d) P_d(2j d): one Lagrange extension
    of each entry from the samples 0..2d to 2d+1..8d+1 (a middle product of
    the weighted samples in fixed point by an exact integer kernel, with an
    error bound from window sums of the kernel) and 4d+1 pointwise 4x3 by
    3x3 block products. The Lagrange denominators are not divided out:
    all samples carry a common scale phi (stored = true * phi). At the
    last level, the samples of P_(h/2) are extended to the 2w points
    needed and applied directly to the state vector, w h >= J. The cost is
    O(sqrt(J)) full multiplications plus O(log J) middle products of
    length O(sqrt(J)), against O(J) for the step-by-step recurrence; the
    rational version (binary splitting with exact integer matrices) is
    much faster when s has few bits.

    The extrapolation in the Lagrange extensions amplifies the errors of
    the samples, and the working precision must cover it: it is chosen
    from a measured formula. Any further loss shows in the radius of the
    result.
*/

#define NE 12

/* fixed point: X_i = (M_i + err) 2^e, |err| 2^e <= u; returns e */
static slong
_to_fixed(fmpz * M, mag_t u, arb_srcptr X, slong len, slong prec)
{
    slong i, emax = WORD_MIN, e;
    mag_t t;

    mag_init(t);

    for (i = 0; i < len; i++)
    {
        if (!arb_is_zero(X + i))
        {
            arb_get_mag(t, X + i);
            emax = FLINT_MAX(emax, MAG_EXP(t));
        }
    }

    if (emax == WORD_MIN)
        emax = 0;

    e = emax - prec - 4;
    mag_zero(u);

    for (i = 0; i < len; i++)
    {
        arf_get_fmpz_fixed_si(M + i, arb_midref(X + i), e);
        if (mag_cmp(u, arb_radref(X + i)) < 0)
            mag_set(u, arb_radref(X + i));
    }

    mag_one(t);
    mag_mul_2exp_si(t, t, e);
    mag_add(u, u, t);
    mag_clear(t);

    return e;
}

/* Lagrange extension on the progression: from f(0..n) of a polynomial of
   degree <= n, f(n + 1 + k), k < m, as

       f(n+1+k) = Num_k / Den * sum_i g_i K_(k-i+n),
       g_i = f(i) binom(n, i) (-1)^(n-i),
       K_t = L / (t + 1), t = 0..n+m-1, L = lcm(1, ..., n + m),
       Num_k = (k+1)_(n+1) / n!,  Den = L. */
typedef struct
{
    slong n, m, lenK;
    fmpz * K;
    fmpz * Ksum;    /* prefix sums of |K| */
    fmpz * Num;
    fmpz_t Den;
}
_ext_struct;

static void
_ext_init(_ext_struct * S, slong n, slong m)
{
    slong t, k;
    fmpz_t v;

    S->n = n;
    S->m = m;
    S->lenK = n + m;
    S->K = _fmpz_vec_init(S->lenK);
    S->Ksum = _fmpz_vec_init(S->lenK + 1);
    S->Num = _fmpz_vec_init(m);
    fmpz_init(S->Den);
    fmpz_init(v);

    fmpz_one(S->Den);
    for (t = 1; t <= S->lenK; t++)
    {
        fmpz_set_ui(v, t);
        fmpz_lcm(S->Den, S->Den, v);
    }

    for (t = 0; t < S->lenK; t++)
    {
        fmpz_divexact_ui(S->K + t, S->Den, t + 1);
        fmpz_add(S->Ksum + t + 1, S->Ksum + t, S->K + t);
    }

    /* Num_0 = (n+1)!/n! = n + 1, Num_(k+1) = Num_k (k + n + 2) / (k + 1) */
    fmpz_set_ui(S->Num, n + 1);
    for (k = 0; k + 1 < m; k++)
    {
        fmpz_mul_ui(S->Num + k + 1, S->Num + k, k + n + 2);
        fmpz_divexact_ui(S->Num + k + 1, S->Num + k + 1, k + 1);
    }

    fmpz_clear(v);
}

static void
_ext_clear(_ext_struct * S)
{
    _fmpz_vec_clear(S->K, S->lenK);
    _fmpz_vec_clear(S->Ksum, S->lenK + 1);
    _fmpz_vec_clear(S->Num, S->m);
    fmpz_clear(S->Den);
}

/* out[k] = f(n+1+k) * Den, k < m, from the samples f(0..n) */
static void
_ext_apply(arb_ptr out, arb_srcptr f, const _ext_struct * S, slong prec)
{
    slong n = S->n, m = S->m, i, k, e;
    fmpz *G, *C;
    arb_ptr g;
    fmpz_t b, ws;
    mag_t u, t;

    G = _fmpz_vec_init(n + 1);
    C = _fmpz_vec_init(m);
    g = _arb_vec_init(n + 1);
    fmpz_init(b);
    fmpz_init(ws);
    mag_init(u);
    mag_init(t);

    /* weighted samples */
    fmpz_one(b);
    for (i = 0; i <= n; i++)
    {
        arb_mul_fmpz(g + i, f + i, b, prec);
        if ((n - i) & 1)
            arb_neg(g + i, g + i);
        fmpz_mul_ui(b, b, n - i);
        fmpz_divexact_ui(b, b, i + 1);
    }

    e = _to_fixed(G, u, g, n + 1, prec);

    /* coefficients n .. n+m-1 of K * G (the chunked middle product of
       _fmpz_poly_mulmid_split applies: small kernel entries, large G;
       sharing the transform of K over the 12 entries gains nothing on
       top of it) */
    _fmpz_poly_mulmid(C, S->K, S->lenK, G, n + 1, n, n + m);

    for (k = 0; k < m; k++)
    {
        /* the window of K for output k: t = k-i+n, i = 0..n */
        fmpz_sub(ws, S->Ksum + FLINT_MIN(k + n + 1, S->lenK), S->Ksum + k);
        fmpz_mul(C + k, C + k, S->Num + k);
        arb_set_round_fmpz(out + k, C + k, prec);
        arb_mul_2exp_si(out + k, out + k, e);
        mag_set_fmpz(t, ws);
        mag_mul(t, t, u);
        mag_mul_fmpz(t, t, S->Num + k);
        arb_add_error_mag(out + k, t);
    }

    _fmpz_vec_clear(G, n + 1);
    _fmpz_vec_clear(C, m);
    _arb_vec_clear(g, n + 1);
    fmpz_clear(b);
    fmpz_clear(ws);
    mag_clear(u);
    mag_clear(t);
}

/* R = [A2; c2] A1 + [0; Qs c1] (entries: A row-major 0..8, c 9..11);
   R must not alias the inputs */
static void
_block_mul(arb_ptr R, arb_srcptr X2, const arb_t Qs, arb_srcptr X1, slong prec)
{
    slong i, j;
    int done = 0;

    if (prec > 20000)
    {
        fmpz_mat_t M2, M1, C;
        mag_t u2, u1, m2, m1, err, t;
        slong e2, e1, lo;

        fmpz_mat_init(M2, 4, 3);
        fmpz_mat_init(M1, 3, 3);
        fmpz_mat_init(C, 4, 3);
        mag_init(u2); mag_init(u1); mag_init(m2); mag_init(m1);
        mag_init(err); mag_init(t);

        e2 = _to_fixed(M2->entries, u2, X2, 12, prec);
        e1 = _to_fixed(M1->entries, u1, X1, 9, prec);
        lo = (prec - 40) / FLINT_BITS;

        if (fmpz_mat_mul_fft_small_trunc(C, M2, M1, lo))
        {
            /* |X| <= 2^(e + prec + 4); each entry is a dot product of
               length 3: err <= 3 (|X2| u1 + u2 |X1| + u1 u2) + 2^(e1+e2+64 lo) */
            mag_one(m2); mag_mul_2exp_si(m2, m2, e2 + prec + 4);
            mag_one(m1); mag_mul_2exp_si(m1, m1, e1 + prec + 4);
            mag_mul(err, m2, u1);
            mag_addmul(err, u2, m1);
            mag_addmul(err, u2, u1);
            mag_mul_ui(err, err, 3);
            mag_one(t); mag_mul_2exp_si(t, t, e1 + e2 + FLINT_BITS * lo);
            mag_add(err, err, t);

            for (i = 0; i < 12; i++)
            {
                arb_set_round_fmpz(R + i, C->entries + i, prec);
                arb_mul_2exp_si(R + i, R + i, e1 + e2 + FLINT_BITS * lo);
                arb_add_error_mag(R + i, err);
            }

            done = 1;
        }

        fmpz_mat_clear(M2);
        fmpz_mat_clear(M1);
        fmpz_mat_clear(C);
        mag_clear(u2); mag_clear(u1); mag_clear(m2); mag_clear(m1);
        mag_clear(err); mag_clear(t);
    }

    if (!done)
    {
        for (i = 0; i < 4; i++)
            for (j = 0; j < 3; j++)
                arb_dot(R + 3 * i + j, NULL, 0, X2 + 3 * i, 1, X1 + j, 3, 3, prec);
    }

    for (j = 0; j < 3; j++)
        arb_addmul(R + 9 + j, X1 + 9 + j, Qs, prec);
}

/* v <- [[A, 0], [c, q]] v (v of length 4) */
static void
_block_matvec(arb_ptr v, arb_srcptr X, const arb_t q, slong prec)
{
    arb_struct w[4];
    slong i;

    if (prec > 20000)
    {
        /* fixed point, one transformed matrix product, row-wise error
           bounds (a common bound would lose about one bit per step) */
        fmpz_mat_t M, x, C;
        arb_struct Y[13];
        fmpz * tmp;
        mag_t uM, uv, err, t, am, rm, ulpM;
        mag_struct rv[4], av[4];
        slong eM, ev, lo, j;
        int ok;

        fmpz_mat_init(M, 4, 4);
        fmpz_mat_init(x, 4, 1);
        fmpz_mat_init(C, 4, 1);
        mag_init(uM); mag_init(uv); mag_init(err); mag_init(t);
        mag_init(am); mag_init(rm); mag_init(ulpM);

        for (i = 0; i < 12; i++)
            Y[i] = X[i];
        Y[12] = *q;

        tmp = _fmpz_vec_init(13);
        eM = _to_fixed(tmp, uM, Y, 13, prec);
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++)
                fmpz_swap(fmpz_mat_entry(M, i, j), tmp + 3 * i + j);
        for (j = 0; j < 3; j++)
            fmpz_swap(fmpz_mat_entry(M, 3, j), tmp + 9 + j);
        fmpz_swap(fmpz_mat_entry(M, 3, 3), tmp + 12);
        ev = _to_fixed(tmp, uv, v, 4, prec);
        for (i = 0; i < 4; i++)
            fmpz_swap(fmpz_mat_entry(x, i, 0), tmp + i);
        _fmpz_vec_clear(tmp, 13);

        lo = (prec - 40) / FLINT_BITS;
        ok = fmpz_mat_mul_fft_small_trunc(C, M, x, lo);
        if (!ok)
        {
            fmpz_mat_mul(C, M, x);
            lo = 0;
        }

        /* err_i = sum_j |M_ij| r_j + R_ij |v_j| + R_ij r_j + truncation,
           with r_j, R_ij the radii plus the fixed-point roundings */
        for (j = 0; j < 4; j++)
        {
            mag_init(rv + j);
            mag_init(av + j);
            arb_get_mag(av + j, v + j);
            mag_one(rv + j);
            mag_mul_2exp_si(rv + j, rv + j, ev);
            mag_add(rv + j, rv + j, arb_radref(v + j));
        }
        mag_one(ulpM);
        mag_mul_2exp_si(ulpM, ulpM, eM);
        mag_one(t);
        mag_mul_2exp_si(t, t, eM + ev + FLINT_BITS * lo);

        for (i = 0; i < 4; i++)
        {
            mag_set(err, t);
            for (j = 0; j < 4; j++)
            {
                arb_srcptr y;
                if (i < 3 && j == 3)
                    continue;
                y = (i < 3) ? Y + 3 * i + j : (j < 3 ? Y + 9 + j : Y + 12);
                arb_get_mag(am, y);
                mag_add(rm, arb_radref(y), ulpM);
                mag_addmul(err, am, rv + j);
                mag_addmul(err, rm, av + j);
                mag_addmul(err, rm, rv + j);
            }
            arb_set_round_fmpz(v + i, fmpz_mat_entry(C, i, 0), prec);
            arb_mul_2exp_si(v + i, v + i, eM + ev + FLINT_BITS * lo);
            arb_add_error_mag(v + i, err);
        }

        for (j = 0; j < 4; j++)
        {
            mag_clear(rv + j);
            mag_clear(av + j);
        }
        fmpz_mat_clear(M);
        fmpz_mat_clear(x);
        fmpz_mat_clear(C);
        mag_clear(uM); mag_clear(uv); mag_clear(err); mag_clear(t);
        mag_clear(am); mag_clear(rm); mag_clear(ulpM);
        return;
    }

    for (i = 0; i < 4; i++)
        arb_init(w + i);

    for (i = 0; i < 3; i++)
        arb_dot(w + i, NULL, 0, X + 3 * i, 1, v, 1, 3, prec);
    arb_dot(w + 3, NULL, 0, X + 9, 1, v, 1, 3, prec);
    arb_addmul(w + 3, q, v + 3, prec);

    for (i = 0; i < 4; i++)
    {
        arb_swap(v + i, w + i);
        arb_clear(w + i);
    }
}

/* Q_d(x) = prod_(l<d) (2x + 2l + 2) */
static void
_Qval(fmpz_t r, slong x, slong d)
{
    fmpz_t t;
    fmpz_init(t);
    fmpz_set_si(t, x + 1);
    fmpz_rfac_ui(r, t, d);
    fmpz_mul_2exp(r, r, d);
    fmpz_clear(t);
}

/* (A, c) <- T(x) (A, c), the Q entry tracked separately:
   A' = A_T A, c' = q (row 0 of A + c) */
static void
_step_left(arb_ptr X, const arb_t sigma, slong x, slong prec)
{
    arb_t as, t;
    arb_struct Y[12];
    slong j;

    arb_init(as);
    arb_init(t);
    for (j = 0; j < 12; j++)
        arb_init(Y + j);

    arb_mul_ui(as, sigma, 2 * x + 1, prec);
    arb_mul_ui(as, as, 2 * x + 2, prec);

    for (j = 0; j < 3; j++)
    {
        /* rows of A_T: (as, 2x+1, -(2x+2)), (-as, 0, 2x+2), (as, 0, 0) */
        arb_mul(Y + j, as, X + j, prec);
        arb_addmul_si(Y + j, X + 3 + j, 2 * x + 1, prec);
        arb_submul_si(Y + j, X + 6 + j, 2 * x + 2, prec);
        arb_mul(t, as, X + j, prec);
        arb_neg(Y + 3 + j, t);
        arb_addmul_si(Y + 3 + j, X + 6 + j, 2 * x + 2, prec);
        arb_set(Y + 6 + j, t);
        arb_add(Y + 9 + j, X + j, X + 9 + j, prec);
        arb_mul_si(Y + 9 + j, Y + 9 + j, 2 * x + 2, prec);
    }

    for (j = 0; j < 12; j++)
    {
        arb_swap(X + j, Y + j);
        arb_clear(Y + j);
    }

    arb_clear(as);
    arb_clear(t);
}

/* S_(w h) = sum_(j < w h) (beta_j)_1 by doubling from P_r up to P_(h/2),
   h = r 2^m, m >= 1 */
static void
_p3_sum_bgs(arb_t res, const arb_t sigma, slong h, slong r, slong w, slong prec)
{
    slong d, n, i, j, e, mext, cap, d_last;
    arb_ptr F[NE], X;
    arb_t phi, t, Qs, q, Qp;
    arb_struct v[4];
    fmpz_t Q2;
    _ext_struct S;

    d_last = h / 2;
    /* samples of P_(h/2) at step h/2: 2w for the combine */
    cap = FLINT_MAX(4 * d_last + 2, 2 * w) + 1;

    for (e = 0; e < NE; e++)
        F[e] = _arb_vec_init(cap);
    X = _arb_vec_init(NE * cap);
    arb_init(phi);
    arb_init(t);
    arb_init(Qs);
    arb_init(q);
    arb_init(Qp);
    for (i = 0; i < 4; i++)
        arb_init(v + i);
    fmpz_init(Q2);

    /* P_r at x = i r, i = 0..2r, directly */
    for (i = 0; i <= 2 * r; i++)
    {
        arb_struct Y[12];
        slong l;

        for (e = 0; e < 12; e++)
            arb_init(Y + e);
        arb_one(Y + 0);
        arb_one(Y + 4);
        arb_one(Y + 8);
        for (l = 0; l < r; l++)
            _step_left(Y, sigma, i * r + l, prec);
        for (e = 0; e < 12; e++)
        {
            arb_swap(F[e] + i, Y + e);
            arb_clear(Y + e);
        }
    }
    arb_one(phi);

    for (d = r; ; d *= 2)
    {
        int last = (2 * d >= h);

        n = 2 * d;
        mext = 3 * n + 1;
        if (last)
            mext = FLINT_MAX(0, 2 * w - n - 1);

        if (mext > 0)
        {
            _ext_init(&S, n, mext);

            for (e = 0; e < NE; e++)
            {
                _ext_apply(X + e * cap, F[e], &S, prec);
                /* the original samples get the scale Den */
                for (i = 0; i <= n; i++)
                    arb_mul_fmpz(F[e] + i, F[e] + i, S.Den, prec);
            }

            arb_mul_fmpz(phi, phi, S.Den, prec);
            _ext_clear(&S);
        }

        if (last)
        {
            for (e = 0; e < NE; e++)
                for (i = 0; i < mext; i++)
                    arb_swap(F[e] + n + 1 + i, X + e * cap + i);
            break;
        }

        /* P_2d(2d j) = P_d((2j+1) d) P_d(2j d), j = 0..2n, increasing
           (sample 2j >= j is read before it is overwritten) */
        for (j = 0; j <= 2 * n; j++)
        {
            arb_struct X1[NE], X2[NE], R[NE];
            slong i1 = 2 * j, i2 = 2 * j + 1;

            for (e = 0; e < NE; e++)
            {
                X1[e] = (i1 <= n) ? F[e][i1] : X[e * cap + i1 - n - 1];
                X2[e] = (i2 <= n) ? F[e][i2] : X[e * cap + i2 - n - 1];
                arb_init(R + e);
            }

            _Qval(Q2, i2 * d, d);
            arb_mul_fmpz(Qs, phi, Q2, prec);
            _block_mul(R, X2, Qs, X1, prec);

            for (e = 0; e < NE; e++)
            {
                arb_swap(F[e] + j, R + e);
                arb_clear(R + e);
            }
        }

        arb_mul(phi, phi, phi, prec);
    }

    /* combine: v = (beta, S) from (1, 0, 0, 0), over the 2w samples of
       P_d at x = i d, each with the scale phi */
    arb_one(v + 0);
    arb_one(Qp);
    for (i = 0; i < 2 * w; i++)
    {
        arb_struct Y[12];

        for (e = 0; e < 12; e++)
            Y[e] = F[e][i];

        _Qval(Q2, i * d, d);
        arb_mul_fmpz(q, phi, Q2, prec);
        _block_matvec(v, Y, q, prec);
        arb_mul_fmpz(Qp, Qp, Q2, prec);
    }

    /* S = v_3 / (phi^(2w) prod Q) */
    arb_pow_ui(t, phi, 2 * w, prec);
    arb_mul(Qp, Qp, t, prec);
    arb_div(res, v + 3, Qp, prec);

    for (e = 0; e < NE; e++)
        _arb_vec_clear(F[e], cap);
    _arb_vec_clear(X, NE * cap);
    arb_clear(phi);
    arb_clear(t);
    arb_clear(Qs);
    arb_clear(q);
    arb_clear(Qp);
    for (i = 0; i < 4; i++)
        arb_clear(v + i);
    fmpz_clear(Q2);
}

/* block length h = r 2^m (r odd, small) with h about sqrt(J / 2), m >= 1 */
static void
_choose_h(slong * h, slong * r, slong J)
{
    double target = sqrt(0.5 * J);
    slong rr, m, best_h = 2, best_r = 1;
    double best = HUGE_VAL;

    for (rr = 1; rr <= 7; rr += 2)
    {
        for (m = 1; rr * (WORD(1) << m) <= 4 * target + 2; m++)
        {
            double hh = rr * (double) (WORD(1) << m);
            double dev = fabs(log(hh / target));

            if (dev < best)
            {
                best = dev;
                best_h = rr << m;
                best_r = rr;
            }
        }
    }

    *h = best_h;
    *r = best_r;
}

/* the working precision margin beyond 2 log2(J) + 10 bits (measured: the
   result loses about 10 bits at 1e4 to 3e5 bits; the extension kernels
   are positive and the extrapolation to at most four times the sample
   range is well conditioned in fixed point) */
static slong
_margin(slong h)
{
    return 2 * FLINT_BIT_COUNT(h) + 16;
}

/* Gamma*(s) for exact s, to absolute error about 2^-prec; returns 0 if s
   is too small for the bound of Theorem 5.7 */
int
_arb_hypgeom_gamma_star_p3_bgs(arb_t res, const arf_t s, slong prec)
{
    double sd, rd, Vd;
    slong K, J, h, r, w, wp;
    mag_t err;
    arb_t sb, sigma, S;
    int ok = 0;

    sd = arf_get_d(s, ARF_RND_DOWN);
    if (!(sd >= 2.0))
        return 0;

    K = _arb_hypgeom_gamma_star_p3_choose(&rd, &Vd, sd, prec + 4);
    if (K == 0)
        return 0;

    mag_init(err);
    arb_init(sb);
    arb_init(sigma);
    arb_init(S);

    arb_set_arf(sb, s);
    _arb_hypgeom_gamma_star_p3_bound(err, sb, K, rd, Vd);

    if (mag_is_inf(err) || mag_cmp_2exp_si(err, -prec) > 0)
        goto cleanup;

    J = K / 2;
    _choose_h(&h, &r, J);
    w = (J + h - 1) / h;
    wp = prec + _margin(h) + 2 * FLINT_BIT_COUNT(J) + 10;

    arb_inv(sigma, sb, wp);

    /* the extra terms j >= J (w h >= J) are covered by the bound for
       K = 2J since the bound decreases with K */
    _p3_sum_bgs(S, sigma, h, r, w, wp);

    arb_add_error_mag(S, err);
    arb_set_round(res, S, prec);
    ok = 1;

cleanup:
    mag_clear(err);
    arb_clear(sb);
    arb_clear(sigma);
    arb_clear(S);

    return ok;
}

/* Gamma(x) (kind 0), 1/Gamma(x) (kind 1) or log Gamma(x) (kind 2), from
   Gamma*(m) at the exact midpoint m of x, with the radius r propagated by
   |Gamma*(m + e) - Gamma*(m)| <= |e| / m^2 (since Gamma* <= 1.1 and
   |(log Gamma*)'| <= 1/(12 s^2) for s >= 1) and through the factor
   sqrt(2 pi) x^(x - 1/2) e^(-x) evaluated on the ball. */
int
_arb_hypgeom_gamma_saddle_bgs(arb_t res, const arb_t x, int kind, slong prec)
{
    arb_t g, t, u;
    mag_t e;
    slong wp, xbits;
    int ok;

    if (!arb_is_finite(x) || arf_cmp_si(arb_midref(x), 2) < 0 ||
        mag_cmp_2exp_si(arb_radref(x), -2) > 0)
        return 0;

    arb_init(g);
    arb_init(t);
    arb_init(u);
    mag_init(e);

    wp = prec + 10;
    ok = _arb_hypgeom_gamma_star_p3_bgs(g, arb_midref(x), wp);

    if (ok)
    {
        if (!mag_is_zero(arb_radref(x)))
        {
            arf_get_mag_lower(e, arb_midref(x));
            mag_mul_lower(e, e, e);
            mag_div(e, arb_radref(x), e);
            arb_add_error_mag(g, e);
        }

        /* log of the factor: (x - 1/2) log x - x + log sqrt(2 pi), to
           absolute precision wp */
        xbits = FLINT_MAX(0, arf_abs_bound_lt_2exp_si(arb_midref(x)));
        xbits += FLINT_BIT_COUNT(xbits) + 10;
        arb_log(t, x, wp + xbits);
        arb_mul_2exp_si(u, x, 1);
        arb_sub_ui(u, u, 1, wp + xbits);
        arb_mul_2exp_si(u, u, -1);
        arb_mul(t, t, u, wp + xbits);
        arb_sub(t, t, x, wp + xbits);
        arb_const_log_sqrt2pi(u, wp + xbits);
        arb_add(t, t, u, wp + xbits);

        if (kind == 0)
        {
            arb_exp(t, t, wp);
            arb_mul(res, g, t, prec);
        }
        else if (kind == 1)
        {
            arb_neg(t, t);
            arb_exp(t, t, wp);
            arb_div(res, t, g, prec);
        }
        else
        {
            arb_log(g, g, wp);
            arb_add(res, t, g, prec);
        }
    }

    arb_clear(g);
    arb_clear(t);
    arb_clear(u);
    mag_clear(e);

    return ok;
}

/* Dispatch from arb_hypgeom_gamma, arb_hypgeom_rgamma and
   arb_hypgeom_lgamma, at the effective precision wp = min(prec, acc + 20):
   from GAMMA_SADDLE_BGS_PREC bits, for 20 wp <= x <= 2^sqrt(wp) (beyond,
   the Stirling series needs fewer than about sqrt(wp) terms). The
   crossover is extrapolated: at 3e5 bits and x = 1e9, this algorithm takes
   6.6 s against 0.54 s for the Stirling series (with the Bernoulli
   numbers cached), and the ratio decreases like sqrt(wp) up to
   logarithmic factors. */
#define GAMMA_SADDLE_BGS_PREC 100000000

int
_arb_hypgeom_gamma_saddle_bgs_dispatch(arb_t res, const arb_t x, int kind, slong prec)
{
    slong acc, wp;

    if (prec < GAMMA_SADDLE_BGS_PREC || !arb_is_finite(x))
        return 0;

    acc = arb_rel_accuracy_bits(x);
    wp = FLINT_MIN(prec, acc + 20);

    if (wp < GAMMA_SADDLE_BGS_PREC || arf_cmp_ui(arb_midref(x), 20 * wp) < 0 ||
        arf_cmpabs_2exp_si(arb_midref(x), (slong) sqrt((double) wp)) > 0)
        return 0;

    if (!_arb_hypgeom_gamma_saddle_bgs(res, x, kind, wp))
        return 0;

    arb_set_round(res, res, prec);
    return 1;
}

int
arb_hypgeom_gamma_saddle_bgs(arb_t res, const arb_t x, slong prec)
{
    return _arb_hypgeom_gamma_saddle_bgs(res, x, 0, prec);
}
