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
#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/* sum_{k=k0}^{k1-1} 1/(a + k b) = P / Q exactly */
static void
_recip_sum_bsplit(fmpz_t P, fmpz_t Q, const fmpz_t a, const fmpz_t b, slong k0, slong k1)
{
    if (k1 - k0 == 1)
    {
        fmpz_one(P);
        fmpz_mul_si(Q, b, k0);
        fmpz_add(Q, Q, a);
    }
    else
    {
        fmpz_t P2, Q2;
        slong m = k0 + (k1 - k0) / 2;

        fmpz_init(P2);
        fmpz_init(Q2);

        _recip_sum_bsplit(P, Q, a, b, k0, m);
        _recip_sum_bsplit(P2, Q2, a, b, m, k1);

        fmpz_mul(P, P, Q2);
        fmpz_addmul(P, P2, Q);
        fmpz_mul(Q, Q, Q2);

        fmpz_clear(P2);
        fmpz_clear(Q2);
    }
}

/* psi(p/q) for 0 < p < q by Gauss's digamma theorem:
   psi(p/q) = -gamma - log(2q) - (pi/2) cot(pi p/q)
              + 2 sum_{n=1}^{ceil(q/2)-1} cos(2 pi n p/q) log sin(pi n/q) */
void
_arb_hypgeom_digamma_gauss(arb_t res, ulong p, ulong q, slong prec)
{
    arb_t s, t, u;
    fmpq_t a;
    int sign;

    arb_init(s);
    arb_init(t);
    arb_init(u);
    fmpq_init(a);

    arb_const_euler(s, prec);
    arb_neg(s, s);

    sign = (2 * p < q) ? -1 : 1;

    if (q == 2)
    {
        /* -gamma - 2 log 2 */
        arb_const_log2(t, prec);
        arb_mul_2exp_si(t, t, 1);
        arb_sub(s, s, t, prec);
    }
    else if (q == 3 || q == 6)
    {
        /* q = 3: -gamma - (3/2) log 3 -+ pi / (2 sqrt(3))
           q = 6: -gamma - 2 log 2 - (3/2) log 3 -+ (sqrt(3)/2) pi */
        arb_log_ui(t, 3, prec);
        arb_mul_ui(t, t, 3, prec);
        arb_mul_2exp_si(t, t, -1);
        arb_sub(s, s, t, prec);

        arb_sqrt_ui(u, 3, prec);
        arb_const_pi(t, prec);
        if (q == 3)
        {
            arb_div(t, t, u, prec);
            arb_mul_2exp_si(t, t, -1);
        }
        else
        {
            arb_mul(t, t, u, prec);
            arb_mul_2exp_si(t, t, -1);
            arb_const_log2(u, prec);
            arb_mul_2exp_si(u, u, 1);
            arb_sub(s, s, u, prec);
        }

        if (sign < 0)
            arb_sub(s, s, t, prec);
        else
            arb_add(s, s, t, prec);
    }
    else if (q == 4)
    {
        /* -gamma - 3 log 2 -+ pi/2 */
        arb_const_log2(t, prec);
        arb_mul_ui(t, t, 3, prec);
        arb_sub(s, s, t, prec);
        arb_const_pi(t, prec);
        arb_mul_2exp_si(t, t, -1);
        if (sign < 0)
            arb_sub(s, s, t, prec);
        else
            arb_add(s, s, t, prec);
    }
    else
    {
        ulong n;

        /* - log(2q) */
        arb_log_ui(t, 2 * q, prec);
        arb_sub(s, s, t, prec);

        /* - (pi/2) cot(pi p/q) */
        fmpq_set_ui(a, p, q);
        arb_sin_cos_pi_fmpq(t, u, a, prec);
        arb_div(t, u, t, prec);
        arb_const_pi(u, prec);
        arb_mul(t, t, u, prec);
        arb_mul_2exp_si(t, t, -1);
        arb_sub(s, s, t, prec);

        /* the sum */
        arb_zero(u);
        for (n = 1; 2 * n < q; n++)
        {
            arb_t c;
            arb_init(c);

            fmpq_set_ui(a, n, q);
            arb_sin_pi_fmpq(t, a, prec);
            arb_log(t, t, prec);

            /* cos(2 pi n p / q), with 2 n p reduced mod 2 q */
            fmpq_set_ui(a, (2 * ((n * p) % q)), q);
            arb_cos_pi_fmpq(c, a, prec);

            arb_addmul(u, t, c, prec);
            arb_clear(c);
        }

        arb_mul_2exp_si(u, u, 1);
        arb_add(s, s, u, prec);
    }

    arb_swap(res, s);

    arb_clear(s);
    arb_clear(t);
    arb_clear(u);
    fmpq_clear(a);
}

/* largest denominator for Gauss's formula (about q/2 logarithms of
   algebraic numbers) in place of the Stirling series */
static ulong
_digamma_gauss_qmax(slong prec)
{
    if (prec <= 128)
        return 6;
    else if (prec <= 1024)
        return 12;
    else if (prec <= 4096)
        return 30;
    else
        return FLINT_MIN(30 + prec / 400, 60);
}

/* largest shift |floor(x)| for which the rational sum is used */
static ulong
_digamma_gauss_kmax(slong prec)
{
    return 50 + prec / 4;
}

int
_arb_hypgeom_digamma_fmpq_gauss(arb_t res, const fmpq_t x, slong prec)
{
    const fmpz * a = fmpq_numref(x);
    const fmpz * q = fmpq_denref(x);
    fmpz_t K, p, P, Q, t;
    slong wp, k;
    int success = 0;

    /* integers are handled by the caller */
    if (fmpz_is_one(q))
        return 0;

    if (fmpz_cmp_ui(q, _digamma_gauss_qmax(prec)) > 0)
        return 0;

    fmpz_init(K);
    fmpz_init(p);
    fmpz_init(P);
    fmpz_init(Q);
    fmpz_init(t);

    /* x = p/q + K, 0 < p < q */
    fmpz_fdiv_qr(K, p, a, q);

    if (!fmpz_fits_si(K))
        goto cleanup;

    k = fmpz_get_si(K);

    if ((ulong) FLINT_ABS(k) > _digamma_gauss_kmax(prec))
        goto cleanup;

    wp = prec + 2 * FLINT_BIT_COUNT(fmpz_get_ui(q)) + 2 * FLINT_BIT_COUNT(FLINT_ABS(k)) + 10;

    _arb_hypgeom_digamma_gauss(res, fmpz_get_ui(p), fmpz_get_ui(q), wp);

    if (k > 0)
    {
        /* + sum_{j=0}^{k-1} 1/(p/q + j) = sum q/(p + j q) */
        _recip_sum_bsplit(P, Q, p, q, 0, k);
        fmpz_mul(P, P, q);
    }
    else if (k < 0)
    {
        /* + sum_{j=1}^{-k} 1/(j - p/q) = sum q/(j q - p) */
        fmpz_neg(t, p);
        _recip_sum_bsplit(P, Q, t, q, 1, 1 - k);
        fmpz_mul(P, P, q);
    }

    if (k != 0)
    {
        arb_t u;
        arb_init(u);
        arb_set_fmpz(u, P);
        arb_div_fmpz(u, u, Q, wp);
        arb_add(res, res, u, prec);
        arb_clear(u);
    }
    else
    {
        arb_set_round(res, res, prec);
    }

    success = 1;

cleanup:
    fmpz_clear(K);
    fmpz_clear(p);
    fmpz_clear(P);
    fmpz_clear(Q);
    fmpz_clear(t);

    return success;
}

void
arb_hypgeom_digamma_fmpq(arb_t res, const fmpq_t x, slong prec)
{
    if (fmpz_is_one(fmpq_denref(x)))
    {
        if (fmpz_sgn(fmpq_numref(x)) <= 0)
        {
            arb_indeterminate(res);
            return;
        }

        if (fmpz_cmp_ui(fmpq_numref(x), 30 + prec / 2) < 0)
        {
            fmpq_t h;
            arb_t t;

            fmpq_init(h);
            arb_init(t);

            fmpq_harmonic_ui(h, fmpz_get_ui(fmpq_numref(x)) - 1);
            arb_set_fmpq(res, h, prec + 2);
            arb_const_euler(t, prec + 2);
            arb_sub(res, res, t, prec);

            fmpq_clear(h);
            arb_clear(t);
            return;
        }
    }
    else if (_arb_hypgeom_digamma_fmpq_gauss(res, x, prec))
    {
        return;
    }
    else if (_arb_hypgeom_factorial_series_fmpq_use(x, 0, prec))
    {
        _arb_hypgeom_digamma_fmpq_factorial(res, x, prec);
        return;
    }

    if (_arb_hypgeom_digamma_fmpq_saddle_use(x, prec) &&
        _arb_hypgeom_digamma_fmpq_saddle(res, x, prec))
        return;

    {
        arb_t t;
        slong wp;
        double xd, d;

        /* the rounding of x is amplified by about |x| / d near a pole at
           distance d */
        wp = prec + 10;
        xd = fmpq_get_d(x);
        if (xd < 0)
        {
            d = fabs(xd - floor(xd + 0.5));
            if (d > 0)
                wp += (slong) FLINT_MAX(0.0, log2((1.0 + fabs(xd)) / d) + 1);
        }

        arb_init(t);
        arb_set_fmpq(t, x, wp);
        arb_digamma(res, t, prec);
        arb_clear(t);
    }
}
