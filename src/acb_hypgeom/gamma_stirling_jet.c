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
#include "fmpq.h"
#include "bernoulli.h"
#include "acb.h"
#include "arb/impl.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb_hypgeom/impl.h"

/* Stirling series for the Taylor coefficients of log Gamma(z + eps) at
   complex z: the complex versions of the functions in
   arb_hypgeom/gamma_stirling_jet.c */

/* c_{n,j} = B_{2n} (2n+j-2)! / (2n)! as a ball */
static void
_stirling_coeff_arb(arb_t c, const fmpq_t b, slong n, slong j, slong prec)
{
    fmpz_t num, den;

    fmpz_init(num);
    fmpz_init(den);

    _arb_hypgeom_gamma_stirling_coeff_j(num, den, b, n, j);
    arb_set_round_fmpz(c, num, prec);
    arb_div_fmpz(c, c, den, prec);

    fmpz_clear(num);
    fmpz_clear(den);
}

/* S^(j)(z) = (-1)^j z^(-(j+1)) sum_{n=1}^{N-1} c_{n,j} w^(n-1), w = 1/z^2,
   by Horner's rule (for low precision) */
void
_acb_hypgeom_gamma_stirling_sum_horner_j(acb_t s, const acb_t z, slong j, slong N, slong prec)
{
    arb_t b;
    acb_t t, zinv, w;
    mag_t zinv_mag;
    slong n, term_prec;
    slong * term_mags;
    bernoulli_cached_rev_t bern;

    if (N <= 1)
    {
        acb_zero(s);
        return;
    }

    arb_init(b);
    acb_init(t);
    acb_init(zinv);
    acb_init(w);
    mag_init(zinv_mag);

    acb_inv(zinv, z, prec);
    acb_mul(w, zinv, zinv, prec);
    acb_get_mag(zinv_mag, zinv);

    /* estimated log2 |c_{n,j} z^(-(2n+j-1))| minus the log2 of the
       accuracy goal, used only to choose the precision of each term */
    term_mags = flint_malloc(sizeof(slong) * N);
    {
        slong lz, acc, lr;

        lz = -MAG_EXP(zinv_mag);
        acc = (j >= 2) ? (slong) (lgamma((double) j - 1.0) * 1.4426950408889634) - (j - 1) * lz : 0;

        for (n = 1; n < N; n++)
        {
            if (j == 0)
                lr = -2 * FLINT_BIT_COUNT(n);
            else if (j == 1)
                lr = -FLINT_BIT_COUNT(2 * n) + 1;
            else
                lr = (j - 2) * FLINT_BIT_COUNT(2 * n + j - 2);

            term_mags[n] = bernoulli_bound_2exp_si(2 * n) + lr - (2 * n + j - 1) * lz - acc;
        }
    }

    bernoulli_cached_rev_init(bern, 2 * N - 2);

    acb_zero(s);

    for (n = N - 1; n >= 1; n--)
    {
        term_prec = prec + term_mags[n];
        term_prec = FLINT_MIN(term_prec, prec);
        term_prec = FLINT_MAX(term_prec, 10);

        if (prec - term_prec > 200)
        {
            acb_set_round(t, w, term_prec);
            acb_mul(s, s, t, term_prec);
        }
        else
            acb_mul(s, s, w, term_prec);

        _stirling_coeff_arb(b, bernoulli_cached_rev_get(bern, 2 * n), n, j, term_prec);
        arb_add(acb_realref(s), acb_realref(s), b, term_prec);
    }

    bernoulli_cached_rev_clear(bern);

    if (j == 0)
    {
        acb_mul(s, s, zinv, prec);
    }
    else if (j == 1)
    {
        acb_mul(s, s, w, prec);
        acb_neg(s, s);
    }
    else
    {
        acb_pow_ui(t, zinv, j + 1, prec);
        acb_mul(s, s, t, prec);
        if (j & 1)
            acb_neg(s, s);
    }

    flint_free(term_mags);

    arb_clear(b);
    acb_clear(t);
    acb_clear(zinv);
    acb_clear(w);
    mag_clear(zinv_mag);
}

void
_acb_hypgeom_gamma_stirling_sum_j(acb_t s, const acb_t z, slong j, slong N, slong prec)
{
    /* same crossover as for the gamma function (j = 0) */
    if (prec <= 128 || (prec <= 1024 && N <= 40) || (prec <= 2048 && N <= 16))
        _acb_hypgeom_gamma_stirling_sum_horner_j(s, z, j, N, prec);
    else
        _acb_hypgeom_gamma_stirling_sum_improved_j(s, z, j, N, 0, prec);
}

/* res[i] = [eps^(j0+i)] log Gamma(z + eps) for i < len, from the Stirling
   series with N terms, including the error bound (for j0 = 0, the
   constant term is the principal branch of log Gamma for Re(z) > 0) */
void
_acb_hypgeom_gamma_stirling_jet_inner(acb_ptr res, const acb_t z, slong j0, slong len, slong N, slong prec)
{
    acb_t logz, zinv, t, u;
    mag_struct err1[4];
    mag_ptr err;
    slong i, j;

    if (len <= 0)
        return;

    acb_init(logz);
    acb_init(zinv);
    acb_init(t);
    acb_init(u);
    if (len <= 4)
    {
        err = err1;
        for (i = 0; i < len; i++)
            mag_init(err + i);
    }
    else
        err = _mag_vec_init(len);

    acb_gamma_stirling_bound(err, z, j0, len, N);

    if (j0 <= 1)
        acb_log(logz, z, prec);
    acb_inv(zinv, z, prec);

    for (i = 0; i < len; i++)
    {
        j = j0 + i;

        /* elementary part: the j-th Taylor coefficient of
           (z - 1/2) log z - z + log(2 pi) / 2 */
        if (j == 0)
        {
            acb_one(t);
            acb_mul_2exp_si(t, t, -1);
            acb_sub(t, z, t, prec);
            acb_mul(t, logz, t, prec);
            acb_sub(t, t, z, prec);
            arb_const_log_sqrt2pi(acb_realref(u), prec);
            arb_add(acb_realref(t), acb_realref(t), acb_realref(u), prec);
        }
        else if (j == 1)
        {
            acb_mul_2exp_si(t, zinv, -1);
            acb_sub(t, logz, t, prec);
        }
        else
        {
            /* (-1)^j [1/(j (j-1) z^(j-1)) + 1/(2 j z^j)] */
            acb_pow_ui(u, zinv, j - 1, prec);
            acb_mul_2exp_si(t, zinv, -1);
            acb_mul_ui(t, t, j - 1, prec);
            acb_add_ui(t, t, 1, prec);
            acb_mul(t, t, u, prec);
            acb_div_ui(t, t, j * (j - 1), prec);
            if (j & 1)
                acb_neg(t, t);
        }

        /* sum part, divided by j! */
        _acb_hypgeom_gamma_stirling_sum_j(u, z, j, N, prec);
        if (j >= 2)
        {
            fmpz_t f;
            fmpz_init(f);
            fmpz_fac_ui(f, j);
            acb_div_fmpz(u, u, f, prec);
            fmpz_clear(f);
        }

        acb_add(res + i, t, u, prec);
        acb_add_error_mag(res + i, err + i);
    }

    acb_clear(logz);
    acb_clear(zinv);
    acb_clear(t);
    acb_clear(u);
    if (len <= 4)
    {
        for (i = 0; i < len; i++)
            mag_clear(err + i);
    }
    else
        _mag_vec_clear(err, len);
}

/* Number of Stirling terms for the Taylor coefficient of index j at
   |z| = 2^log2z and |arg(z)| <= argz (< pi/2), or -1 if the series does
   not reach the accuracy goal (as in the real case, with the factor
   1/cos(arg(z)/2)^(2n+j) of the remainder bound) */
static slong
_choose_n_j(double log2z, double argz, slong j, slong prec)
{
    double boundn, lbin, argf;
    slong n;

    argf = log(1.0 / cos(0.5 * argz)) * 1.4426950408889634;

    for (n = 1; ; n++)
    {
        if (j == 0)
            boundn = bernoulli_bound_2exp_si(2 * n) - (2 * n - 1) * log2z;
        else if (j == 1)
            boundn = bernoulli_bound_2exp_si(2 * n) - (2 * n) * log2z;
        else
        {
            lbin = (lgamma(2.0 * n + j - 1) - lgamma(2.0 * n + 1) - lgamma((double) j - 1)) * 1.4426950408889634;
            boundn = bernoulli_bound_2exp_si(2 * n) + lbin - (2 * n) * log2z + 1;
        }

        boundn += (2 * n + j) * argf;

        if (boundn <= -prec)
            return n;

        if (n > 1 && boundn > 1)
            return -1;

        if (n > 10 * prec + 100)
            return -1;
    }
}

/* Parameters for the Taylor coefficients of index j0, ..., j0 + len - 1 of
   log Gamma(z + eps), z complex: reflect (z -> 1 - z), shift r and number
   of Stirling terms n at z + r (or 1 - z + r). */
void
_acb_hypgeom_gamma_stirling_choose_param_jet(int * reflect, slong * r, slong * n,
    const acb_t z, int use_reflect, slong j0, slong len, slong prec)
{
    const arf_struct * a = arb_midref(acb_realref(z));
    const arf_struct * b = arb_midref(acb_imagref(z));
    double x, y, w, BETA, log2z, argz;
    slong rr, nn, nj, j, jtop;

    *reflect = 0;
    *r = 0;
    *n = 0;

    if (!arf_is_finite(a) || !arf_is_finite(b))
        return;

    jtop = j0 + len - 1;

    if (arf_cmpabs_2exp_si(a, 40) > 0 || arf_cmpabs_2exp_si(b, 40) > 0)
    {
        slong ab, bb;

        if (use_reflect && arf_sgn(a) < 0)
            *reflect = 1;

        if (arf_cmpabs_2exp_si(a, WORD_MAX / 16) >= 0 ||
            arf_cmpabs_2exp_si(b, WORD_MAX / 16) >= 0)
        {
            *n = 1;
            return;
        }

        ab = arf_abs_bound_lt_2exp_si(a);
        bb = arf_abs_bound_lt_2exp_si(b);
        log2z = FLINT_MAX(ab, bb) - 1;

        /* piecewise bound for the argument (after reflection, Re >= 0) */
        if (arf_sgn(a) < 0 && !(*reflect))
        {
            /* close to the negative real axis: the series does not
               converge uniformly; n = 0 gives an infinite error bound */
            if (arf_cmpabs(a, b) > 0)
                return;
            argz = 0.75 * 3.1415926535897932;
        }
        else
        {
            argz = (arf_cmpabs(a, b) <= 0) ? 0.5 * 3.1415926535897932 : 0.25 * 3.1415926535897932;
        }

        nn = 1;
        for (j = j0; j <= jtop; j += FLINT_MAX(1, jtop - j0))
        {
            nj = _choose_n_j(log2z, argz, j, prec);
            if (nj < 0)
                nj = 1;
            nn = FLINT_MAX(nn, nj);
        }

        *n = nn;
        return;
    }

    x = arf_get_d(a, ARF_RND_UP);
    y = fabs(arf_get_d(b, ARF_RND_UP));

    if (x < -5.0 && use_reflect)
    {
        *reflect = 1;
        x = 1.0 - x;
    }

    BETA = GAMMA_STIRLING_BETA;

    if (BETA < 0.12)
    {
        if (prec <= 32768)
            BETA = 0.17;
        else if (prec <= 131072)
            BETA = 0.20;
        else
            BETA = 0.24;
    }

    w = FLINT_MAX(1.0, BETA * prec);

    /* argument reduction until Re(z) >= 1 and |z| >= w */
    rr = 0;
    if (x < 1.0)
        rr = (slong) ceil(1.0 - x);
    if ((x + rr) * (x + rr) + y * y < w * w)
        rr = FLINT_MAX(rr, (slong) ceil(sqrt(w * w - y * y) - x));

    for (;;)
    {
        log2z = 0.5 * log((x + rr) * (x + rr) + y * y) * 1.4426950408889634;
        argz = atan2(y, x + rr);

        nn = 1;
        for (j = j0; j <= jtop; j++)
        {
            if (j != j0 && j != jtop)
                continue;

            nj = _choose_n_j(log2z, argz, j, prec);

            if (nj < 0)
                break;

            nn = FLINT_MAX(nn, nj);
        }

        if (j > jtop)
            break;

        rr += FLINT_MAX(1, (slong) (w / 8));
    }

    *r = rr;
    *n = nn;
}
