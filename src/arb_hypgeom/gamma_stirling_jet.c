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
#include "arb.h"
#include "arb/impl.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/* c_{n,j} = B_{2n} (2n+j-2)! / (2n)! as a ball */
static void
_stirling_coeff_arb(arb_t c, const fmpq_t b, slong n, slong j, slong prec)
{
    fmpz_t t;
    slong i;

    fmpz_init(t);

    if (j == 0)
    {
        arb_set_round_fmpz(c, fmpq_numref(b), prec);
        fmpz_mul_ui(t, fmpq_denref(b), 2 * n * (2 * n - 1));
        arb_div_fmpz(c, c, t, prec);
    }
    else if (j == 1)
    {
        arb_set_round_fmpz(c, fmpq_numref(b), prec);
        fmpz_mul_ui(t, fmpq_denref(b), 2 * n);
        arb_div_fmpz(c, c, t, prec);
    }
    else
    {
        fmpz_set(t, fmpq_numref(b));
        for (i = 1; i <= j - 2; i++)
            fmpz_mul_ui(t, t, 2 * n + i);
        arb_set_round_fmpz(c, t, prec);
        arb_div_fmpz(c, c, fmpq_denref(b), prec);
    }

    fmpz_clear(t);
}

/* S^(j)(z) = (-1)^j z^(-(j+1)) sum_{n=1}^{N-1} c_{n,j} w^(n-1), w = 1/z^2,
   by Horner's rule (for low precision) */
void
_arb_hypgeom_gamma_stirling_sum_horner_j(arb_t s, const arb_t z, slong j, slong N, slong prec)
{
    arb_t b, t, zinv, w;
    mag_t zinv_mag;
    slong n, term_prec;
    slong * term_mags;
    bernoulli_cached_rev_t bern;

    if (N <= 1)
    {
        arb_zero(s);
        return;
    }

    arb_init(b);
    arb_init(t);
    arb_init(zinv);
    arb_init(w);
    mag_init(zinv_mag);

    arb_inv(zinv, z, prec);
    arb_mul(w, zinv, zinv, prec);
    arb_get_mag(zinv_mag, zinv);

    /* estimated log2 |c_{n,j} z^(-(2n+j-1))| minus the log2 of the
       accuracy goal (absolute for j <= 1, relative to (j-2)!/z^(j-1) for
       j >= 2), used only to choose the precision of each term */
    term_mags = flint_malloc(sizeof(slong) * N);
    {
        slong lz, acc, lr;

        lz = -MAG_EXP(zinv_mag);   /* lower bound for log2 |z| (roughly) */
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

    arb_zero(s);

    for (n = N - 1; n >= 1; n--)
    {
        term_prec = prec + term_mags[n];
        term_prec = FLINT_MIN(term_prec, prec);
        term_prec = FLINT_MAX(term_prec, 10);

        if (prec - term_prec > 200)
        {
            arb_set_round(t, w, term_prec);
            arb_mul(s, s, t, term_prec);
        }
        else
            arb_mul(s, s, w, term_prec);

        _stirling_coeff_arb(b, bernoulli_cached_rev_get(bern, 2 * n), n, j, term_prec);
        arb_add(s, s, b, term_prec);
    }

    bernoulli_cached_rev_clear(bern);

    if (j == 0)
    {
        arb_mul(s, s, zinv, prec);
    }
    else if (j == 1)
    {
        arb_mul(s, s, w, prec);
        arb_neg(s, s);
    }
    else
    {
        arb_pow_ui(t, zinv, j + 1, prec);
        arb_mul(s, s, t, prec);
        if (j & 1)
            arb_neg(s, s);
    }

    flint_free(term_mags);

    arb_clear(b);
    arb_clear(t);
    arb_clear(zinv);
    arb_clear(w);
    mag_clear(zinv_mag);
}

void
_arb_hypgeom_gamma_stirling_sum_j(arb_t s, const arb_t z, slong j, slong N, slong prec)
{
    /* same crossover as for the gamma function (j = 0) */
    if (prec <= 128 || (prec <= 768 && N <= 40) || (prec <= 2048 && N <= 16))
        _arb_hypgeom_gamma_stirling_sum_horner_j(s, z, j, N, prec);
    else
        _arb_hypgeom_gamma_stirling_sum_improved_j(s, z, j, N, 0, prec);
}

/* res[i] = [eps^(j0+i)] log Gamma(z + eps) for i < len, from the Stirling
   series with N terms, including the error bound */
void
_arb_hypgeom_gamma_stirling_jet_inner(arb_ptr res, const arb_t z, slong j0, slong len, slong N, slong prec)
{
    arb_t logz, zinv, t, u;
    mag_struct err1[4];
    mag_ptr err;
    slong i, j;

    if (len <= 0)
        return;

    arb_init(logz);
    arb_init(zinv);
    arb_init(t);
    arb_init(u);
    if (len <= 4)
    {
        err = err1;
        for (i = 0; i < len; i++)
            mag_init(err + i);
    }
    else
        err = _mag_vec_init(len);

    arb_gamma_stirling_bound(err, z, j0, len, N);

    if (j0 <= 1)
        arb_log(logz, z, prec);
    arb_inv(zinv, z, prec);

    for (i = 0; i < len; i++)
    {
        j = j0 + i;

        /* elementary part: the j-th Taylor coefficient of
           (z - 1/2) log z - z + log(2 pi) / 2 */
        if (j == 0)
        {
            arb_one(t);
            arb_mul_2exp_si(t, t, -1);
            arb_sub(t, z, t, prec);
            arb_mul(t, logz, t, prec);
            arb_sub(t, t, z, prec);
            arb_const_log_sqrt2pi(u, prec);
            arb_add(t, t, u, prec);
        }
        else if (j == 1)
        {
            arb_mul_2exp_si(t, zinv, -1);
            arb_sub(t, logz, t, prec);
        }
        else
        {
            /* (-1)^j [1/(j (j-1) z^(j-1)) + 1/(2 j z^j)] */
            arb_pow_ui(u, zinv, j - 1, prec);
            arb_mul_2exp_si(t, zinv, -1);
            arb_mul_ui(t, t, j - 1, prec);
            arb_add_ui(t, t, 1, prec);
            arb_mul(t, t, u, prec);
            arb_div_ui(t, t, j * (j - 1), prec);
            if (j & 1)
                arb_neg(t, t);
        }

        /* sum part, divided by j! */
        _arb_hypgeom_gamma_stirling_sum_j(u, z, j, N, prec);
        if (j >= 2)
        {
            fmpz_t f;
            fmpz_init(f);
            fmpz_fac_ui(f, j);
            arb_div_fmpz(u, u, f, prec);
            fmpz_clear(f);
        }

        arb_add(res + i, t, u, prec);
        arb_add_error_mag(res + i, err + i);
    }

    arb_clear(logz);
    arb_clear(zinv);
    arb_clear(t);
    arb_clear(u);
    if (len <= 4)
    {
        for (i = 0; i < len; i++)
            mag_clear(err + i);
    }
    else
        _mag_vec_clear(err, len);
}

/* Number of Stirling terms for the Taylor coefficient of index j at |z| =
   2^log2z (z real positive), or -1 if the series does not reach the
   accuracy goal: absolute 2^-prec for j <= 1, and 2^-prec relative to the
   leading term 1/(j (j-1) z^(j-1)) for j >= 2. */
static slong
_choose_n_j(double log2z, slong j, slong prec)
{
    double boundn, lbin;
    slong n;

    for (n = 1; ; n++)
    {
        if (j == 0)
            boundn = bernoulli_bound_2exp_si(2 * n) - (2 * n - 1) * log2z;
        else if (j == 1)
            boundn = bernoulli_bound_2exp_si(2 * n) - (2 * n) * log2z;
        else
        {
            /* log2 binomial(2n+j-2, j-2) */
            lbin = (lgamma(2.0 * n + j - 1) - lgamma(2.0 * n + 1) - lgamma((double) j - 1)) * 1.4426950408889634;
            boundn = bernoulli_bound_2exp_si(2 * n) + lbin - (2 * n) * log2z + 1;
        }

        if (boundn <= -prec)
            return n;

        /* the terms no longer decrease */
        if (n > 1 && boundn > 1)
            return -1;

        if (n > 10 * prec + 100)
            return -1;
    }
}

/* Parameters for the Taylor coefficients of index j0, ..., j0 + len - 1 of
   log Gamma(x + eps), x real: reflect (x -> 1 - x), shift r and number of
   Stirling terms n at x + r (or 1 - x + r). */
void
_arb_hypgeom_gamma_stirling_choose_param_jet(int * reflect, slong * r, slong * n,
    const arb_t x, int use_reflect, slong j0, slong len, slong prec)
{
    const arf_struct * a = arb_midref(x);
    double xd, w, BETA, log2z;
    slong rr, nn, nj, j, jtop;

    *reflect = 0;
    *r = 0;
    *n = 0;

    if (!arf_is_finite(a))
        return;

    jtop = j0 + len - 1;

    if (arf_cmpabs_2exp_si(a, 40) > 0)
    {
        if (use_reflect && arf_sgn(a) < 0)
            *reflect = 1;

        log2z = ARF_EXP(a) - 1;

        if (COEFF_IS_MPZ(ARF_EXP(a)) || log2z > (double) (WORD_MAX / 16))
        {
            *n = 1;
            return;
        }

        nn = 1;
        for (j = j0; j <= jtop; j += FLINT_MAX(1, jtop - j0))
        {
            nj = _choose_n_j(log2z, j, prec);
            if (nj < 0)
                nj = 1;
            nn = FLINT_MAX(nn, nj);
        }

        *n = nn;
        return;
    }

    xd = arf_get_d(a, ARF_RND_UP);

    if (xd < -5.0 && use_reflect)
    {
        *reflect = 1;
        xd = 1.0 - xd;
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

    rr = 0;
    if (xd < 1.0 || xd < w)
        rr = (slong) ceil(FLINT_MAX(1.0, w) - xd);

    for (;;)
    {
        log2z = log(xd + rr) * 1.4426950408889634;

        nn = 1;
        for (j = j0; j <= jtop; j++)
        {
            /* the index with the largest n is j0 or jtop */
            if (j != j0 && j != jtop)
                continue;

            nj = _choose_n_j(log2z, j, prec);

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
