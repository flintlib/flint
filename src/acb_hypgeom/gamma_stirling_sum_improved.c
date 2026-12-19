/*
    Copyright (C) 2021 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5 (derivatives)

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpq.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "bernoulli.h"
#include "arb_hypgeom/impl.h"
#include "acb_hypgeom/impl.h"

/* todo: move to acb module */
static void
acb_fma_ui(acb_t res, const acb_t x, ulong y, const acb_t z, slong prec)
{
    arf_t t;
    arf_init_set_ui(t, y); /* no need to free */
    arb_fma_arf(acb_realref(res), acb_realref(x), t, acb_realref(z), prec);
    arb_fma_arf(acb_imagref(res), acb_imagref(x), t, acb_imagref(z), prec);
}

/*
    The j-th derivative of the Stirling sum for complex z, by the algorithm
    of _arb_hypgeom_gamma_stirling_sum_improved_j (see there for the
    accuracy goal).
*/
void
_acb_hypgeom_gamma_stirling_sum_improved_j(acb_t s, const acb_t z, slong j, slong N, slong K, slong prec)
{
    acb_t t, zinv, w, u, S2, S3, S4;
    mag_t zinv_mag, err;
    slong n, term_prec, acc;
    slong * term_mags;
    slong i, l, k, M, g;
    slong * Mk;
    acb_ptr upow, ukpow;
    slong kodd, kpow_exp, wp;
    fmpz_t kpow;
    slong m;

    if (N <= 1)
    {
        acb_zero(s);
        return;
    }

    if (N == 2)
    {
        /* (-1)^j j! / (12 z^(j+1)) */
        fmpz_t jf;
        fmpz_init(jf);
        acb_init(t);
        acb_inv(t, z, prec);
        acb_pow_ui(s, t, j + 1, prec);
        fmpz_fac_ui(jf, j);
        acb_mul_fmpz(s, s, jf, prec);
        acb_div_ui(s, s, 12, prec);
        if (j & 1)
            acb_neg(s, s);
        acb_clear(t);
        fmpz_clear(jf);
        return;
    }

    if (K == 0)
    {
        if (prec <= 128)
            K = 1;
        else if (prec <= 1024)
            K = 2;
        else
        {
            K = 4 + 0.1 * sqrt(FLINT_MAX(prec - 4096, 0));
            K = FLINT_MIN(K, 100);
        }
    }

    acb_init(t);
    acb_init(zinv);
    acb_init(w);
    acb_init(u);
    acb_init(S2);
    acb_init(S3);
    acb_init(S4);
    mag_init(zinv_mag);
    mag_init(err);

    acb_inv(zinv, z, prec);
    acb_mul(w, zinv, zinv, prec);

    acb_get_mag(zinv_mag, zinv);

    term_mags = flint_malloc(sizeof(slong) * (N + 1));

    /* Avoid possible overflow. (This case is not interesting to handle well,
       but we need to handle it.) */
    if (mag_cmp_2exp_si(zinv_mag, 10) > 0)
        K = 1;

    /* Avoid possible underflow. */
    if (mag_cmp_2exp_si(zinv_mag, -100000) < 0)
        mag_set_ui_2exp_si(zinv_mag, 1, -100000);

    _arb_hypgeom_gamma_stirling_term_bounds_j(term_mags, zinv_mag, N + 1, j);

    /* We will assume below that term_mags is nonincreasing */
    for (n = N - 2; n >= 1; n--)
    {
        if (term_mags[n] < term_mags[n + 1])
            term_mags[n] = term_mags[n + 1];
    }

    /* log2 of the absolute accuracy goal relative to 2^-prec:
       log2((j-2)! / |z|^(j-1)) for j >= 2 (estimated) */
    if (j >= 2)
    {
        double lz = -mag_get_d_log2_approx(zinv_mag);
        acc = (slong) (lgamma((double) j - 1.0) * 1.4426950408889634 - (j - 1) * lz);
    }
    else
    {
        acc = 0;
    }

    Mk = NULL;

    if (K > 1)
    {
        Mk = flint_malloc(sizeof(slong) * (K + 1));
        Mk[0] = Mk[1] = N;

        for (k = 2; k <= K; k++)
        {
            double log2_k;

            Mk[k] = N;

            log2_k = log(k) * (1.0 / 0.693147180559945309);

            while (Mk[k] > 2)
            {
                slong e, Mnew;

                Mnew = Mk[k] - 1;
                e = term_mags[Mnew] - log2_k * (2 * Mnew) + FLINT_BIT_COUNT(N - Mnew);

                if (e < acc - prec)
                    Mk[k] = Mnew;
                else
                    break;
            }
        }

        /* We will assume that Mk is nonincreasing. */
        for (k = 2; k <= K; k++)
        {
            if (Mk[k] > Mk[k - 1])
                Mk[k] = Mk[k - 1];
        }

        while (K >= 2 && Mk[K] == Mk[K - 1])
            K--;

        M = Mk[K];

        mag_hurwitz_zeta_uiui(err, 2 * M, K);
        mag_mul_ui(err, err, N - M);
        mag_mul_2exp_si(err, err, term_mags[M]);

        for (k = 1; k < K; k++)
        {
            mag_t tt;
            mag_init(tt);
            mag_set_ui_lower(tt, k);
            mag_inv(tt, tt);
            mag_pow_ui(tt, tt, 2 * Mk[k]);
            mag_mul_ui(tt, tt, N - Mk[k]);
            mag_mul_2exp_si(tt, tt, term_mags[Mk[k]]);
            mag_add(err, err, tt);
            mag_clear(tt);
        }
    }
    else
    {
        M = N;
    }

    m = sqrt(N - M);
    m = FLINT_MAX(m, 1);

    /* S3 precision */
    wp = prec + term_mags[M] - acc;
    wp = FLINT_MIN(wp, prec);
    wp = FLINT_MAX(wp, 10);

    acb_zero(S3);

    /* todo: could avoid one mul + div with precomputation here */
    /* u = -1 / (2 pi z)^2 */
    acb_const_pi(u, wp);
    acb_mul(u, u, z, wp);
    acb_mul_2exp_si(u, u, 1);
    acb_mul(u, u, u, wp);
    acb_inv(u, u, wp);
    acb_neg(u, u);

    fmpz_init(kpow);
    upow = _acb_vec_init(m + 1);
    ukpow = _acb_vec_init(m + 1);

    _acb_vec_set_powers(upow, u, m + 1, wp);

    for (kodd = 1; kodd < K; kodd += 2)
    {
        for (k = kodd; k < K; k *= 2)
        {
            if (k == 1)
            {
                _acb_vec_set(ukpow, upow, m + 1);
                fmpz_one(kpow);
                kpow_exp = 0;
            }
            else if (k == kodd)
            {
                acb_set(ukpow + 0, upow + 0);
                for (l = 1; l <= FLINT_MIN(Mk[k] - M - 1, m); l++)
                {
                    if (l == 1)
                        fmpz_set_ui(kpow, k * k);
                    else
                        fmpz_mul_ui(kpow, kpow, k * k);
                    acb_div_fmpz(ukpow + l, upow + l, kpow, wp);
                }

                /* set kpow = k^(2M) */
                fmpz_ui_pow_ui(kpow, k * k, M);
                kpow_exp = 0;
            }
            else
            {
                /* compute x / k^(2l) given x / (k/2)^(2l) */
                for (l = 1; l <= FLINT_MIN(Mk[k] - M - 1, m); l++)
                    acb_mul_2exp_si(ukpow + l, ukpow + l, -2 * l);
                kpow_exp += 2 * M;
            }

            acb_zero(S4);

            for (n = Mk[k] - 1; n >= M; n--)
            {
                i = n - M;

                term_prec = FLINT_MAX(wp, 10);

                /* note: set_round makes small difference here */
                acb_fma_ui(S4, S4, (2 * n + j) * (2 * n + j - 1), ukpow + i % m, term_prec);

                if (i != 0 && i % m == 0)
                {
                    /* note: set_round makes small difference here */
                    acb_mul(S4, S4, ukpow + m, term_prec);
                }
            }

            /* divide by k^(2M) */
            if (k != 1)
            {
                if (!fmpz_is_one(kpow))
                    acb_div_fmpz(S4, S4, kpow, wp);

                acb_mul_2exp_si(S4, S4, -kpow_exp);
            }

            acb_add(S3, S3, S4, wp);
        }
    }

    /* multiply by -2 (2M+j-2)! u^M z^(1-j) */
    fmpz_fac_ui(kpow, 2 * M + j - 2);
    acb_mul_fmpz(S3, S3, kpow, wp);
    acb_pow_ui(u, u, M, wp);
    acb_mul(S3, S3, u, wp);
    if (j == 0)
    {
        acb_set_round(t, z, wp);
        acb_mul(S3, S3, t, wp);
    }
    else if (j >= 2)
    {
        acb_pow_ui(t, zinv, j - 1, wp);
        acb_mul(S3, S3, t, wp);
    }
    acb_mul_2exp_si(S3, S3, 1);
    acb_neg(S3, S3);

    acb_add_error_mag(S3, err);

    _acb_vec_clear(upow, m + 1);
    _acb_vec_clear(ukpow, m + 1);
    fmpz_clear(kpow);

    acb_zero(S2);

    m = sqrt(M);
    upow = _acb_vec_init(m + 1);
    _acb_vec_set_powers(upow, w, m + 1, prec);

    {
        fmpz nu[4], de[4], q[4];
        fmpz_t D, f;
        bernoulli_cached_rev_t bern;

        /* B_(2n) for n = M - 1, ..., 1: from the cache up to its size
           limit, generated in descending order above */
        bernoulli_cached_rev_init(bern, 2 * M - 2);

        for (l = 0; l < 4; l++)
        {
            fmpz_init(nu + l);
            fmpz_init(de + l);
            fmpz_init(q + l);
        }
        fmpz_init(D);
        fmpz_init(f);

        for (n = M - 1; n >= 1; n--)
        {
            i = n - 1;

            /* combine g consecutive terms with exact rational coefficients
               within a block of the rectangular splitting */
            if (i >= 4 && i % m >= 3 && prec >= 512 && prec <= 4096)
                g = 4;
            else if (i >= 3 && i % m >= 2)
                g = 3;
            else if (i >= 1 && i % m >= 1)
                g = 2;
            else
                g = 1;

            term_prec = prec + term_mags[n - g + 1] - acc;
            term_prec = FLINT_MIN(term_prec, prec);
            term_prec = FLINT_MAX(term_prec, 10);

            /* term n - l has coefficient nu[l] / de[l] */
            for (l = 0; l < g; l++)
                _arb_hypgeom_gamma_stirling_coeff_j(nu + l, de + l, bernoulli_cached_rev_get(bern, 2 * (n - l)), n - l, j);

            if (g == 1)
            {
                acb_set_round(u, upow + i % m, term_prec);
                acb_mul_fmpz(t, u, nu, term_prec);   /* todo: output-sensitive mul */
                acb_div_fmpz(t, t, de, term_prec);
            }
            else
            {
                /* q[g-1-l] = nu[l] prod_{l' != l} de[l'], D = prod de[l'],
                   q indexed by increasing power of w */
                for (l = 0; l < g; l++)
                {
                    slong l2;
                    fmpz_set(q + g - 1 - l, nu + l);
                    for (l2 = 0; l2 < g; l2++)
                        if (l2 != l)
                            fmpz_mul(q + g - 1 - l, q + g - 1 - l, de + l2);
                }
                fmpz_mul(D, de + 0, de + 1);
                for (l = 2; l < g; l++)
                    fmpz_mul(D, D, de + l);

                acb_dot_fmpz(t, NULL, 0, upow + i % m - (g - 1), 1, q, 1, g, term_prec);
                acb_div_fmpz(t, t, D, term_prec);
            }

            acb_add(S2, S2, t, term_prec);

            n -= g - 1;
            i -= g - 1;

            if (i != 0 && i % m == 0)
            {
                acb_set_round(u, upow + m, term_prec);   /* todo: output-sensitive mul */
                acb_mul(S2, S2, u, term_prec);
            }
        }

        for (l = 0; l < 4; l++)
        {
            fmpz_clear(nu + l);
            fmpz_clear(de + l);
            fmpz_clear(q + l);
        }
        fmpz_clear(D);
        fmpz_clear(f);

        bernoulli_cached_rev_clear(bern);
    }

    _acb_vec_clear(upow, m + 1);

    /* S2 = sum c_{n,j} w^(n-1); multiply by z^(-(j+1)) */
    if (j == 0)
    {
        acb_mul(S2, S2, zinv, prec);
    }
    else
    {
        acb_pow_ui(t, zinv, j + 1, prec);
        acb_mul(S2, S2, t, prec);
    }

    acb_add(s, S2, S3, prec);

    if (j & 1)
        acb_neg(s, s);

    flint_free(term_mags);

    if (Mk != NULL)
        flint_free(Mk);

    acb_clear(t);
    acb_clear(zinv);
    acb_clear(w);
    acb_clear(u);
    acb_clear(S2);
    acb_clear(S3);
    acb_clear(S4);
    mag_clear(zinv_mag);
    mag_clear(err);
}

void
acb_hypgeom_gamma_stirling_sum_improved(acb_t s, const acb_t z, slong N, slong K, slong prec)
{
    _acb_hypgeom_gamma_stirling_sum_improved_j(s, z, 0, N, K, prec);
}
