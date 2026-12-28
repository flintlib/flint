/*
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "ulong_extras.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"

/* extra primes pay off when n (H + 64) exceeds this (H: coefficient bits) */
#define LIFT_COST_EXTRA_PRIMES 32768.0

/* approximate log2 of the Mignotte bound without the factor lc (doubles) */
static double
_approx_mignotte_bits(const fmpz_poly_t f)
{
    slong n = fmpz_poly_degree(f), i, j, e, emax = WORD_MIN;
    double s = 0.0, lnorm, llc, best = 0.0;

    for (i = 0; i <= n; i++)
        if (!fmpz_is_zero(f->coeffs + i))
            emax = FLINT_MAX(emax, (slong) fmpz_bits(f->coeffs + i));
    for (i = 0; i <= n; i++)
    {
        double m;
        if (fmpz_is_zero(f->coeffs + i))
            continue;
        m = fmpz_get_d_2exp(&e, f->coeffs + i);
        s += ldexp(m * m, 2 * (e - emax));
    }
    lnorm = emax + 0.5 * log2(s);
    {
        double m = fmpz_get_d_2exp(&e, fmpz_poly_lead(f));
        llc = e + log2(fabs(m));
    }
    for (j = 0; j <= n - 1; j++)
    {
        double lb1 = (lgamma(n) - lgamma(j + 1.0) - lgamma(n - j)) / log(2.0) + lnorm;
        double lb2 = (j >= 1) ? (lgamma(n) - lgamma((double) j) - lgamma(n - j + 1.0)) / log(2.0) + llc : -1e300;
        double hi = FLINT_MAX(lb1, lb2), lo = FLINT_MIN(lb1, lb2);
        double v = hi + log2(1.0 + exp2(lo - hi));
        best = FLINT_MAX(best, v);
    }
    return best - llc;
}

/* precision of the trace certificate with K = 1 (see factor_ladder.c):
   bits lc + Fujiwara root bound + log n + margin */
static slong
_approx_cert_bits(const fmpz_poly_t f)
{
    slong n = fmpz_poly_degree(f), k, lb = fmpz_bits(fmpz_poly_lead(f)), R = 0;
    for (k = 1; k <= n; k++)
    {
        const fmpz * c = f->coeffs + n - k;
        if (!fmpz_is_zero(c))
        {
            slong b = ((slong) fmpz_bits(c) - lb + k) / k + 2;
            R = FLINT_MAX(R, b);
        }
    }
    return lb + R + FLINT_BIT_COUNT(n) + 26;
}

/* where the byte DDF (Frobenius by the row matrix, byte gcds) beats both
   the word DDF and the byte Berlekamp (measured on x86-64) */
static int
_u8_small_ddf_is_fast(ulong p, slong n)
{
    if (p > 127 || n < 2)
        return 0;
    if (p <= 3)
        return n <= 72;
    if (p <= 13)
        return n <= 192;
    return n < 448;
}

static void
_cp_ddf(nmod_poly_factor_t ddf, slong ** degs, const nmod_poly_t t,
        ulong p, slong n, flint_rand_t state)
{
    if (_u8_small_ddf_is_fast(p, n))
        _nmod_poly_factor_distinct_deg_u8_small(ddf, degs, t);
    else if (_nmod_poly_factor_berlekamp_u8_is_fast(p, n))
        _nmod_poly_factor_berlekamp_u8_ddf(ddf, degs, t, state);
    else
        nmod_poly_factor_distinct_deg(ddf, t, degs);
}

/* relative cost of a DDF (units as in the cost cap below) */
static double
_cp_ddf_cost(ulong p, slong n)
{
    if (p < 13)
        return 1.2 * n * (double) n;
    if (_u8_small_ddf_is_fast(p, n))
        return 1.0 * n * (double) n;
    if (_nmod_poly_factor_berlekamp_u8_is_fast(p, n))
        return 0.09 * pow((double) n, 2.5);
    return 0.15 * pow((double) n, 2.5);
}

#define CHOOSE_PRIME_JUMP_LIMIT (UWORD(1) << (FLINT_BITS / 2 + 8))

/*
    Choose a prime p for factoring the primitive squarefree polynomial f
    (degree n >= 4) and set fac to the factorisation of f mod p (monic,
    irreducible factors).

    Candidate primes p = 2, 3, 5, ... must preserve the degree, give a
    nonzero constant term and a squarefree image. For each candidate only
    the distinct-degree factorisation is computed; its degree pattern is
    intersected into the subset-sum set Z. If Z shows that f must be
    irreducible, return 1 (fac is then undefined). Otherwise the prime with
    the fewest local factors is split by equal-degree factorisation and 0
    is returned.

    If kfixed > 0, exactly kfixed candidates are examined (unless
    irreducibility is proven earlier). Otherwise the number is chosen by
    cost: few primes when the degree is large compared to the coefficient
    size (a DDF then costs more than certifying by lifting), and more
    primes, up to 8, while lifting is expensive and the degree set keeps
    shrinking, or when the best image has anomalously many local factors,
    all of the same degree.
*/
int
_fmpz_poly_factor_choose_prime(nmod_poly_factor_t fac, ulong * pp,
                zassenhaus_prune_t Z, const fmpz_poly_t f, slong kfixed)
{
    const slong n = f->length - 1;
    slong kbase, kmax, ngood = 0, best_r = WORD_MAX;
    slong prev_size = n - 1, i, j, failures = 0, coeff_failures = 0;
    slong H = FLINT_ABS(fmpz_poly_max_bits(f));
    ulong p = 1, best_p = 0;
    slong * degs, * best_degs;
    nmod_poly_factor_t ddf, best;
    flint_rand_t state;
    int res = 0;
    double ddf_est = 0, lift_est = -1, last_rec_est = -1.0;
    slong est_r = -1, cld_bits = 0, mig_bits = 0, cert_bits = 0;

    if (kfixed > 0)
    {
        kbase = kmax = kfixed;
    }
    else
    {
        kbase = (slong) ceil(2.0 * (H + 64) / n);
        kbase = FLINT_MAX(kbase, 1);
        kbase = FLINT_MIN(kbase, 3);
        /* very large coefficients: lifting is expensive and a DDF is
           cheap, so search longer for an irreducibility certificate */
        kmax = (H >= 8 * n) ? 16 : 8;
    }

    flint_rand_init(state);
    degs = flint_malloc((n + 1) * sizeof(slong));
    best_degs = flint_malloc((n + 1) * sizeof(slong));
    nmod_poly_factor_init(best);

    /*
        The loop ends: only the finitely many primes dividing the leading
        coefficient, the constant term or the discriminant of f are
        inadmissible.
    */
    while (ngood < kmax)
    {
        nmod_poly_t t;
        slong rp, size;

        p = n_nextprime(p, 0);

        /*
            Inadmissible primes come in runs: many low-degree factors
            collide modulo small primes, and a leading coefficient or
            constant term may be divisible by all small primes (a
            primorial, say). After consecutive failures (3 for
            squarefreeness, 16 for the coefficients), jump geometrically
            instead of scanning consecutive primes (an isolated failure is
            just bad luck, and larger primes make the DDF more expensive).
            The leading and constant coefficients are checked first, which
            costs much less than reducing f.
        */
        if (fmpz_fdiv_ui(fmpz_poly_lead(f), p) == 0 ||
            fmpz_fdiv_ui(f->coeffs + 0, p) == 0)
        {
            if (++coeff_failures >= 16 && p < CHOOSE_PRIME_JUMP_LIMIT)
                p = 2 * p;
            continue;
        }
        coeff_failures = 0;

        nmod_poly_init(t, p);
        fmpz_poly_get_nmod_poly(t, f);

        if (!((p <= 127 && n >= 64) ? _nmod_poly_is_squarefree_u8_small(t)
                                    : nmod_poly_is_squarefree(t)))
        {
            nmod_poly_clear(t);
            if (++failures >= 3 && p < CHOOSE_PRIME_JUMP_LIMIT)
                p = 2 * p;
            continue;
        }
        failures = 0;

        /* the cost cap below assumed the next prime cheap: check again
           with the actual prime */
        if (last_rec_est > 0 && ngood >= 1 &&
            (ngood + 1) * _cp_ddf_cost(p, n) > last_rec_est)
        {
            nmod_poly_clear(t);
            break;
        }

        nmod_poly_make_monic(t, t);
        ngood++;

        nmod_poly_factor_init(ddf);
        _cp_ddf(ddf, &degs, t, p, n, state);
        nmod_poly_clear(t);

        rp = 0;
        zassenhaus_prune_start_add_factors(Z);
        for (j = 0; j < ddf->num; j++)
        {
            slong cnt = (ddf->p[j].length - 1) / degs[j];
            zassenhaus_prune_add_factor(Z, degs[j], cnt);
            rp += cnt;
        }
        zassenhaus_prune_end_add_factors(Z);

        if (rp == 1 || zassenhaus_prune_must_be_irreducible(Z))
        {
            nmod_poly_factor_clear(ddf);
            res = 1;
            goto cleanup;
        }

        if (rp <= best_r)
        {
            nmod_poly_factor_swap(best, ddf);
            for (j = 0; j < best->num; j++)
                best_degs[j] = degs[j];
            best_r = rp;
            best_p = p;
        }
        nmod_poly_factor_clear(ddf);

        size = 0;
        for (i = 1; i < n; i++)
            size += Z->pos_degs[i];

        /* with a large leading coefficient the trace-based block search
           cannot help, so recombination of many local factors is lattice
           based and its cost grows quickly with r: look at least at three
           primes for an image with fewer factors */
        if (kfixed <= 0 && kbase < 3 && best_r > 16 &&
                fmpz_bits(fmpz_poly_lead(f)) > 20)
            kbase = 3;
        /* conversely, when many primes had to be skipped (typical of
           products of many factors) the images are expensive to factor
           and their numbers of factors are similar; with a small leading
           coefficient the block search handles the recombination */
        else if (kfixed <= 0 && ngood == 1 && p > 64 && n >= 256 &&
                fmpz_bits(fmpz_poly_lead(f)) <= 20)
            kbase = 1;

        if (ngood >= kbase && kfixed <= 0)
        {
            /* extra primes only pay off when lifting is expensive */
            int costly = ((double) n * (H + 64) >= LIFT_COST_EXTRA_PRIMES);
            int shrinking = costly && (((size < prev_size) && (H >= n)) ||
                                       (H >= 8 * n && size > 0));
            int anomalous = 0;

            /* many local factors all of the same degree >= 2 suggests an
               unlucky prime (e.g. f built to split into quadratics modulo
               the small primes); try further primes, unless r is small
               enough for the recombination to be cheap anyway */
            if (best_r > n / 4 && best_r >= 16 && best_degs[0] >= 2)
            {
                anomalous = 1;
                for (j = 0; j < best->num; j++)
                    if (best_degs[j] != best_degs[0])
                        anomalous = 0;
            }

            if (!shrinking && !anomalous)
                break;
        }

        if (kfixed <= 0 && ngood >= 1 && n >= 128)
        {
            /*
                Cost cap (units of about 1e-5 ms on x86-64): a
                DDF costs about 4 n^2 (more for word-size primes); the work
                after the prime choice is estimated as lifting to the
                precision B of the final method (Mignotte bound when
                Zassenhaus will be used, else the starting precision of van
                Hoeij / the knapsack), 2.5 n B log2 r, plus 10 r^3 for the
                recombination. The next prime is examined only if all DDFs
                together stay below this estimate.
            */
            double rec_est;
            if (lift_est < 0)
            {
                fmpz_t T;
                fmpz_init(T);
                fmpz_poly_CLD_bound(T, f, n - 1);
                cld_bits = fmpz_bits(T);
                fmpz_poly_CLD_bound(T, f, 0);
                cld_bits = FLINT_MIN(cld_bits, (slong) fmpz_bits(T));
                mig_bits = (slong) _approx_mignotte_bits(f) + fmpz_bits(fmpz_poly_lead(f)) + 11;
                fmpz_clear(T);
                cert_bits = _approx_cert_bits(f);
                lift_est = 0;
            }
            if (best_r != est_r)
            {
                slong B = (best_r <= 5 && n <= 64) ? mig_bits : cld_bits + (slong) (2.5 * best_r);
                /* with few factors, an irreducible input is proved by the
                   trace certificate at about cert_bits */
                if (best_r <= 20)
                    B = FLINT_MIN(B, cert_bits + best_r);
                lift_est = 2.5 * n * (double) B * FLINT_MAX(1.0, log2((double) best_r));
                est_r = best_r;
            }
            /* with at most 12 factors the trace certificate usually ends
               the recombination cheaply */
            rec_est = lift_est + 10.0 * best_r * (double) best_r * best_r
                        + ((best_r <= 20) ? 40.0 : 200.0) * n * best_r;
            /* the next prime is the smallest admissible one after p */
            ddf_est = (p < 13) ? 1.2 * n * (double) n : 0.15 * pow((double) n, 2.5);
            last_rec_est = rec_est;
            if ((ngood + 1) * ddf_est > rec_est)
                break;
        }

        prev_size = size;
    }

    /* equal-degree splitting of the chosen image only */
    fac->num = 0;
    for (j = 0; j < best->num; j++)
    {
        if (best->p[j].length - 1 == best_degs[j])
        {
            nmod_poly_factor_insert(fac, best->p + j, 1);
        }
        else
        {
            nmod_poly_factor_t eq;
            nmod_poly_factor_init(eq);
            /* byte EDF, or byte Berlekamp for large blocks mod 2 */
            slong mj = best->p[j].length - 1;
            if (best_p == 2 && mj > 512)
                _nmod_poly_factor_berlekamp_u8(eq, best->p + j, state);
            else if (best_p <= 127 && mj <= 4096)
                _nmod_poly_factor_equal_deg_u8_small(eq, best->p + j, best_degs[j], state);
            else
                nmod_poly_factor_equal_deg(eq, best->p + j, best_degs[j]);
            nmod_poly_factor_concat(fac, eq);
            nmod_poly_factor_clear(eq);
        }
    }

    *pp = best_p;

cleanup:
    flint_rand_clear(state);
    nmod_poly_factor_clear(best);
    flint_free(degs);
    flint_free(best_degs);

    return res;
}
