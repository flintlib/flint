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

/* primes grow geometrically after failures up to this size */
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

        if (!nmod_poly_is_squarefree(t))
        {
            nmod_poly_clear(t);
            if (++failures >= 3 && p < CHOOSE_PRIME_JUMP_LIMIT)
                p = 2 * p;
            continue;
        }
        failures = 0;

        nmod_poly_make_monic(t, t);
        ngood++;

        nmod_poly_factor_init(ddf);
        if (_nmod_poly_factor_berlekamp_u8_is_fast(p, n))
        {
            /* small degrees by gcds, the rest by a byte Berlekamp matrix;
               cheaper than the DDF here */
            _nmod_poly_factor_berlekamp_u8_ddf(ddf, &degs, t, state);
        }
        else
        {
            nmod_poly_factor_distinct_deg(ddf, t, &degs);
        }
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
