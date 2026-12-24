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
#include <stdlib.h>
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "thread_support.h"
#include "qfb.h"
#include "ecpp/impl.h"

/*
    One step of the down-run: given a probable prime N, find a fundamental
    discriminant D < 0 with 4N = t^2 + |D| v^2 and a trace t' of a curve
    with CM by D such that m = N + 1 - t' = s q with s smooth and q a
    probable prime with q > (N^(1/4) + 1)^2.

    The discriminants are products of prime discriminants p* with
    (p*|N) = 1, so that sqrt(D) mod N is a product of square roots of
    small integers, computed once per step (the "fastECPP" strategy of
    Morain). Only the K first such p* are used in a first pass, which
    bounds the number of square roots; K is doubled in further passes.

    Discriminants are tried in order of increasing expected cost of the
    root finding in the up-run (see ecpp_root_cost_estimate). Candidate
    orders are trial divided by all primes up to a bound B and collected
    in a pool; the pool is tested in decreasing order of the score
    "bits removed - cost / w", where w is the value (in exponentiations)
    of one bit of progress. The expected number of tests until a prime
    is found is E = ln(N) / (e^gamma ln(B)) by Mertens' theorem; the first
    pool has about 2.5 E candidates.

    Two rules avoid accepting candidates whose root finding is too
    expensive: only candidates within E / w bits of the best untested one
    are tested before more candidates are generated, and a candidate is
    never accepted if its net cost exceeds that of two fresh searches
    (in that case the step fails and the caller backtracks), except at the
    highest effort level.
*/

void
ecpp_down_init(ecpp_down_struct * d)
{
    slong i;
    fmpz_init(d->n);
    fmpz_init(d->m);
    fmpz_init(d->q);
    d->D = 0;
    d->nprimes = 0;
    d->radicals = 0;
    for (i = 0; i < 12; i++)
        fmpz_init(d->sqrtpd + i);
}

void
ecpp_down_clear(ecpp_down_struct * d)
{
    slong i;
    fmpz_clear(d->n);
    fmpz_clear(d->m);
    fmpz_clear(d->q);
    for (i = 0; i < 12; i++)
        fmpz_clear(d->sqrtpd + i);
}

/* Parameters (tuned on random primes of 128 to 3300 bits) *******************/

/* trial division bound: bits^2 / 8, at least 2048 (at 128 to 384 bits,
   this saves 8-13% over bits^2 / 16; neutral at 512 bits) */
static ulong
_sieve_bound(slong bits)
{
    double B = (double) bits * bits / 8.0;

    B = FLINT_MAX(B, 2048.0);
    B = FLINT_MIN(B, 4194304.0);
    /* round to a power of sqrt(2) so that the cached sieve is reused */
    B = pow(2.0, floor(2.0 * log(B) / log(2.0) + 0.5) / 2.0);
    return (ulong) B;
}

/* number of good prime discriminants used in the first pass */
static slong
_num_primes(slong bits)
{
    if (bits < 128) return 12;
    if (bits < 512) return 18;
    if (bits < 1024) return 21;
    if (bits < 2048) return 24;
    return 30;
}

/*
    From this size on, the smooth parts of the candidates are found in
    batches by remainder trees (see smooth.c), which allows a larger bound:
    a power of 2 close to 2 bits^2.
*/
slong ecpp_smooth_batch_bits = 1700;

static ulong
_smooth_bound(slong bits)
{
    double B = 2.0 * bits * bits;
    B = FLINT_MIN(B, 67108864.0);
    return UWORD(1) << (slong) floor(log(B) / log(2.0) + 0.5);
}

/* bound for |D| */
static slong
_disc_bound(slong bits)
{
    double D = (double) bits * bits / 16.0;
    D = FLINT_MIN(D, (double) (WORD(1) << 26));
    return FLINT_MAX((slong) D, 2000);
}

/* value of one bit of progress, in exponentiations */
#define GAIN_WEIGHT 4.0

/*
    Penalty for a discriminant whose tower is not cached yet, in
    exponentiations modulo N of the given size. A tower takes about
    2.2 h^0.64 |D|^0.49 us (within a factor 2.5 for |D| < 10^6), an
    exponentiation about 2.2 (bits / 128)^2.4 us, so for small N a new
    tower can cost as much as a hundred exponentiations. Since a tower
    computed now is reused by later proofs, only a tenth of this is
    charged (measured best at 96 and 128 bits: 10% fewer operations on
    the first few hundred proofs than without a penalty, 30% fewer than
    with the full one).
*/
static double
_tower_penalty(const ecpp_disc_struct * d, slong bits)
{
    if (d->D == -3 || d->D == -4 || ecpp_tower_is_cached(d->D))
        return 0.0;

    return 0.1 * pow((double) d->h, 0.64) * pow((double) (-d->D), 0.49)
        / pow(FLINT_MAX(bits, 64) / 128.0, 2.4);
}

/* size of the first pool, relative to the expected number of tests */
#define POOL_FACTOR 2.5

/* Thread-local cached sieve */
FLINT_TLS_PREFIX ecpp_sieve_struct _ecpp_sieve_cache[1];
FLINT_TLS_PREFIX int _ecpp_sieve_cache_init = 0;

static void
_ecpp_sieve_cleanup(void)
{
    if (_ecpp_sieve_cache_init)
        ecpp_sieve_clear(_ecpp_sieve_cache);
    _ecpp_sieve_cache_init = 0;
}

static const ecpp_sieve_struct *
_get_sieve(ulong B)
{
    if (_ecpp_sieve_cache_init && _ecpp_sieve_cache->B == B)
        return _ecpp_sieve_cache;
    if (_ecpp_sieve_cache_init)
        ecpp_sieve_clear(_ecpp_sieve_cache);
    else
        flint_register_cleanup_function(_ecpp_sieve_cleanup);
    ecpp_sieve_init(_ecpp_sieve_cache, B);
    _ecpp_sieve_cache_init = 1;
    return _ecpp_sieve_cache;
}

/* Thread-local cached product of primes for batch smoothness */
FLINT_TLS_PREFIX ecpp_smooth_struct _ecpp_smooth_cache[1];
FLINT_TLS_PREFIX int _ecpp_smooth_cache_init = 0;

static void
_ecpp_smooth_cleanup(void)
{
    if (_ecpp_smooth_cache_init)
        ecpp_smooth_clear(_ecpp_smooth_cache);
    _ecpp_smooth_cache_init = 0;
}

static const ecpp_smooth_struct *
_get_smooth(ulong B)
{
    if (_ecpp_smooth_cache_init && _ecpp_smooth_cache->B == B)
        return _ecpp_smooth_cache;
    if (_ecpp_smooth_cache_init)
        ecpp_smooth_clear(_ecpp_smooth_cache);
    else
        flint_register_cleanup_function(_ecpp_smooth_cleanup);
    ecpp_smooth_init(_ecpp_smooth_cache, B);
    _ecpp_smooth_cache_init = 1;
    return _ecpp_smooth_cache;
}

/* Candidates ****************************************************************/

typedef struct
{
    fmpz_t m;
    fmpz_t q;
    double score;
    slong disc;         /* index in the discriminant table */
    int tested;
}
_cand_struct;

static int
_cand_cmp(const void * a, const void * b)
{
    const _cand_struct * x = *(const _cand_struct **) a;
    const _cand_struct * y = *(const _cand_struct **) b;
    if (x->score > y->score) return -1;
    if (x->score < y->score) return 1;
    return 0;
}

/* BPSW test, exact for one limb (and for two limbs below 2^81) */
int
ecpp_is_probabprime(const fmpz_t q)
{
    if (fmpz_abs_fits_ui(q))
        return n_is_prime(fmpz_get_ui(q));

    if (fmpz_size(q) == 2)
    {
        /* trial division and a base-2 strong test, or a complete
           Miller-Rabin test (below 2^81, and always with 32-bit limbs) */
        ulong w[2];
        int r;
        fmpz_get_ui_array(w, 2, q);
        r = n_ll_is_prime_sw(w[1], w[0]);
        if (r != -1)
            return r;
        return fmpz_is_probabprime_lucas(q);
    }

    return fmpz_is_probabprime_BPSW(q);
}

/* Parallel helpers *********************************************************/

typedef struct
{
    fmpz * sqrts;
    const slong * idx;
    const ecpp_sqrt_ctx_struct * sq;
    int * ok;
}
_sqrt_work_t;

static void
_sqrt_worker(slong i, void * arg)
{
    _sqrt_work_t * w = arg;
    slong pi = w->idx[i];
    w->ok[i] = ecpp_sqrt_si(w->sqrts + pi, ecpp_prime_disc(pi), w->sq);
}

typedef struct
{
    _cand_struct ** c;
    int * isp;
}
_prp_work_t;

static void
_prp_worker(slong i, void * arg)
{
    _prp_work_t * w = arg;
    w->isp[i] = ecpp_is_probabprime(w->c[i]->q);
}

#define TIMER_START double _t0 = ecpp_verbose ? ecpp_wall_time() : 0.0
#define TIMER_STOP(field, counter) do { if (ecpp_verbose) { \
    ecpp_profile.field += ecpp_wall_time() - _t0; ecpp_profile.counter++; } } while (0)

/*
    Extend the Kronecker symbols good[i] = ((p_i*|N) = 1), the ranks among
    the good prime discriminants and the flags sqrt_known to the first
    "upto" prime discriminants. Returns a prime p dividing N if one is
    found (then N is composite unless N = p), and 0 otherwise.
*/
static ulong
_extend_good(int * good, int * rank, int * sqrt_known, slong * npd, slong * ngood,
    slong upto, const fmpz_t N, ulong N8)
{
    slong i;

    for (i = *npd; i < upto; i++)
    {
        slong pd = ecpp_prime_disc(i);
        sqrt_known[i] = 0;
        if (pd == -4)
            good[i] = (N8 % 4 == 1);
        else if (pd == 8)
            good[i] = (N8 == 1 || N8 == 7);
        else if (pd == -8)
            good[i] = (N8 == 1 || N8 == 3);
        else
        {
            ulong p = FLINT_ABS(pd);
            ulong r = fmpz_fdiv_ui(N, p);
            if (r == 0)
                return p;
            good[i] = (n_jacobi(r, p) == 1);
        }
        rank[i] = good[i] ? (*ngood)++ : ECPP_PRIME_DISC_MAX;
    }

    *npd = upto;
    return 0;
}

int
ecpp_down_step(ecpp_down_struct * res, const fmpz_t N, int effort,
    const fmpz * exclude, slong nexclude, flint_rand_t state)
{
    slong bits = fmpz_bits(N);
    const ecpp_sieve_struct * S = NULL;
    const ecpp_smooth_struct * SM = NULL;
    fmpz * pend_m = NULL, * pend_s = NULL;
    slong * pend_disc = NULL;
    double * pend_cost = NULL;
    slong npend = 0, pend_alloc = 0;
    const ecpp_disc_struct * tab;
    slong tab_len, Dmax, i, j, k, K, Kprev, pass, maxpass, ip;
    ulong * Np1res, * tres, * mres;
    int * good, * rank, * sqrt_known;
    slong npd, ngood;
    int rad[64];
    fmpz * sqrts;
    ecpp_sqrt_ctx_t sq;
    fmpz_t s, t, v, m, sm, tr[3];
    _cand_struct * cands;
    _cand_struct ** order;
    slong ncands, cands_alloc, ntested, batch, new_since;
    double expected_prp;
    ulong N8 = fmpz_fdiv_ui(N, 8);
    int result = -1;
    /* threads only pay off from a few hundred bits */
    slong nthreads = (bits >= 400) ? FLINT_MIN(flint_get_num_available_threads(), 64) : 1;

    (void) state;

    Dmax = _disc_bound(bits) * ((effort == 0) ? 1 : (effort == 1) ? 4 : 32);
    Dmax = FLINT_MIN(Dmax, WORD(1) << 22);
    if (bits >= ecpp_smooth_batch_bits)
        SM = _get_smooth(_smooth_bound(bits));
    else
        S = _get_sieve(_sieve_bound(bits));
    tab_len = ecpp_disc_table(&tab, Dmax);

    good = flint_malloc(3 * ECPP_PRIME_DISC_MAX * sizeof(int));
    rank = good + ECPP_PRIME_DISC_MAX;
    sqrt_known = rank + ECPP_PRIME_DISC_MAX;

    /* Kronecker symbols (p*|N) = (N|p) for the first npd prime
       discriminants (extended below when more are needed), and the rank
       of each among the good ones */
    npd = 0;
    ngood = 0;
    {
        ulong p = _extend_good(good, rank, sqrt_known, &npd, &ngood,
            FLINT_MIN(3 * _num_primes(bits) + 16, ECPP_PRIME_DISC_MAX), N, N8);
        if (p != 0)
        {
            /* N has the factor p: composite unless N = p, which is too
               small to need a step (not reachable from ecpp_prove) */
            flint_free(good);
            return (fmpz_cmp_ui(N, p) == 0) ? -1 : 0;
        }
    }

    if (!ecpp_sqrt_ctx_init(sq, N))
    {
        ecpp_sqrt_ctx_clear(sq);
        flint_free(good);
        return 0;
    }

    sqrts = _fmpz_vec_init(ECPP_PRIME_DISC_MAX);
    if (S != NULL)
    {
        Np1res = flint_malloc(3 * S->nchunks * sizeof(ulong));
        tres = Np1res + S->nchunks;
        mres = tres + S->nchunks;
    }
    else
    {
        Np1res = tres = mres = NULL;
    }

    fmpz_init(s); fmpz_init(t); fmpz_init(v); fmpz_init(m); fmpz_init(sm);
    for (k = 0; k < 3; k++)
        fmpz_init(tr[k]);

    fmpz_add_ui(m, N, 1);
    if (S != NULL)
        ecpp_sieve_residues(Np1res, m, S);

    cands_alloc = 64;
    cands = flint_malloc(cands_alloc * sizeof(_cand_struct));
    ncands = 0;
    order = NULL;
    ntested = 0;

    expected_prp = bits * 0.6931 / (1.781 * log((double) (S != NULL ? S->B : SM->B)));
    batch = FLINT_MAX(8, (slong) (POOL_FACTOR * expected_prp));
    new_since = 0;

    /* levels of degree l solvable by radicals for this N (rad[3] = -2 if
       Cardano's formula is not used, see ECPP_ROOT_MAX_VAL) */
    for (k = 0; k < 64; k++)
    {
        rad[k] = 0;
        if (bits >= ecpp_radical_min_bits &&
            k >= ECPP_RADICAL_MIN_DEG && k <= ECPP_RADICAL_MAX_DEG && n_is_prime(k))
        {
            ulong r = fmpz_fdiv_ui(N, k);
            rad[k] = (r == 1) ? 1 : (r == (ulong) k - 1) ? 2 : 0;
            if (rad[k] != 0 && ecpp_grp_valuation(N, k, rad[k] == 2) > ECPP_ROOT_MAX_VAL)
                rad[k] = 0;
        }
    }
    if (ecpp_grp_valuation(N, 3, fmpz_fdiv_ui(N, 3) == 2) > ECPP_ROOT_MAX_VAL)
        rad[3] = -2;

    Kprev = 0;
    K = _num_primes(bits);
    maxpass = effort ? 6 : 2;

    for (pass = 0; pass < maxpass; pass++)
    {
        /* enough prime discriminants for K good ones */
        while (ngood < K && npd < ECPP_PRIME_DISC_MAX)
        {
            ulong p = _extend_good(good, rank, sqrt_known, &npd, &ngood,
                FLINT_MIN(2 * npd, ECPP_PRIME_DISC_MAX), N, N8);
            if (p != 0)
            {
                result = (fmpz_cmp_ui(N, p) == 0) ? -1 : 0;
                goto cleanup;
            }
        }

        /* with several threads, compute the square roots needed by this
           pass in parallel beforehand */
        if (nthreads > 1)
        {
            slong * idx = flint_malloc(ECPP_PRIME_DISC_MAX * sizeof(slong));
            int * okv = flint_malloc(ECPP_PRIME_DISC_MAX * sizeof(int));
            slong nidx = 0;
            _sqrt_work_t w;

            for (j = 0; j < npd; j++)
                if (good[j] && rank[j] < K && !sqrt_known[j])
                    idx[nidx++] = j;

            w.sqrts = sqrts;
            w.idx = idx;
            w.sq = sq;
            w.ok = okv;
            {
                TIMER_START;
                flint_parallel_do(_sqrt_worker, &w, nidx, 0, FLINT_PARALLEL_DYNAMIC);
                if (ecpp_verbose)
                {
                    ecpp_profile.sqrt += ecpp_wall_time() - _t0;
                    ecpp_profile.nsqrt += nidx;
                }
            }

            for (j = 0; j < nidx; j++)
            {
                if (okv[j] != 1)
                {
                    /* 0: N is composite; -1: inconclusive, give up */
                    result = (okv[j] == 0) ? 0 : -1;
                    flint_free(idx);
                    flint_free(okv);
                    goto cleanup;
                }
                sqrt_known[idx[j]] = 1;
            }

            flint_free(idx);
            flint_free(okv);
        }

        for (i = 0; i <= tab_len; i++)
        {
            const ecpp_disc_struct * d = (i < tab_len) ? tab + i : NULL;

            if (d != NULL)
            {
                slong D = d->D, ntr;
                int maxrank = 0, cok;

                /* need |D| < 4N */
                if (bits < 40 && fmpz_cmp_si(N, (-D) / 4 + 1) <= 0)
                    continue;

                /* all prime discriminants good, with new ones in this pass */
                for (j = 0; j < d->nprimes; j++)
                {
                    if (d->p[j] >= npd || !good[d->p[j]])
                        break;
                    maxrank = FLINT_MAX(maxrank, rank[d->p[j]]);
                }
                if (j < d->nprimes || maxrank >= K || maxrank < Kprev)
                    continue;

                /* s = sqrt(D) mod N */
                fmpz_one(s);
                for (j = 0; j < d->nprimes; j++)
                {
                    slong pi = d->p[j];
                    if (!sqrt_known[pi])
                    {
                        int sok;
                        TIMER_START;
                        sok = ecpp_sqrt_si(sqrts + pi, ecpp_prime_disc(pi), sq);
                        TIMER_STOP(sqrt, nsqrt);
                        if (sok != 1)
                        {
                            /* 0: N is composite; -1: inconclusive */
                            result = (sok == 0) ? 0 : -1;
                            goto cleanup;
                        }
                        sqrt_known[pi] = 1;
                    }
                    fmpz_mul(s, s, sqrts + pi);
                    fmpz_mod(s, s, N);
                }

                {
                    TIMER_START;
                    cok = qfb_cornacchia(t, v, N, D, s);
                    TIMER_STOP(corn, ncorn);
                }
                if (!cok)
                    continue;

                /* traces up to sign: t, and 2v (D = -4) or (t +- 3v)/2 (D = -3) */
                fmpz_set(tr[0], t);
                ntr = 1;
                if (D == -4)
                {
                    fmpz_mul_2exp(tr[1], v, 1);
                    ntr = 2;
                }
                else if (D == -3)
                {
                    fmpz_mul_ui(tr[1], v, 3);
                    fmpz_add(tr[1], tr[1], t);
                    fmpz_fdiv_q_2exp(tr[1], tr[1], 1);
                    fmpz_mul_ui(tr[2], v, 3);
                    fmpz_sub(tr[2], t, tr[2]);
                    fmpz_fdiv_q_2exp(tr[2], tr[2], 1);
                    ntr = 3;
                }

                for (k = 0; k < ntr; k++)
                {
                    int sgn;
                    TIMER_START;

                    fmpz_abs(tr[k], tr[k]);
                    if (S != NULL)
                        ecpp_sieve_residues(tres, tr[k], S);

                    for (sgn = 0; sgn < 2; sgn++)
                    {
                        _cand_struct * c;

                        /* m = N + 1 -+ t */
                        fmpz_add_ui(m, N, 1);
                        if (sgn == 0)
                        {
                            fmpz_sub(m, m, tr[k]);
                            if (S != NULL)
                                ecpp_sieve_sub(mres, Np1res, tres, S);
                        }
                        else
                        {
                            if (fmpz_is_zero(tr[k]))
                                continue;
                            fmpz_add(m, m, tr[k]);
                            if (S != NULL)
                                ecpp_sieve_add(mres, Np1res, tres, S);
                        }

                        if (S == NULL)
                        {
                            /* smooth part found later, in a batch */
                            if (npend == pend_alloc)
                            {
                                slong na = FLINT_MAX(64, 2 * pend_alloc);
                                pend_m = flint_realloc(pend_m, na * sizeof(fmpz));
                                pend_s = flint_realloc(pend_s, na * sizeof(fmpz));
                                pend_disc = flint_realloc(pend_disc, na * sizeof(slong));
                                pend_cost = flint_realloc(pend_cost, na * sizeof(double));
                                for (ip = pend_alloc; ip < na; ip++)
                                {
                                    fmpz_init(pend_m + ip);
                                    fmpz_init(pend_s + ip);
                                }
                                pend_alloc = na;
                            }
                            fmpz_set(pend_m + npend, m);
                            pend_disc[npend] = i;
                            pend_cost[npend] = (ecpp_root_cost(d->h, d->nprimes, rad)
                                + _tower_penalty(d, bits)) / GAIN_WEIGHT;
                            npend++;
                            continue;
                        }

                        fmpz_set(sm, m);
                        ecpp_sieve_remove(sm, s, mres, S);

                        /* q = m (prime order) would be valid but makes no
                           progress, and the old FLINT verifier rejects it */
                        if (fmpz_cmp(sm, N) >= 0 || fmpz_equal(sm, m) ||
                                !ecpp_q_large_enough(sm, N))
                            continue;

                        if (ncands == cands_alloc)
                        {
                            cands_alloc *= 2;
                            cands = flint_realloc(cands, cands_alloc * sizeof(_cand_struct));
                        }
                        c = cands + ncands;
                        fmpz_init_set(c->m, m);
                        fmpz_init_set(c->q, sm);
                        c->score = (double) (bits - fmpz_bits(sm))
                            - (ecpp_root_cost(d->h, d->nprimes, rad)
                                + _tower_penalty(d, bits)) / GAIN_WEIGHT;
                        c->disc = i;
                        c->tested = 0;
                        ncands++;
                        new_since++;
                    }

                    TIMER_STOP(sieve, nsieve);
                }
            }

            /* smooth parts of the pending candidates */
            if (npend > 0 && (d == NULL || new_since + npend >= batch))
            {
                TIMER_START;
                ecpp_smooth_parts(pend_s, pend_m, npend, SM);
                for (ip = 0; ip < npend; ip++)
                {
                    _cand_struct * c;

                    fmpz_divexact(sm, pend_m + ip, pend_s + ip);
                    if (fmpz_cmp(sm, N) >= 0 || fmpz_is_one(pend_s + ip) ||
                            !ecpp_q_large_enough(sm, N))
                        continue;

                    if (ncands == cands_alloc)
                    {
                        cands_alloc *= 2;
                        cands = flint_realloc(cands, cands_alloc * sizeof(_cand_struct));
                    }
                    c = cands + ncands;
                    fmpz_init_set(c->m, pend_m + ip);
                    fmpz_init_set(c->q, sm);
                    c->score = (double) (bits - fmpz_bits(sm)) - pend_cost[ip];
                    c->disc = pend_disc[ip];
                    c->tested = 0;
                    ncands++;
                    new_since++;
                }
                npend = 0;
                TIMER_STOP(sieve, nsieve);
            }

            /* testing round */
            if ((d == NULL && ncands > 0) || new_since >= batch)
            {
                slong nun = 0, ntest;

                order = flint_realloc(order, ncands * sizeof(_cand_struct *));
                for (j = 0; j < ncands; j++)
                    if (!cands[j].tested && (effort == 2 ||
                            -cands[j].score * GAIN_WEIGHT <= 2.0 * expected_prp))
                        order[nun++] = cands + j;
                qsort(order, nun, sizeof(_cand_struct *), _cand_cmp);

                /* within delta of the best, except at the end of a pass
                   (testing the rest of the pool is cheaper than computing
                   more square roots for the next pass) */
                ntest = nun;
                if (d != NULL && nun > 0)
                {
                    double delta = FLINT_MAX(8.0, expected_prp / GAIN_WEIGHT);
                    for (ntest = 0; ntest < nun; ntest++)
                        if (order[ntest]->score < order[0]->score - delta)
                            break;
                }

                for (j = 0; j < ntest; )
                {
                    _cand_struct * batchc[64];
                    int isp[64];
                    slong nb = 0, l, b;
                    _prp_work_t w;

                    /* the next untested candidates, one per thread */
                    for ( ; j < ntest && nb < nthreads; j++)
                    {
                        _cand_struct * c = order[j];
                        c->tested = 1;
                        for (l = 0; l < nexclude; l++)
                            if (fmpz_equal(c->q, exclude + l))
                                break;
                        if (l == nexclude)
                            batchc[nb++] = c;
                    }

                    if (nb == 0)
                        continue;

                    ntested += nb;
                    w.c = batchc;
                    w.isp = isp;
                    {
                        TIMER_START;
                        if (nb == 1)
                            isp[0] = ecpp_is_probabprime(batchc[0]->q);
                        else
                            flint_parallel_do(_prp_worker, &w, nb, 0, FLINT_PARALLEL_UNIFORM);
                        if (ecpp_verbose)
                        {
                            ecpp_profile.prp += ecpp_wall_time() - _t0;
                            ecpp_profile.nprp += nb;
                        }
                    }

                    /* the first prime in score order */
                    for (b = 0; b < nb; b++)
                    {
                        _cand_struct * c = batchc[b];
                        const ecpp_disc_struct * dd;

                        if (!isp[b])
                            continue;

                        dd = tab + c->disc;
                        fmpz_set(res->n, N);
                        fmpz_set(res->m, c->m);
                        fmpz_set(res->q, c->q);
                        res->D = dd->D;
                        res->nprimes = dd->nprimes;
                        res->radicals = 0;
                        {
                            ulong hh = dd->h >> (dd->nprimes - 1), ll;
                            for (ll = ECPP_RADICAL_MIN_DEG; ll <= ECPP_RADICAL_MAX_DEG; ll++)
                                if (rad[ll] && hh % ll == 0)
                                    res->radicals = 1;
                        }
                        for (l = 0; l < dd->nprimes; l++)
                        {
                            res->pd[l] = ecpp_prime_disc(dd->p[l]);
                            fmpz_set(res->sqrtpd + l, sqrts + dd->p[l]);
                        }
                        result = 1;

                        if (ecpp_verbose >= 2)
                            flint_printf("  bits %wd: D = %wd (h = %d, cost %.1f), gain %wd, tested %wd of %wd\n",
                                bits, dd->D, dd->h, dd->cost, bits - (slong) fmpz_bits(c->q),
                                ntested, ncands);
                        goto cleanup;
                    }
                }

                new_since = 0;
                /* later rounds: smaller batches, except that the batch
                   smoothness test has a large fixed cost per batch */
                batch = FLINT_MAX(8, (slong) (((S == NULL) ? 1.25 : 0.5) * expected_prp));
            }
        }

        if (ecpp_verbose >= 3)
            flint_printf("  pass %wd (K = %wd) failed at %wd bits: %wd candidates, %wd tested\n",
                pass, K, bits, ncands, ntested);

        Kprev = K;
        K = 2 * K;
    }

cleanup:
    for (j = 0; j < ncands; j++)
    {
        fmpz_clear(cands[j].m);
        fmpz_clear(cands[j].q);
    }
    flint_free(cands);
    flint_free(order);
    fmpz_clear(s); fmpz_clear(t); fmpz_clear(v); fmpz_clear(m); fmpz_clear(sm);
    for (k = 0; k < 3; k++)
        fmpz_clear(tr[k]);
    flint_free(Np1res);
    for (ip = 0; ip < pend_alloc; ip++)
    {
        fmpz_clear(pend_m + ip);
        fmpz_clear(pend_s + ip);
    }
    flint_free(pend_m);
    flint_free(pend_s);
    flint_free(pend_disc);
    flint_free(pend_cost);
    /* entries from npd on were never set */
    _fmpz_vec_clear(sqrts, npd);
    ecpp_sqrt_ctx_clear(sq);
    flint_free(good);
    return result;
}
