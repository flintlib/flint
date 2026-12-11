/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "ulong_extras.h"
#include "fmpz.h"
#include "thread_support.h"
#include "ecpp/impl.h"

#include <time.h>

int ecpp_verbose = 0;
ecpp_profile_struct ecpp_profile;

/* wall time for the verbose output only: POSIX if available, else C11 */
double
ecpp_wall_time(void)
{
#if defined(CLOCK_MONOTONIC)
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
#elif defined(TIME_UTC)
    struct timespec t;
    timespec_get(&t, TIME_UTC);
    return t.tv_sec + 1e-9 * t.tv_nsec;
#else
    return (double) clock() / CLOCKS_PER_SEC;
#endif
}

void
ecpp_set_verbose(int verbose)
{
    ecpp_verbose = verbose;
}

/*
    Down-run: build the chain n = n_0 > n_1 > ... with n_{i+1} | #E_i, all
    probable primes, until n_k fits in a ulong. Up-run: construct the curves and
    points; the steps are independent of each other.
*/

typedef struct
{
    ecpp_down_struct * down;
    ecpp_step_struct * steps;
    int * ok;
    ulong seed;
}
_up_work_t;

static void
_up_worker(slong i, void * arg)
{
    _up_work_t * w = arg;
    flint_rand_t state;

    flint_rand_init(state);
    flint_rand_set_seed(state, w->seed + 1000003 * i, w->seed ^ (i * 7919));
    w->ok[i] = ecpp_up_step(w->steps + i, w->down + i, state);
    flint_rand_clear(state);
}

static int
_ecpp_prove(ecpp_cert_t cert, const fmpz_t n, int want_cert)
{
    ecpp_down_struct * down = NULL;
    fmpz ** excl;
    slong * nexcl;
    slong len = 0, alloc = 0, i, nbacktrack;
    flint_rand_t state;
    fmpz_t N;
    int result = -1;

    if (cert != NULL)
        ecpp_cert_reset(cert);

    if (fmpz_cmp_ui(n, 1) <= 0)
        return 0;

    if (fmpz_abs_fits_ui(n))
        return n_is_prime(fmpz_get_ui(n));

    if (fmpz_is_even(n) || fmpz_divisible_si(n, 3))
        return 0;

    if (!ecpp_is_probabprime(n))
        return 0;

    if (fmpz_size(n) > ECPP_FP_MAX_LIMBS)
        return -1;

    flint_rand_init(state);
    fmpz_init_set(N, n);

    if (ecpp_verbose)
        memset(&ecpp_profile, 0, sizeof(ecpp_profile));

    /*
        Down-run with backtracking: if no candidate is found for N (even
        with a larger discriminant bound), go back one step and choose a
        different prime there. excl[i] holds the q values rejected at step i.
    */
    excl = NULL;
    nexcl = NULL;
    nbacktrack = 0;

    while (!fmpz_abs_fits_ui(N))
    {
        int r = -1;

        if (len == alloc)
        {
            slong old = alloc;
            alloc = FLINT_MAX(16, 2 * alloc);
            down = flint_realloc(down, alloc * sizeof(ecpp_down_struct));
            excl = flint_realloc(excl, alloc * sizeof(fmpz *));
            nexcl = flint_realloc(nexcl, alloc * sizeof(slong));
            for (i = old; i < alloc; i++)
            {
                ecpp_down_init(down + i);
                excl[i] = NULL;
                nexcl[i] = 0;
            }
        }

        {
            double t0 = ecpp_verbose ? ecpp_wall_time() : 0;

            /* quick attempt; if it fails, backtrack first, and make a
               full effort only when backtracking has not helped */
            r = ecpp_down_step(down + len, N, 0, excl[len], nexcl[len], state);
            if (r == -1 && (len == 0 || nbacktrack >= 4))
                r = ecpp_down_step(down + len, N, 1, excl[len], nexcl[len], state);
            if (r == -1 && (len == 0 || nbacktrack >= 8))
                r = ecpp_down_step(down + len, N, 2, excl[len], nexcl[len], state);

            if (ecpp_verbose)
            {
                ecpp_profile.down += ecpp_wall_time() - t0;
                ecpp_profile.nsteps++;
            }
        }

        if (r == 0)
        {
            /* composite: definitive only for the input itself */
            if (ecpp_verbose)
                flint_printf("ecpp: composite found at %wd bits\n", fmpz_bits(N));
            result = (len == 0) ? 0 : -1;
            goto cleanup;
        }

        if (r == -1)
        {
            if (ecpp_verbose)
                flint_printf("ecpp: down-run failed at %wd bits, backtracking\n", fmpz_bits(N));

            if (len == 0 || nbacktrack >= 20)
                goto cleanup;

            nbacktrack++;
            /* forget the exclusions of this level, exclude q at the previous one */
            for (i = 0; i < nexcl[len]; i++)
                fmpz_clear(excl[len] + i);
            nexcl[len] = 0;
            len--;
            excl[len] = flint_realloc(excl[len], (nexcl[len] + 1) * sizeof(fmpz));
            fmpz_init_set(excl[len] + nexcl[len], down[len].q);
            nexcl[len]++;
            fmpz_set(N, down[len].n);
            continue;
        }

        fmpz_set(N, down[len].q);
        len++;
    }

    if (!n_is_prime(fmpz_get_ui(N)))
        goto cleanup;

    {
        ecpp_cert_t tmpc;
        ecpp_cert_struct * c = cert;
        _up_work_t w;
        int * ok;

        if (c == NULL)
        {
            ecpp_cert_init(tmpc);
            c = tmpc;
        }

        for (i = 0; i < len; i++)
            ecpp_cert_push(c);

        ok = flint_malloc(len * sizeof(int));
        w.down = down;
        w.steps = c->steps;
        w.ok = ok;
        w.seed = n_randlimb(state);

        {
            double t0 = ecpp_verbose ? ecpp_wall_time() : 0;
            if (fmpz_bits(n) >= 320)
                flint_parallel_do(_up_worker, &w, len, 0, FLINT_PARALLEL_DYNAMIC);
            else
                for (i = 0; i < len; i++)
                    _up_worker(i, &w);
            if (ecpp_verbose)
            {
                ecpp_profile_struct * P = &ecpp_profile;
                P->up += ecpp_wall_time() - t0;
                flint_printf("ecpp profile: %wd steps; down %.3f s [sqrt %.3f (%wd), cornacchia %.3f (%wd), "
                    "sieve %.3f (%wd), prp %.3f (%wd)]; up %.3f s [tower %.3f, root %.3f, point %.3f]\n",
                    P->nsteps, P->down, P->sqrt, P->nsqrt, P->corn, P->ncorn, P->sieve, P->nsieve,
                    P->prp, P->nprp, P->up, P->tower, P->root, P->point);
                {
                    slong l;
                    flint_printf("  radicals: %wd ok, %wd failed; root time by degree:",
                        P->nradical, P->nradical_fail);
                    for (l = 2; l < 64; l++)
                        if (P->root_cnt[l])
                            flint_printf(" %wd: %.3f (%wd)", l, P->root_deg[l], P->root_cnt[l]);
                    flint_printf("\n");
                }
            }
        }

        result = 1;
        for (i = 0; i < len; i++)
            if (!ok[i])
            {
                if (ecpp_verbose)
                    flint_printf("ecpp: up-run failed at %wd bits, D = %wd\n",
                        fmpz_bits(down[i].n), down[i].D);
                result = -1;
            }

        flint_free(ok);
        if (cert == NULL)
            ecpp_cert_clear(tmpc);
        else if (result != 1)
            ecpp_cert_reset(cert);
    }

cleanup:
    for (i = 0; i < alloc; i++)
    {
        slong k;
        ecpp_down_clear(down + i);
        for (k = 0; k < nexcl[i]; k++)
            fmpz_clear(excl[i] + k);
        flint_free(excl[i]);
    }
    flint_free(down);
    flint_free(excl);
    flint_free(nexcl);
    fmpz_clear(N);
    flint_rand_clear(state);
    (void) want_cert;
    return result;
}

int
ecpp_prove(ecpp_cert_t cert, const fmpz_t n)
{
    return _ecpp_prove(cert, n, 1);
}

int
ecpp_is_prime(const fmpz_t n)
{
    return _ecpp_prove(NULL, n, 0);
}
