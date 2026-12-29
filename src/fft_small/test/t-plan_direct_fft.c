/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "thread_support.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "fft_small.h"

/*
    Plans modulo primes transformed directly, several of them alive at once,
    created and cleared in any order, with products by other plans in between:
    each keeps its tables, whatever becomes of the ones kept by the thread.
*/

#define DIRECT_FFT_SLOTS 4

typedef struct
{
    mul_precomp_struct M[DIRECT_FFT_SLOTS];
    nn_ptr b[DIRECT_FFT_SLOTS];             /* NULL: empty slot */
    nmod_t mod[DIRECT_FFT_SLOTS];
    ulong seed;
}
direct_fft_slots_struct;

static void
direct_fft_check(nn_srcptr z, nn_srcptr a, slong an, nn_srcptr b, slong bn,
                 nmod_t mod, const char * where)
{
    nn_ptr t = _nmod_vec_init(an + bn - 1);

    if (an >= bn)
        _nmod_poly_mul_KS(t, a, an, b, bn, mod);
    else
        _nmod_poly_mul_KS(t, b, bn, a, an, mod);

    if (!_nmod_vec_equal(t, z, an + bn - 1))
        flint_throw(FLINT_TEST_FAIL, "%s: n = %wu, an = %wd, bn = %wd\n",
                    where, mod.n, an, bn);

    _nmod_vec_clear(t);
}

/* one step on slot i: fill it, clear it or multiply with it */
static void
direct_fft_step(direct_fft_slots_struct * S, slong i, int clear, flint_rand_t state)
{
    if (S->b[i] == NULL)
    {
        /* the last one is not transformed directly */
        const ulong primes[4] = { UWORD(998244353), UWORD(1125898195566593),
                                  UWORD(7340033), UWORD(1000000007) };
        slong bn = 100 + n_randint(state, 300);
        slong depth = 10 + n_randint(state, 4);

        nmod_init(&S->mod[i], primes[n_randint(state, 4)]);
        S->b[i] = _nmod_vec_init(400);
        _nmod_vec_zero(S->b[i], 400);
        _nmod_vec_randtest(S->b[i], state, bn, S->mod[i]);

        if (!_mul_precomp_init(S->M + i, S->b[i], 400, 400, depth, 400,
                               400, S->mod[i], get_default_mpn_ctx()))
            flint_throw(FLINT_TEST_FAIL, "no plan: n = %wu\n", S->mod[i].n);

        if (S->M[i].P->use_direct_fft != (S->mod[i].n != UWORD(1000000007)))
            flint_throw(FLINT_TEST_FAIL, "direct: n = %wu\n", S->mod[i].n);
    }
    else if (clear)
    {
        _mul_precomp_clear(S->M + i);
        _nmod_vec_clear(S->b[i]);
        S->b[i] = NULL;
    }
    else
    {
        slong an = 1 + n_randint(state, n_pow2(S->M[i].P->depth) - 400);
        nn_ptr a = _nmod_vec_init(an), z = _nmod_vec_init(2 * an + 399);

        _nmod_vec_randtest(a, state, an, S->mod[i]);

        if (!_nmod_poly_mul_mid_precomp(z, 0, an + 399, a, an, S->M + i,
                                        S->mod[i], get_default_mpn_ctx()))
            flint_throw(FLINT_TEST_FAIL, "declined: an = %wd\n", an);
        direct_fft_check(z, a, an, S->b[i], 400, S->mod[i], "stored");

        /* another product modulo the same prime while M is alive */
        _nmod_poly_mul_mid_default_mpn_ctx(z, 0, 2 * an - 1, a, an, a, an,
                                           S->mod[i]);
        direct_fft_check(z, a, an, a, an, S->mod[i], "product");

        _nmod_vec_clear(a);
        _nmod_vec_clear(z);
    }
}

static void
direct_fft_worker(slong j, void * args)
{
    direct_fft_slots_struct * S = (direct_fft_slots_struct *) args + j;
    flint_rand_t state;
    slong k;

    flint_rand_init(state);
    flint_rand_set_seed(state, S->seed, S->seed + 1);

    for (k = 0; k < 40; k++)
        direct_fft_step(S, n_randint(state, DIRECT_FFT_SLOTS),
                        n_randint(state, 3) == 0, state);

    flint_rand_clear(state);
}

TEST_FUNCTION_START(fft_small_plan_direct_fft, state)
{
    slong iter, i, j, k;

    for (iter = 0; iter < 5 * flint_test_multiplier(); iter++)
    {
        direct_fft_slots_struct S[4];

        for (j = 0; j < 4; j++)
        {
            S[j].seed = n_randtest(state);
            for (i = 0; i < DIRECT_FFT_SLOTS; i++)
                S[j].b[i] = NULL;
        }

        flint_set_num_threads(1 + n_randint(state, 4));
        flint_parallel_do(direct_fft_worker, S, 4, -1, FLINT_PARALLEL_UNIFORM);

        /* the threads that made the plans end; this one uses the plans that
           are left, and clears them */
        flint_set_num_threads(1);
        for (j = 0; j < 4; j++)
            for (i = 0; i < DIRECT_FFT_SLOTS; i++)
                for (k = 0; k < 2 && S[j].b[i] != NULL; k++)
                    direct_fft_step(S + j, i, k, state);
    }

    TEST_FUNCTION_END(state);
}
