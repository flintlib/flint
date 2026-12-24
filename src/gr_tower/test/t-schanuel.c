/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mat.h"
#include "fmpz_factor.h"
#include "fmpz_mpoly_q.h"
#include "test_helpers.h"
#include "gr.h"
#include "gr_tower.h"
#include "gr_tower/impl.h"

/* the flat element a + b * (generator d) */
static void
_schanuel_lin(fmpz_mpoly_q_t x, slong a, slong b, slong d, gr_tower_t T)
{
    gr_tower_flat_struct * F = gr_tower_flat(T);
    fmpz_mpoly_q_t t;

    fmpz_mpoly_q_init(t, F->mctx);
    fmpz_mpoly_q_set_si(x, a, F->mctx);
    if (b != 0)
    {
        fmpz_mpoly_q_gen(t, GR_TOWER_FLAT_VAR_D(F, d), F->mctx);
        fmpz_mpoly_q_mul_si(t, t, b, F->mctx);
        fmpz_mpoly_q_add(x, x, t, F->mctx);
    }
    fmpz_mpoly_q_clear(t, F->mctx);
}

static int
_schanuel_all(gr_tower_t T)
{
    int * mark = flint_calloc(FLINT_MAX(T->num_gens, 1), sizeof(int));
    slong d;
    int res;

    for (d = 0; d < T->num_gens; d++)
        mark[d] = 1;
    _gr_tower_involved_gens_closure(mark, T);
    res = _gr_tower_schanuel_independent(mark, gr_tower_flat(T));
    flint_free(mark);
    return res;
}

/* x (a true relation) must not test nonzero */
static void
_schanuel_check_not_false(const fmpz_mpoly_q_t x0, gr_tower_t T, const char * what)
{
    gr_tower_flat_struct * F = gr_tower_flat(T);
    fmpz_mpoly_q_t x;
    truth_t r;

    fmpz_mpoly_q_init(x, F->mctx);
    fmpz_mpoly_q_set(x, x0, F->mctx);
    r = gr_tower_flat_num_is_zero(x, F);
    if (r == T_FALSE)
    {
        flint_printf("FAIL: %s tested nonzero\n", what);
        gr_tower_print(T);
        flint_abort();
    }
    fmpz_mpoly_q_clear(x, F->mctx);
}

TEST_FUNCTION_START(gr_tower_schanuel, state)
{
    gr_ctx_t QQ;
    slong iter;

    gr_ctx_init_fmpq(QQ);

    /* random sets of pi, exp(a + b sqrt(2)) and log(+/- r): the verdict
       of the criterion against the exact answer (Q-linear independence
       of the exponents, multiplicative independence of the r, which is
       what the criterion decides for these generators) */
    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        gr_tower_t T;
        fmpz_t two;
        fmpq_t r;
        slong num_exp, num_log, j, k, primes[6] = {2, 3, 5, 7, 11, 13};
        slong ab[8][2];
        slong vals[8][6];
        int has_pi, expected, got, expected_a, expected_b;
        fmpz_mat_t M;

        gr_tower_init(T, QQ);
        fmpz_init_set_ui(two, 2);
        fmpq_init(r);

        /* sqrt(2) first (definition order 0) */
        GR_MUST_SUCCEED(gr_tower_adjoin_root_fmpz(T, two, 2, NULL));

        has_pi = n_randint(state, 2);
        if (has_pi)
            GR_MUST_SUCCEED(gr_tower_adjoin_pi(T, NULL));

        num_exp = n_randint(state, 4);
        num_log = n_randint(state, 4);

        for (j = 0; j < num_exp; j++)
        {
            fmpz_mpoly_q_t u;
            do {
                ab[j][0] = (slong) n_randint(state, 7) - 3;
                ab[j][1] = (slong) n_randint(state, 5) - 2;
            } while (ab[j][0] == 0 && ab[j][1] == 0);
            fmpz_mpoly_q_init(u, gr_tower_flat(T)->mctx);
            _schanuel_lin(u, ab[j][0], ab[j][1], 0, T);
            GR_MUST_SUCCEED(gr_tower_adjoin_exp_flat(T, u, gr_tower_flat(T)->mctx, NULL));
            fmpz_mpoly_q_clear(u, gr_tower_flat(T)->mctx);
        }

        for (j = 0; j < num_log; j++)
        {
            fmpz_mpoly_q_t v;
            fmpz_t num, den;

            fmpz_init(num);
            fmpz_init(den);
            do {
                fmpz_one(num);
                fmpz_one(den);
                for (k = 0; k < 6; k++)
                {
                    slong e = (slong) n_randint(state, 5) - 2;
                    if (n_randint(state, 3) != 0)
                        e = 0;
                    vals[j][k] = e;
                    while (e > 0) { fmpz_mul_ui(num, num, primes[k]); e--; }
                    while (e < 0) { fmpz_mul_ui(den, den, primes[k]); e++; }
                }
                if (n_randint(state, 3) == 0)
                    fmpz_neg(num, num);
            } while (fmpz_is_one(num) && fmpz_is_one(den));

            fmpq_set_fmpz_frac(r, num, den);
            fmpz_mpoly_q_init(v, gr_tower_flat(T)->mctx);
            fmpz_mpoly_q_set_fmpq(v, r, gr_tower_flat(T)->mctx);
            GR_MUST_SUCCEED(gr_tower_adjoin_log_flat(T, v, gr_tower_flat(T)->mctx, NULL));
            fmpz_mpoly_q_clear(v, gr_tower_flat(T)->mctx);
            fmpz_clear(num);
            fmpz_clear(den);
        }

        /* (a) */
        fmpz_mat_init(M, FLINT_MAX(num_exp, 1), 2);
        for (j = 0; j < num_exp; j++)
        {
            fmpz_set_si(fmpz_mat_entry(M, j, 0), ab[j][0]);
            fmpz_set_si(fmpz_mat_entry(M, j, 1), ab[j][1]);
        }
        expected_a = (num_exp <= 1) || (fmpz_mat_rank(M) == num_exp);
        fmpz_mat_clear(M);

        /* (b) */
        fmpz_mat_init(M, FLINT_MAX(num_log, 1), 6);
        for (j = 0; j < num_log; j++)
            for (k = 0; k < 6; k++)
                fmpz_set_si(fmpz_mat_entry(M, j, k), vals[j][k]);
        expected_b = (num_log == 0) || (num_log == 1 && !has_pi) || (fmpz_mat_rank(M) == num_log);
        fmpz_mat_clear(M);

        expected = expected_a && expected_b;
        got = _schanuel_all(T);

        if (got != expected)
        {
            flint_printf("FAIL: Schanuel criterion (expected %d, got %d)\n", expected, got);
            gr_tower_print(T);
            flint_abort();
        }

        fmpq_clear(r);
        fmpz_clear(two);
        gr_tower_clear(T);
    }

    /* relations which must not test nonzero */
    {
        gr_tower_t T;
        fmpz_mpoly_q_t x, t;
        fmpz_mpoly_ctx_struct * mctx;

        /* e^2 - exp(2), 2 log 2 - log 4 */
        gr_tower_init(T, QQ);
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpz_mpoly_q_set_si(x, 1, mctx);
        GR_MUST_SUCCEED(gr_tower_adjoin_exp_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_set_si(x, 2, mctx);
        GR_MUST_SUCCEED(gr_tower_adjoin_exp_flat(T, x, mctx, NULL));
        GR_MUST_SUCCEED(gr_tower_adjoin_log_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_set_si(x, 4, mctx);
        GR_MUST_SUCCEED(gr_tower_adjoin_log_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_clear(x, mctx);

        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpz_mpoly_q_init(t, mctx);
        if (_schanuel_all(T))
        {
            flint_printf("FAIL: exp(1), exp(2), log(2), log(4) independent\n");
            flint_abort();
        }
        fmpz_mpoly_q_gen(x, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 0), mctx);
        fmpz_mpoly_q_mul(x, x, x, mctx);
        fmpz_mpoly_q_gen(t, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 1), mctx);
        fmpz_mpoly_q_sub(x, x, t, mctx);
        _schanuel_check_not_false(x, T, "e^2 - exp(2)");
        fmpz_mpoly_q_gen(x, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 2), mctx);
        fmpz_mpoly_q_mul_si(x, x, 2, mctx);
        fmpz_mpoly_q_gen(t, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 3), mctx);
        fmpz_mpoly_q_sub(x, x, t, mctx);
        _schanuel_check_not_false(x, T, "2 log(2) - log(4)");
        fmpz_mpoly_q_clear(x, mctx);
        fmpz_mpoly_q_clear(t, mctx);
        gr_tower_clear(T);
    }

    /* pi with a logarithm of a root of unity: 2 log(i) = pi i */
    {
        gr_tower_t T;
        fmpz_mpoly_q_t x, t;
        fmpz_mpoly_ctx_struct * mctx;

        gr_tower_init(T, QQ);
        GR_MUST_SUCCEED(gr_tower_adjoin_root_of_unity(T, 4, NULL));
        GR_MUST_SUCCEED(gr_tower_adjoin_pi(T, NULL));
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpz_mpoly_q_gen(x, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 0), mctx);
        GR_MUST_SUCCEED(gr_tower_adjoin_log_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_clear(x, mctx);

        if (_schanuel_all(T))
        {
            flint_printf("FAIL: pi, log(i) independent\n");
            flint_abort();
        }

        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpz_mpoly_q_init(t, mctx);
        /* x = 2 log(i) - pi i (generators: i, pi, log(i)) */
        fmpz_mpoly_q_gen(t, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 1), mctx);
        fmpz_mpoly_q_gen(x, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 0), mctx);
        fmpz_mpoly_q_mul(t, t, x, mctx);
        fmpz_mpoly_q_gen(x, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 2), mctx);
        fmpz_mpoly_q_mul_si(x, x, 2, mctx);
        fmpz_mpoly_q_sub(x, x, t, mctx);
        _schanuel_check_not_false(x, T, "2 log(i) - pi i");
        fmpz_mpoly_q_clear(x, mctx);
        fmpz_mpoly_q_clear(t, mctx);
        gr_tower_clear(T);
    }

    /* Machin's formula: 4 atan(1/5) - atan(1/239) - pi/4 = 0 (and
       atan(1/2), atan(1/3) without pi, which are independent, but not
       multiplicatively so modulo torsion: the criterion is sufficient) */
    {
        gr_tower_t T;
        fmpz_mpoly_q_t x, t;
        fmpz_mpoly_ctx_struct * mctx;
        fmpq_t q;
        int ok = 1;

        gr_tower_init(T, QQ);
        fmpq_init(q);
        GR_MUST_SUCCEED(gr_tower_adjoin_pi(T, NULL));
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpq_set_si(q, 1, 5);
        fmpz_mpoly_q_set_fmpq(x, q, mctx);
        ok = ok && (gr_tower_adjoin_atan_flat(T, x, mctx, NULL) == GR_SUCCESS);
        fmpz_mpoly_q_clear(x, mctx);
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpq_set_si(q, 1, 239);
        fmpz_mpoly_q_set_fmpq(x, q, mctx);
        ok = ok && (gr_tower_adjoin_atan_flat(T, x, mctx, NULL) == GR_SUCCESS);
        fmpz_mpoly_q_clear(x, mctx);

        if (ok)
        {
            if (_schanuel_all(T))
            {
                flint_printf("FAIL: pi, atan(1/5), atan(1/239) independent\n");
                flint_abort();
            }

            mctx = gr_tower_flat(T)->mctx;
            fmpz_mpoly_q_init(x, mctx);
            fmpz_mpoly_q_init(t, mctx);
            fmpz_mpoly_q_gen(x, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 1), mctx);
            fmpz_mpoly_q_mul_si(x, x, 16, mctx);
            fmpz_mpoly_q_gen(t, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 2), mctx);
            fmpz_mpoly_q_mul_si(t, t, 4, mctx);
            fmpz_mpoly_q_sub(x, x, t, mctx);
            fmpz_mpoly_q_gen(t, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 0), mctx);
            fmpz_mpoly_q_sub(x, x, t, mctx);
            _schanuel_check_not_false(x, T, "Machin's formula");
            fmpz_mpoly_q_clear(x, mctx);
            fmpz_mpoly_q_clear(t, mctx);
        }
        fmpq_clear(q);
        gr_tower_clear(T);
    }

    /* independent: pi, log(2), log(3), exp(sqrt(2)), and a nonzero
       element far below any working precision */
    {
        gr_tower_t T;
        fmpz_mpoly_q_t x, t;
        fmpz_mpoly_ctx_struct * mctx;
        fmpz_t two;
        fmpq_t q;
        truth_t r;

        gr_tower_init(T, QQ);
        fmpz_init_set_ui(two, 2);
        fmpq_init(q);
        GR_MUST_SUCCEED(gr_tower_adjoin_root_fmpz(T, two, 2, NULL));
        GR_MUST_SUCCEED(gr_tower_adjoin_pi(T, NULL));
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpz_mpoly_q_set_si(x, 2, mctx);
        GR_MUST_SUCCEED(gr_tower_adjoin_log_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_set_si(x, 3, mctx);
        GR_MUST_SUCCEED(gr_tower_adjoin_log_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_clear(x, mctx);
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        _schanuel_lin(x, 0, 1, 0, T);
        GR_MUST_SUCCEED(gr_tower_adjoin_exp_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_clear(x, mctx);
        /* exp(10^-100000) */
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpz_ui_pow_ui(fmpq_denref(q), 10, 100000);
        fmpz_one(fmpq_numref(q));
        fmpz_mpoly_q_set_fmpq(x, q, mctx);
        GR_MUST_SUCCEED(gr_tower_adjoin_exp_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_clear(x, mctx);

        if (!_schanuel_all(T))
        {
            flint_printf("FAIL: pi, log(2), log(3), exp(sqrt(2)), exp(10^-100000) not proven independent\n");
            gr_tower_print(T);
            flint_abort();
        }

        /* x = (exp(10^-100000) - 1) pi log(2) - (exp(10^-100000) - 1)^2 log(3) exp(sqrt(2)) */
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpz_mpoly_q_init(t, mctx);
        fmpz_mpoly_q_gen(x, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 5), mctx);
        fmpz_mpoly_q_sub_si(x, x, 1, mctx);
        fmpz_mpoly_q_mul(t, x, x, mctx);
        {
            fmpz_mpoly_q_t g;
            fmpz_mpoly_q_init(g, mctx);
            fmpz_mpoly_q_gen(g, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 1), mctx);
            fmpz_mpoly_q_mul(x, x, g, mctx);
            fmpz_mpoly_q_gen(g, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 2), mctx);
            fmpz_mpoly_q_mul(x, x, g, mctx);
            fmpz_mpoly_q_gen(g, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 3), mctx);
            fmpz_mpoly_q_mul(t, t, g, mctx);
            fmpz_mpoly_q_gen(g, GR_TOWER_FLAT_VAR_D(gr_tower_flat(T), 4), mctx);
            fmpz_mpoly_q_mul(t, t, g, mctx);
            fmpz_mpoly_q_clear(g, mctx);
        }
        fmpz_mpoly_q_sub(x, x, t, mctx);
        r = gr_tower_flat_num_is_zero(x, gr_tower_flat(T));
        if (r != T_FALSE)
        {
            flint_printf("FAIL: tiny nonzero element (%d)\n", (int) r);
            flint_abort();
        }
        fmpz_mpoly_q_clear(x, mctx);
        fmpz_mpoly_q_clear(t, mctx);
        fmpq_clear(q);
        fmpz_clear(two);
        gr_tower_clear(T);
    }

    /* pi and the logarithm of a large semiprime: not factored, so not
       proven independent (rather than a slow factorization) */
    {
        gr_tower_t T;
        fmpz_mpoly_q_t x;
        fmpz_mpoly_ctx_struct * mctx;
        fmpz_t a, b;

        gr_tower_init(T, QQ);
        fmpz_init(a);
        fmpz_init(b);
        fmpz_one(a);
        fmpz_mul_2exp(a, a, 120);
        fmpz_nextprime(a, a, 1);
        fmpz_one(b);
        fmpz_mul_2exp(b, b, 121);
        fmpz_nextprime(b, b, 1);
        fmpz_mul(a, a, b);
        GR_MUST_SUCCEED(gr_tower_adjoin_pi(T, NULL));
        mctx = gr_tower_flat(T)->mctx;
        fmpz_mpoly_q_init(x, mctx);
        fmpz_mpoly_q_set_fmpz(x, a, mctx);
        GR_MUST_SUCCEED(gr_tower_adjoin_log_flat(T, x, mctx, NULL));
        fmpz_mpoly_q_clear(x, mctx);
        if (_schanuel_all(T))
        {
            flint_printf("FAIL: log of an unfactored semiprime\n");
            flint_abort();
        }
        fmpz_clear(a);
        fmpz_clear(b);
        gr_tower_clear(T);
    }

    gr_ctx_clear(QQ);

    TEST_FUNCTION_END(state);
}
