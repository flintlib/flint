/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_poly.h"
#include "fmpz_mpoly.h"
#include "qqbar.h"
#include "evaluate_mpoly_randtest.h"

/* The answers of the zero test and of the three variations. */
typedef struct
{
    truth_t zero;
    int dre, sre, dim, sim;
    truth_t real;
}
_dispatch_answers_struct;

static void
_dispatch_answers(_dispatch_answers_struct * a, int enclosure,
    const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max,
    const fmpz_mpoly_ctx_t ctx)
{
    if (enclosure)
    {
        a->zero = qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, D, prec_max, ctx);
        a->dre = qqbar_evaluate_fmpz_mpoly_sgn_re_enclosure(&a->sre, f, x, D, prec_max, ctx);
        a->dim = qqbar_evaluate_fmpz_mpoly_sgn_im_enclosure(&a->sim, f, x, D, prec_max, ctx);
        a->real = qqbar_evaluate_fmpz_mpoly_is_real_enclosure(f, x, D, prec_max, ctx);
    }
    else
    {
        a->zero = qqbar_evaluate_fmpz_mpoly_is_zero(f, x, D, prec_max, ctx);
        a->dre = qqbar_evaluate_fmpz_mpoly_sgn_re(&a->sre, f, x, D, prec_max, ctx);
        a->dim = qqbar_evaluate_fmpz_mpoly_sgn_im(&a->sim, f, x, D, prec_max, ctx);
        a->real = qqbar_evaluate_fmpz_mpoly_is_real(f, x, D, prec_max, ctx);
    }
}

static void
_dispatch_answers_print(const char * name, const _dispatch_answers_struct * a)
{
    flint_printf("%s: is_zero %d, sgn_re %d (decided %d), sgn_im %d (decided %d), "
        "is_real %d\n", name, (int) a->zero, a->sre, a->dre, a->sim, a->dim,
        (int) a->real);
}

/* 0 if every decided answer of a agrees with E, 1 otherwise */
static int
_dispatch_answers_wrong(const _dispatch_answers_struct * a, const qqbar_t E)
{
    if (a->zero != T_UNKNOWN && a->zero != (qqbar_is_zero(E) ? T_TRUE : T_FALSE))
        return 1;
    if (a->dre && a->sre != qqbar_sgn_re(E))
        return 1;
    if (a->dim && a->sim != qqbar_sgn_im(E))
        return 1;
    if (a->real != T_UNKNOWN && a->real != (qqbar_is_real(E) ? T_TRUE : T_FALSE))
        return 1;
    return (!a->dre && a->sre != 0) || (!a->dim && a->sim != 0);
}

static int
_dispatch_answers_decided(const _dispatch_answers_struct * a)
{
    return a->zero != T_UNKNOWN && a->dre && a->dim && a->real != T_UNKNOWN;
}

/* 1 if every answer decided in b is decided in a */
static int
_dispatch_answers_implies(const _dispatch_answers_struct * a,
    const _dispatch_answers_struct * b)
{
    return (b->zero == T_UNKNOWN || a->zero != T_UNKNOWN) &&
        (!b->dre || a->dre) && (!b->dim || a->dim) &&
        (b->real == T_UNKNOWN || a->real != T_UNKNOWN);
}

static int
_dispatch_answers_equal(const _dispatch_answers_struct * a,
    const _dispatch_answers_struct * b)
{
    return a->zero == b->zero && a->dre == b->dre && a->sre == b->sre &&
        a->dim == b->dim && a->sim == b->sim && a->real == b->real;
}

/* f vanishes at x when multiplied by the minimal polynomial of an entry,
   a zero the merging does not see */
static void
_fmpz_mpoly_randtest_minpoly_factor(fmpz_mpoly_t f, qqbar_srcptr x, slong n,
    flint_rand_t state, const fmpz_mpoly_ctx_t ctx)
{
    slong k;
    fmpz_mpoly_t m;

    if (n_randint(state, 4) != 0)
        return;

    k = n_randint(state, n);
    fmpz_mpoly_init(m, ctx);
    fmpz_mpoly_set_fmpz_poly(m, QQBAR_POLY(x + k), k, ctx);
    fmpz_mpoly_mul(f, f, m, ctx);
    fmpz_mpoly_clear(m, ctx);
}

static void
_set_str_or_abort(fmpz_mpoly_t f, const char * fstr, const char ** vars,
    const fmpz_mpoly_ctx_t ctx)
{
    if (fmpz_mpoly_set_str_pretty(f, fstr, vars, ctx) != 0)
    {
        flint_printf("FAIL: cannot parse %s\n", fstr);
        flint_abort();
    }
}

/* The zero test by the dispatch and by the enclosures alone. */
static void
_check_fixed_is_zero_dispatch(const char * name, const char * fstr, qqbar_srcptr x,
    slong D, slong prec_max, truth_t dispatch, truth_t enclosure)
{
    const char * vars[] = {"x1", "x2"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    truth_t r, s;

    fmpz_mpoly_ctx_init(ctx, 2, ORD_LEX);
    fmpz_mpoly_init(f, ctx);
    _set_str_or_abort(f, fstr, vars, ctx);

    r = qqbar_evaluate_fmpz_mpoly_is_zero(f, x, D, prec_max, ctx);
    s = qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, D, prec_max, ctx);

    if (r != dispatch || s != enclosure)
    {
        flint_printf("FAIL (%s)\n", name);
        flint_printf("D = %wd, prec_max = %wd: is_zero %d, by enclosures %d\n",
            D, prec_max, (int) r, (int) s);
        flint_printf("expected is_zero %d, by enclosures %d\n",
            (int) dispatch, (int) enclosure);
        flint_abort();
    }

    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
}

static void
_check_fixed_sgn_dispatch(const char * name, const char * fstr,
    qqbar_srcptr x, slong prec_max, truth_t zero, int decided_re, int re,
    int decided_im, int im, truth_t real)
{
    const char * vars[] = {"x1", "x2"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    _dispatch_answers_struct a;

    fmpz_mpoly_ctx_init(ctx, 2, ORD_LEX);
    fmpz_mpoly_init(f, ctx);
    _set_str_or_abort(f, fstr, vars, ctx);

    _dispatch_answers(&a, 0, f, x, 0, prec_max, ctx);

    if (a.zero != zero || a.dre != decided_re || a.sre != re ||
        a.dim != decided_im || a.sim != im || a.real != real)
    {
        flint_printf("FAIL (%s)\n", name);
        flint_printf("f = %s, prec_max = %wd\n", fstr, prec_max);
        _dispatch_answers_print("got", &a);
        flint_printf("expected: is_zero %d, sgn_re %d (decided %d), sgn_im %d "
            "(decided %d), is_real %d\n", (int) zero, re, decided_re, im,
            decided_im, (int) real);
        flint_abort();
    }

    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
}

TEST_FUNCTION_START(qqbar_evaluate_fmpz_mpoly_is_zero, state)
{
    slong iter, num_iter, num_compared, num_gate;

    num_iter = 200 * flint_test_multiplier();
    num_compared = 0;
    num_gate = 0;

    for (iter = 0; iter < num_iter; iter++)
    {
        slong i, n, prec_max;
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t f, h;
        fmpz_t k;
        qqbar_ptr x;
        qqbar_t E;
        _dispatch_answers_struct a, b, c;
        int fail, gate, scaled;

        n = 1 + n_randint(state, 4);
        fmpz_mpoly_ctx_init(ctx, n, ORD_LEX);

        fmpz_mpoly_init(f, ctx);
        fmpz_mpoly_init(h, ctx);
        fmpz_init(k);
        x = _qqbar_vec_init(n);
        qqbar_init(E);

        _qqbar_vec_randtest_pool_sgn(x, n, state);
        fmpz_mpoly_randtest_bound(f, state, 1 + n_randint(state, 6), 6,
            1 + n_randint(state, 3), ctx);
        _fmpz_mpoly_randtest_minpoly_factor(f, x, n, state, ctx);

        switch (n_randint(state, 4))
        {
            case 0: prec_max = 2; break;
            case 1: prec_max = 16; break;
            case 2: prec_max = 100; break;
            default: prec_max = 300;
        }

        fail = 0;
        gate = 0;
        scaled = 0;

        if (qqbar_evaluate_fmpz_mpoly(E, f, x, 100, 2000, ctx))
        {
            /* a positive factor of more than a word keeps the zero test, the
               signs and the reality of E, and puts the merged polynomial,
               unless it is zero, above the height gate of the dispatch,
               where the dispatch is the function by enclosures */
            if (n_randint(state, 4) == 0)
            {
                fmpz_randbits_unsigned(k, state, 66 + n_randint(state, 35));
                fmpz_mpoly_scalar_mul_fmpz(f, f, k, ctx);
                scaled = 1;
                _qqbar_evaluate_fmpz_mpoly_merge(h, f, x, ctx);
                gate = FLINT_ABS(fmpz_mpoly_max_bits(h)) > 64;
            }

            /* the answers of a small cap, decided or not, by the dispatch
               and by the enclosures alone; with a large cap, every answer
               of the dispatch is decided */
            _dispatch_answers(&a, 0, f, x, 0, prec_max, ctx);
            _dispatch_answers(&b, 1, f, x, 0, prec_max, ctx);
            _dispatch_answers(&c, 0, f, x, 0, 1 << 20, ctx);

            num_compared++;
            num_gate += gate;

            if (_dispatch_answers_wrong(&a, E))
                fail = 1;
            else if (_dispatch_answers_wrong(&b, E))
                fail = 2;
            else if (_dispatch_answers_wrong(&c, E))
                fail = 3;
            else if (!_dispatch_answers_decided(&c))
                fail = 4;
            /* the dispatch runs the passes of the enclosures to the same cap,
               and the same maximum, whether or not exactification ran */
            else if (!_dispatch_answers_implies(&a, &b))
                fail = 5;
            else if (gate && !_dispatch_answers_equal(&a, &b))
                fail = 6;
        }

        if (fail)
        {
            flint_printf("FAIL (%d)\n", fail);
            flint_printf("f = "); fmpz_mpoly_print_pretty(f, NULL, ctx); flint_printf("\n\n");
            for (i = 0; i < n; i++)
            {
                flint_printf("x%wd = ", i + 1); qqbar_print(x + i); flint_printf("\n\n");
            }
            if (scaled)
            {
                /* f was multiplied by the factor after E was computed */
                flint_printf("factor = "); fmpz_print(k); flint_printf("\n\n");
                flint_printf("E (value of f before the factor) = ");
            }
            else
            {
                flint_printf("E = ");
            }
            qqbar_print(E); flint_printf("\n\n");
            flint_printf("prec_max = %wd, above the height gate %d\n", prec_max, gate);
            _dispatch_answers_print("dispatch", &a);
            _dispatch_answers_print("enclosures", &b);
            _dispatch_answers_print("dispatch, prec_max = 2^20", &c);
            flint_abort();
        }

        fmpz_mpoly_clear(f, ctx);
        fmpz_mpoly_clear(h, ctx);
        fmpz_mpoly_ctx_clear(ctx);
        fmpz_clear(k);
        _qqbar_vec_clear(x, n);
        qqbar_clear(E);
    }

    /* the answers are compared only when exactification computes E: a
       generator whose values it rarely reaches would check almost nothing */
    if (2 * num_compared < num_iter)
        TEST_FUNCTION_FAIL("compared %wd iterations of %wd, expected at least 1/2\n",
            num_compared, num_iter);

    /* a generator that never passes the height gate would leave the
       equality with the enclosures unchecked */
    /* the gate is tried in one iteration of four: a short loop may
       legitimately pass it never */
    if (num_iter >= 40 && num_gate == 0)
        TEST_FUNCTION_FAIL("no iteration above the height gate\n");

    /* x1 = sqrt 2, x2 = sqrt 3 */
    {
        qqbar_ptr x = _qqbar_vec_init(2);

        qqbar_set_ui(x + 0, 2);
        qqbar_sqrt(x + 0, x + 0);
        qqbar_set_ui(x + 1, 3);
        qqbar_sqrt(x + 1, x + 1);

        /* the passes up to the cap do not reach the bound; exactification at
           the limit of the bound succeeds (with D = 0, the maximum over the
           assignments proves the zero at a cap of 100 bits, not at 64) */
        _check_fixed_is_zero_dispatch("exact, D = 12", "(x1^2 + x2^2 - 5)^20",
            x, 12, 100, T_TRUE, T_UNKNOWN);
        _check_fixed_is_zero_dispatch("exact, D = 0", "(x1^2 + x2^2 - 5)^20",
            x, 0, 64, T_TRUE, T_UNKNOWN);

        /* coefficients of more than a word: the enclosures alone */
        _check_fixed_is_zero_dispatch("height, prec_max = 100",
            "36893488147419103233*(x1^2 + x2^2 - 5)^20", x, 12, 100,
            T_UNKNOWN, T_UNKNOWN);
        _check_fixed_is_zero_dispatch("height, prec_max = 2^20",
            "36893488147419103233*(x1^2 + x2^2 - 5)^20", x, 12, 1 << 20,
            T_TRUE, T_TRUE);

        _qqbar_vec_clear(x, 2);
    }

    /* x1 = 2^(1/12), x2 = 2^(1/6): exactification fails at the limit of the
       bound, and the enclosures resume up to the cap */
    {
        qqbar_ptr x = _qqbar_vec_init(2);

        qqbar_set_ui(x + 0, 2);
        qqbar_root_ui(x + 0, x + 0, 12);
        qqbar_set_ui(x + 1, 2);
        qqbar_root_ui(x + 1, x + 1, 6);

        _check_fixed_is_zero_dispatch("resume, prec_max = 100", "(x1^2 - x2)^20", x,
            12, 100, T_UNKNOWN, T_UNKNOWN);
        _check_fixed_is_zero_dispatch("resume, prec_max = 2^20", "(x1^2 - x2)^20", x,
            12, 1 << 20, T_TRUE, T_TRUE);

        _qqbar_vec_clear(x, 2);
    }

    /* x1 = i, x2 = sqrt 2 */
    {
        qqbar_ptr x = _qqbar_vec_init(2);

        qqbar_i(x + 0);
        qqbar_set_ui(x + 1, 2);
        qqbar_sqrt(x + 1, x + 1);

        _check_fixed_sgn_dispatch("i - sqrt 2", "x1 - x2", x, 1000,
            T_FALSE, 1, -1, 1, 1, T_FALSE);
        _check_fixed_sgn_dispatch("i^2 + 1", "x1^2 + 1", x, 1000,
            T_TRUE, 1, 0, 1, 0, T_TRUE);
        _check_fixed_sgn_dispatch("i sqrt 2", "x1*x2", x, 1000,
            T_FALSE, 1, 0, 1, 1, T_FALSE);
        _check_fixed_sgn_dispatch("sqrt 2^2 - 3", "x2^2 - 3", x, 1000,
            T_FALSE, 1, -1, 1, 0, T_TRUE);
        _check_fixed_sgn_dispatch("constant", "5", x, 2,
            T_FALSE, 1, 1, 1, 0, T_TRUE);

        /* 10^15 sqrt 2 - 1414213562373095 = 0.0488...: undecided by the
           balls at 10 bits, decided by exactification */
        _check_fixed_sgn_dispatch("10^15 sqrt 2 - 1414213562373095, prec_max = 10",
            "1000000000000000*x2 - 1414213562373095", x, 10,
            T_FALSE, 1, 1, 1, 0, T_TRUE);
        _check_fixed_sgn_dispatch("10^15 sqrt 2 - 1414213562373095, prec_max = 1000",
            "1000000000000000*x2 - 1414213562373095", x, 1000,
            T_FALSE, 1, 1, 1, 0, T_TRUE);
        /* the same times i: conj(i) = -i merges the real part to 0, and
           exactification succeeds within the degree 4 of the product
           i sqrt 2 */
        _check_fixed_sgn_dispatch("i (10^15 sqrt 2 - 1414213562373095), prec_max = 10",
            "x1*(1000000000000000*x2 - 1414213562373095)", x, 10,
            T_FALSE, 1, 0, 1, 1, T_FALSE);
        _check_fixed_sgn_dispatch("i (10^15 sqrt 2 - 1414213562373095), prec_max = 1000",
            "x1*(1000000000000000*x2 - 1414213562373095)", x, 1000,
            T_FALSE, 1, 0, 1, 1, T_FALSE);

        _qqbar_vec_clear(x, 2);
    }

    /* x1 = i, x2 = 2^(1/4) */
    {
        qqbar_ptr x = _qqbar_vec_init(2);

        qqbar_i(x + 0);
        qqbar_set_ui(x + 1, 2);
        qqbar_root_ui(x + 1, x + 1, 4);

        /* i (10^15 2^(1/4) - 1189207115002721) = 0.0667... i: conj(i) = -i
           merges the real part to 0, the balls at 10 bits contain 0 and
           exactification fails at each of its limits, below the degree 8
           of the product i 2^(1/4) */
        _check_fixed_sgn_dispatch("i (10^15 2^(1/4) - 1189207115002721), prec_max = 10",
            "x1*(1000000000000000*x2 - 1189207115002721)", x, 10,
            T_UNKNOWN, 1, 0, 0, 0, T_UNKNOWN);
        _check_fixed_sgn_dispatch("i (10^15 2^(1/4) - 1189207115002721), prec_max = 1000",
            "x1*(1000000000000000*x2 - 1189207115002721)", x, 1000,
            T_FALSE, 1, 0, 1, 1, T_FALSE);

        _qqbar_vec_clear(x, 2);
    }

    /* no variable: a constant is real */
    {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t f;
        _dispatch_answers_struct a;

        fmpz_mpoly_ctx_init(ctx, 0, ORD_LEX);
        fmpz_mpoly_init(f, ctx);
        fmpz_mpoly_set_si(f, -7, ctx);

        _dispatch_answers(&a, 0, f, NULL, 0, 2, ctx);

        if (a.zero != T_FALSE || !a.dre || !a.dim || a.sre != -1 ||
            a.sim != 0 || a.real != T_TRUE)
        {
            flint_printf("FAIL (no variable)\n");
            _dispatch_answers_print("got", &a);
            flint_abort();
        }

        fmpz_mpoly_clear(f, ctx);
        fmpz_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
