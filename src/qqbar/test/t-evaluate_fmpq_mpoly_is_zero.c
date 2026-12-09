/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq_mpoly.h"
#include "qqbar.h"
#include "evaluate_mpoly_randtest.h"

/* The answers of the zero test and of the three variations. */
typedef struct
{
    truth_t zero;
    int dre, sre, dim, sim;
    truth_t real;
}
_fmpq_dispatch_answers_struct;

static void
_fmpq_dispatch_answers(_fmpq_dispatch_answers_struct * a, int enclosure,
    const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max,
    const fmpq_mpoly_ctx_t ctx)
{
    if (enclosure)
    {
        a->zero = qqbar_evaluate_fmpq_mpoly_is_zero_enclosure(f, x, D, prec_max, ctx);
        a->dre = qqbar_evaluate_fmpq_mpoly_sgn_re_enclosure(&a->sre, f, x, D, prec_max, ctx);
        a->dim = qqbar_evaluate_fmpq_mpoly_sgn_im_enclosure(&a->sim, f, x, D, prec_max, ctx);
        a->real = qqbar_evaluate_fmpq_mpoly_is_real_enclosure(f, x, D, prec_max, ctx);
    }
    else
    {
        a->zero = qqbar_evaluate_fmpq_mpoly_is_zero(f, x, D, prec_max, ctx);
        a->dre = qqbar_evaluate_fmpq_mpoly_sgn_re(&a->sre, f, x, D, prec_max, ctx);
        a->dim = qqbar_evaluate_fmpq_mpoly_sgn_im(&a->sim, f, x, D, prec_max, ctx);
        a->real = qqbar_evaluate_fmpq_mpoly_is_real(f, x, D, prec_max, ctx);
    }
}

static void
_fmpq_dispatch_answers_print(const char * name,
    const _fmpq_dispatch_answers_struct * a)
{
    flint_printf("%s: is_zero %d, sgn_re %d (decided %d), sgn_im %d (decided %d), "
        "is_real %d\n", name, (int) a->zero, a->sre, a->dre, a->sim, a->dim,
        (int) a->real);
}

/* 0 if every decided answer of a agrees with E, 1 otherwise */
static int
_fmpq_dispatch_answers_wrong(const _fmpq_dispatch_answers_struct * a,
    const qqbar_t E)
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

static void
_fmpq_dispatch_check_fixed(const char * name, const char * fstr,
    qqbar_srcptr x, slong prec_max, truth_t zero, int re, int im,
    truth_t real)
{
    const char * vars[] = {"x1", "x2"};
    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_t f;
    _fmpq_dispatch_answers_struct a;

    fmpq_mpoly_ctx_init(ctx, 2, ORD_LEX);
    fmpq_mpoly_init(f, ctx);

    if (fmpq_mpoly_set_str_pretty(f, fstr, vars, ctx) != 0)
    {
        flint_printf("FAIL: cannot parse %s\n", fstr);
        flint_abort();
    }

    _fmpq_dispatch_answers(&a, 0, f, x, 0, prec_max, ctx);

    if (a.zero != zero || !a.dre || a.sre != re || !a.dim || a.sim != im ||
        a.real != real)
    {
        flint_printf("FAIL (%s)\n", name);
        flint_printf("f = %s, prec_max = %wd\n", fstr, prec_max);
        _fmpq_dispatch_answers_print("got", &a);
        flint_printf("expected: is_zero %d, sgn_re %d, sgn_im %d, is_real %d, "
            "all decided\n", (int) zero, re, im, (int) real);
        flint_abort();
    }

    fmpq_mpoly_clear(f, ctx);
    fmpq_mpoly_ctx_clear(ctx);
}

TEST_FUNCTION_START(qqbar_evaluate_fmpq_mpoly_is_zero, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong i, n, prec_max;
        fmpq_mpoly_ctx_t ctx;
        fmpq_mpoly_t f;
        qqbar_ptr x;
        qqbar_t E, c;
        _fmpq_dispatch_answers_struct a, b, d;
        int fail, have_E;

        n = 1 + n_randint(state, 4);
        fmpq_mpoly_ctx_init(ctx, n, ORD_LEX);

        fmpq_mpoly_init(f, ctx);
        x = _qqbar_vec_init(n);
        qqbar_init(E);
        qqbar_init(c);

        _qqbar_vec_randtest_pool_sgn(x, n, state);
        if (n_randint(state, 10) == 0)
            fmpq_mpoly_zero(f, ctx);
        else
            fmpq_mpoly_randtest_bound(f, state, 1 + n_randint(state, 6), 6,
                1 + n_randint(state, 3), ctx);

        prec_max = n_randint(state, 2) ? 16 : 300;

        /* E = content * value of zpoly */
        if (fmpq_mpoly_is_zero(f, ctx))
        {
            qqbar_zero(E);
            have_E = 1;
        }
        else
        {
            have_E = qqbar_evaluate_fmpz_mpoly(E, f->zpoly, x, 100, 2000,
                ctx->zctx);
            qqbar_set_fmpq(c, f->content);
            qqbar_mul(E, E, c);
        }

        fail = 0;

        if (have_E)
        {
            _fmpq_dispatch_answers(&a, 0, f, x, 0, prec_max, ctx);
            _fmpq_dispatch_answers(&b, 1, f, x, 0, prec_max, ctx);
            _fmpq_dispatch_answers(&d, 0, f, x, 0, 1 << 20, ctx);

            if (_fmpq_dispatch_answers_wrong(&a, E))
                fail = 1;
            else if (_fmpq_dispatch_answers_wrong(&b, E))
                fail = 2;
            else if (_fmpq_dispatch_answers_wrong(&d, E))
                fail = 3;
            else if (d.zero == T_UNKNOWN || !d.dre || !d.dim ||
                d.real == T_UNKNOWN)
                fail = 4;
        }

        if (fail)
        {
            flint_printf("FAIL (%d)\n", fail);
            flint_printf("f = "); fmpq_mpoly_print_pretty(f, NULL, ctx); flint_printf("\n\n");
            for (i = 0; i < n; i++)
            {
                flint_printf("x%wd = ", i + 1); qqbar_print(x + i); flint_printf("\n\n");
            }
            flint_printf("E = "); qqbar_print(E); flint_printf("\n\n");
            flint_printf("prec_max = %wd\n", prec_max);
            _fmpq_dispatch_answers_print("dispatch", &a);
            _fmpq_dispatch_answers_print("enclosures", &b);
            _fmpq_dispatch_answers_print("dispatch, prec_max = 2^20", &d);
            flint_abort();
        }

        fmpq_mpoly_clear(f, ctx);
        fmpq_mpoly_ctx_clear(ctx);
        _qqbar_vec_clear(x, n);
        qqbar_clear(E);
        qqbar_clear(c);
    }

    /* x1 = i, x2 = sqrt 2 */
    {
        qqbar_ptr x = _qqbar_vec_init(2);

        qqbar_i(x + 0);
        qqbar_set_ui(x + 1, 2);
        qqbar_sqrt(x + 1, x + 1);

        /* a negative content changes the signs */
        _fmpq_dispatch_check_fixed("-(x1 - x2)/3", "-(x1 - x2)/3", x, 1000,
            T_FALSE, 1, -1, T_FALSE);
        _fmpq_dispatch_check_fixed("zero polynomial", "0", x, 2,
            T_TRUE, 0, 0, T_TRUE);

        /* 10^15 sqrt 2 - 1414213562373095 = 0.0488...: undecided by the
           balls at 10 bits, decided by exactification */
        _fmpq_dispatch_check_fixed("-(10^15 sqrt 2 - 1414213562373095)/7",
            "-(1000000000000000*x2 - 1414213562373095)/7", x, 10,
            T_FALSE, -1, 0, T_TRUE);

        _qqbar_vec_clear(x, 2);
    }

    /* x1 = sqrt 2, x2 = sqrt 3: zero found by exactification */
    {
        qqbar_ptr x = _qqbar_vec_init(2);

        qqbar_set_ui(x + 0, 2);
        qqbar_sqrt(x + 0, x + 0);
        qqbar_set_ui(x + 1, 3);
        qqbar_sqrt(x + 1, x + 1);

        _fmpq_dispatch_check_fixed("-(x1^2 + x2^2 - 5)^20/7",
            "-(x1^2 + x2^2 - 5)^20/7", x, 100, T_TRUE, 0, 0, T_TRUE);

        _qqbar_vec_clear(x, 2);
    }

    TEST_FUNCTION_END(state);
}
