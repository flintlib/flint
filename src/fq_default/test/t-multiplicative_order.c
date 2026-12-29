/*
    Copyright (C) 2026 Jay Christie

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_factor.h"
#include "fq_default.h"

TEST_FUNCTION_START(fq_default_multiplicative_order, state)
{
    slong iter;

    /* small fields, by brute force, with every representation */
    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        fq_default_ctx_t ctx;
        fq_default_t x, y;
        fmpz_t p, q1, ord;
        ulong n;
        slong d;
        int type, res;

        fmpz_init(p);
        fmpz_init(q1);
        fmpz_init(ord);

        d = 1 + n_randint(state, 3);
        type = 1 + n_randint(state, d == 1 ? 5 : 3);
        fmpz_set_ui(p, n_randprime(state, 2 + n_randint(state, 3), 1));

        fq_default_ctx_init_type(ctx, p, d, "a", type);
        FLINT_TEST(fq_default_ctx_type(ctx) == type);

        fq_default_init(x, ctx);
        fq_default_init(y, ctx);

        fq_default_ctx_order(q1, ctx);
        fmpz_sub_ui(q1, q1, 1);

        /* the previous value must not matter */
        fmpz_randtest(ord, state, 100);

        fq_default_zero(x, ctx);
        FLINT_TEST(fq_default_multiplicative_order(ord, x, ctx) == 0);
        FLINT_TEST(fmpz_is_zero(ord));
        FLINT_TEST(fq_default_multiplicative_order(NULL, x, ctx) == 0);
        FLINT_TEST(!fq_default_is_primitive(x, ctx));

        fq_default_rand_not_zero(x, state, ctx);
        fq_default_set(y, x, ctx);
        for (n = 1; !fq_default_is_one(y, ctx); n++)
            fq_default_mul(y, y, x, ctx);

        res = fmpz_equal_ui(q1, n) ? 1 : -1;

        FLINT_TEST(fq_default_multiplicative_order(ord, x, ctx) == res);
        FLINT_TEST(fmpz_equal_ui(ord, n));
        FLINT_TEST(fq_default_multiplicative_order(NULL, x, ctx) == res);
        FLINT_TEST(fq_default_is_primitive(x, ctx) == (res == 1));

        fq_default_clear(x, ctx);
        fq_default_clear(y, ctx);
        fq_default_ctx_clear(ctx);
        fmpz_clear(p);
        fmpz_clear(q1);
        fmpz_clear(ord);
    }

    /* larger prime fields: x^ord = 1, but x^(ord/r) != 1 for primes r */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        fq_default_ctx_t ctx;
        fq_default_t x, y;
        fmpz_factor_t fac;
        fmpz_t p, q1, ord, e;
        slong i;
        int res;

        fmpz_init(p);
        fmpz_init(q1);
        fmpz_init(ord);
        fmpz_init(e);
        fmpz_factor_init(fac);

        fmpz_randprime(p, state, 2 + n_randint(state, 90), 0);
        fq_default_ctx_init(ctx, p, 1, "a");
        fq_default_init(x, ctx);
        fq_default_init(y, ctx);

        fmpz_sub_ui(q1, p, 1);
        fmpz_factor(fac, q1);

        /* a power often has a smaller order */
        fq_default_rand_not_zero(x, state, ctx);
        i = n_randint(state, fac->num + 1);
        if (i < fac->num)
            fq_default_pow(x, x, fac->p + i, ctx);

        res = fq_default_multiplicative_order(ord, x, ctx);

        FLINT_TEST(res == (fmpz_equal(ord, q1) ? 1 : -1));
        FLINT_TEST(fmpz_sgn(ord) > 0 && fmpz_divisible(q1, ord));

        fq_default_pow(y, x, ord, ctx);
        FLINT_TEST(fq_default_is_one(y, ctx));

        for (i = 0; i < fac->num; i++)
        {
            if (fmpz_divisible(ord, fac->p + i))
            {
                fmpz_divexact(e, ord, fac->p + i);
                fq_default_pow(y, x, e, ctx);
                FLINT_TEST(!fq_default_is_one(y, ctx));
            }
        }

        fq_default_clear(x, ctx);
        fq_default_clear(y, ctx);
        fq_default_ctx_clear(ctx);
        fmpz_factor_clear(fac);
        fmpz_clear(p);
        fmpz_clear(q1);
        fmpz_clear(ord);
        fmpz_clear(e);
    }

    TEST_FUNCTION_END(state);
}
