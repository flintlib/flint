/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "ecpp/impl.h"

TEST_FUNCTION_START(ecpp_cornacchia, state)
{
    slong iter;

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        fmpz_t N, t, v, t2, v2, s, x;
        ecpp_sqrt_ctx_t ctx;
        slong D;

        fmpz_init(N); fmpz_init(t); fmpz_init(v); fmpz_init(t2);
        fmpz_init(v2); fmpz_init(s); fmpz_init(x);

        /* N = (t^2 + |D| v^2) / 4 prime */
        while (1)
        {
            D = -(slong) (3 + n_randint(state, 5000));
            if (((-D) & 3) == 1 || ((-D) & 3) == 2)
                continue;
            fmpz_randtest_unsigned(t, state, 1 + n_randint(state, 150));
            fmpz_randtest_unsigned(v, state, 1 + n_randint(state, 150));
            fmpz_mul(N, v, v);
            fmpz_mul_ui(N, N, -D);
            fmpz_addmul(N, t, t);
            if (fmpz_fdiv_ui(N, 4) != 0)
                continue;
            fmpz_fdiv_q_2exp(N, N, 2);
            /* (a probable prime: proving primality cost the most) */
            if (fmpz_cmp_ui(N, (ulong) (-D)) > 0 && fmpz_is_probabprime(N))
                break;
        }

        ecpp_sqrt_ctx_init(ctx, N);
        if (ecpp_sqrt_si(s, D, ctx) != 1)
            TEST_FUNCTION_FAIL("sqrt failed: N = %{fmpz}, D = %wd\n", N, D);

        if (!ecpp_solve_norm_equation(t2, v2, N, D, s))
            TEST_FUNCTION_FAIL("no solution: N = %{fmpz}, D = %wd\n", N, D);

        fmpz_mul(x, v2, v2);
        fmpz_mul_ui(x, x, -D);
        fmpz_addmul(x, t2, t2);
        fmpz_fdiv_q_2exp(x, x, 2);
        if (!fmpz_equal(x, N))
            TEST_FUNCTION_FAIL("wrong solution: N = %{fmpz}, D = %wd\n", N, D);

        ecpp_sqrt_ctx_clear(ctx);
        fmpz_clear(N); fmpz_clear(t); fmpz_clear(v); fmpz_clear(t2);
        fmpz_clear(v2); fmpz_clear(s); fmpz_clear(x);
    }

    TEST_FUNCTION_END(state);
}
