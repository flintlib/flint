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

TEST_FUNCTION_START(ecpp_sqrt, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        fmpz_t N, x, r, t;
        ecpp_sqrt_ctx_t ctx;
        slong k;

        fmpz_init(N);
        fmpz_init(x);
        fmpz_init(r);
        fmpz_init(t);

        /* primes N = 1 + c 2^e with varying e: the cost must not grow
           like e^2 (plain Tonelli-Shanks) for large e */
        if (iter % 4 == 3)
        {
            /* a prime just below 2^(2 FLINT_BITS) */
            fmpz_one(N);
            fmpz_mul_2exp(N, N, 2 * FLINT_BITS);
            fmpz_sub_ui(N, N, 1 + n_randint(state, 5000));
            fmpz_nextprime(N, N, 0);
            if (fmpz_bits(N) > 2 * FLINT_BITS)
            {
                fmpz_one(N);
                fmpz_mul_2exp(N, N, 2 * FLINT_BITS);
                /* the largest prime below 2^(2 FLINT_BITS) */
                fmpz_sub_ui(N, N, (FLINT_BITS == 64) ? 159 : 59);
            }
        }
        else
        do {
            fmpz_randtest_unsigned(N, state, 2 + n_randint(state, 200));
            fmpz_mul_2exp(N, N, n_randint(state, (iter % 8 == 0) ? 400 : 40));
            fmpz_add_ui(N, N, 1);
        } while (fmpz_cmp_ui(N, 3) <= 0 || !fmpz_is_probabprime(N));

        if (!ecpp_sqrt_ctx_init(ctx, N))
            TEST_FUNCTION_FAIL("init failed for N = %{fmpz}\n", N);

        for (k = 0; k < 5; k++)
        {
            fmpz_randm(x, state, N);
            fmpz_mul(x, x, x);
            fmpz_mod(x, x, N);
            if (ecpp_sqrt_fmpz(r, x, ctx) != 1)
                TEST_FUNCTION_FAIL("N = %{fmpz}, x = %{fmpz}\n", N, x);
            fmpz_mul(t, r, r);
            fmpz_sub(t, t, x);
            if (!fmpz_divisible(t, N))
                TEST_FUNCTION_FAIL("wrong root, N = %{fmpz}, x = %{fmpz}\n", N, x);

            /* nonresidues are rejected */
            fmpz_randm(x, state, N);
            if (fmpz_jacobi(x, N) == -1 && ecpp_sqrt_fmpz(r, x, ctx) != 0)
                TEST_FUNCTION_FAIL("nonresidue accepted, N = %{fmpz}\n", N);

            /* small x */
            {
                slong xs = (slong) n_randint(state, 2001) - 1000;
                int j;
                fmpz_set_si(x, xs);
                j = fmpz_jacobi(x, N);
                if (j != -1)
                {
                    if (ecpp_sqrt_si(r, xs, ctx) != 1)
                        TEST_FUNCTION_FAIL("N = %{fmpz}, x = %wd\n", N, xs);
                    fmpz_mul(t, r, r);
                    fmpz_sub(t, t, x);
                    if (!fmpz_divisible(t, N))
                        TEST_FUNCTION_FAIL("wrong root, N = %{fmpz}, x = %wd\n", N, xs);
                }
                else if (ecpp_sqrt_si(r, xs, ctx) != 0)
                    TEST_FUNCTION_FAIL("nonresidue accepted, N = %{fmpz}, x = %wd\n", N, xs);
            }
        }

        ecpp_sqrt_ctx_clear(ctx);

        /* composite N: a root that is returned must be correct */
        do {
            fmpz_randtest_unsigned(N, state, 2 + n_randint(state, 70));
            fmpz_randtest_unsigned(t, state, 2 + n_randint(state, 70));
            fmpz_mul(N, N, t);
        } while (fmpz_cmp_ui(N, 3) <= 0 || fmpz_is_even(N));

        if (ecpp_sqrt_ctx_init(ctx, N))
        {
            for (k = 0; k < 5; k++)
            {
                slong xs = (slong) n_randint(state, 2001) - 1000;
                fmpz_randm(x, state, N);
                fmpz_mul(x, x, x);
                if (ecpp_sqrt_fmpz(r, x, ctx) == 1)
                {
                    fmpz_mul(t, r, r);
                    fmpz_sub(t, t, x);
                    if (!fmpz_divisible(t, N))
                        TEST_FUNCTION_FAIL("wrong root, composite N = %{fmpz}\n", N);
                }
                if (ecpp_sqrt_si(r, xs, ctx) == 1)
                {
                    fmpz_mul(t, r, r);
                    fmpz_sub_si(t, t, xs);
                    if (!fmpz_divisible(t, N))
                        TEST_FUNCTION_FAIL("wrong root, composite N = %{fmpz}\n", N);
                }
            }
            ecpp_sqrt_ctx_clear(ctx);
        }
        else
            ecpp_sqrt_ctx_clear(ctx);

        fmpz_clear(N);
        fmpz_clear(x);
        fmpz_clear(r);
        fmpz_clear(t);
    }

    TEST_FUNCTION_END(state);
}
