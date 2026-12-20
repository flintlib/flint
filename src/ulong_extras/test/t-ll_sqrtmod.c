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

TEST_FUNCTION_START(n_ll_sqrtmod, state)
{
    slong iter;
    fmpz_t n, a, r, t;

    fmpz_init(n);
    fmpz_init(a);
    fmpz_init(r);
    fmpz_init(t);

    for (iter = 0; iter < 10000 * flint_test_multiplier(); iter++)
    {
        ulong n1, n0, a1, a0, rr[2];
        int res, j, prime;

        /* odd n of two limbs: primes (with 2^s || n - 1 for varying s,
           and just below B^2) and composites */
        do {
            switch (n_randint(state, 4))
            {
                case 0:
                    fmpz_randtest_unsigned(n, state, 2 * FLINT_BITS);
                    fmpz_nextprime(n, n, 0);
                    break;
                case 1:
                    /* n = 1 + c 2^e */
                    fmpz_randtest_unsigned(n, state, 1 + n_randint(state, FLINT_BITS));
                    fmpz_mul_2exp(n, n, n_randint(state, 2 * FLINT_BITS));
                    fmpz_add_ui(n, n, 1);
                    break;
                case 2:
                    fmpz_one(n);
                    fmpz_mul_2exp(n, n, 2 * FLINT_BITS);
                    fmpz_sub_ui(n, n, 1 + n_randint(state, 5000));
                    if (n_randint(state, 2))
                        fmpz_nextprime(n, n, 0);
                    break;
                default:
                    fmpz_randtest_unsigned(n, state, 2 * FLINT_BITS);
            }
        } while (fmpz_size(n) != 2 || fmpz_is_even(n));

        fmpz_get_uiui(&n1, &n0, n);
        prime = fmpz_is_probabprime(n);

        fmpz_randm(a, state, n);
        if (n_randint(state, 2))
        {
            fmpz_mul(a, a, a);
            fmpz_mod(a, a, n);
        }
        fmpz_get_uiui(&a1, &a0, a);

        res = n_ll_sqrtmod(rr, a1, a0, n1, n0);
        j = fmpz_jacobi(a, n);

        if (res == 1)
        {
            fmpz_set_uiui(r, rr[1], rr[0]);
            fmpz_mul(t, r, r);
            fmpz_sub(t, t, a);
            if (fmpz_cmp(r, n) >= 0 || !fmpz_divisible(t, n))
                TEST_FUNCTION_FAIL("wrong root: n = %{fmpz}, a = %{fmpz}, r = %{fmpz}\n", n, a, r);
        }
        else if (res == 0)
        {
            if (j != -1)
                TEST_FUNCTION_FAIL("0 without a nonresidue: n = %{fmpz}, a = %{fmpz}\n", n, a);
        }
        else if (res == -1)
        {
            if (j == -1 || prime)
                TEST_FUNCTION_FAIL("-1: n = %{fmpz}, a = %{fmpz}\n", n, a);
        }
        else
            TEST_FUNCTION_FAIL("return value %d\n", res);

        if (prime && j != -1 && res != 1)
            TEST_FUNCTION_FAIL("no root mod a prime: n = %{fmpz}, a = %{fmpz}\n", n, a);

        /* fmpz_sqrtmod uses this code for two limbs */
        if (prime && fmpz_sqrtmod(r, a, n) != (j != -1))
            TEST_FUNCTION_FAIL("fmpz_sqrtmod: n = %{fmpz}, a = %{fmpz}\n", n, a);
    }

    fmpz_clear(n);
    fmpz_clear(a);
    fmpz_clear(r);
    fmpz_clear(t);

    TEST_FUNCTION_END(state);
}
