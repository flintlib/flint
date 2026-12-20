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
#include "fmpz.h"
#include "ecpp/impl.h"

/* the BPSW test of the down-run agrees with fmpz_is_probabprime */
TEST_FUNCTION_START(ecpp_is_probabprime, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * flint_test_multiplier(); iter++)
    {
        fmpz_t n, p;
        int r1, r2;

        fmpz_init(n);
        fmpz_init(p);

        switch (n_randint(state, 5))
        {
            case 4:
                /* just below 2^(2 FLINT_BITS) */
                fmpz_one(n);
                fmpz_mul_2exp(n, n, 2 * FLINT_BITS);
                fmpz_sub_ui(n, n, 1 + n_randint(state, 1000));
                if (n_randint(state, 2))
                {
                    fmpz_sub_ui(n, n, 1000);
                    fmpz_nextprime(n, n, 0);
                }
                break;
            case 0:
                /* primes, mostly of two limbs */
                fmpz_randtest_unsigned(n, state, 2 + n_randint(state, 160));
                fmpz_nextprime(n, n, 0);
                break;
            case 1:
                /* products of two primes */
                fmpz_randtest_unsigned(n, state, 2 + n_randint(state, 70));
                fmpz_nextprime(n, n, 0);
                fmpz_randtest_unsigned(p, state, 2 + n_randint(state, 70));
                fmpz_nextprime(p, p, 0);
                fmpz_mul(n, n, p);
                break;
            case 2:
                /* p (2p - 1), often a pseudoprime to some bases */
                fmpz_randtest_unsigned(p, state, 2 + n_randint(state, 64));
                fmpz_nextprime(p, p, 0);
                fmpz_mul_2exp(n, p, 1);
                fmpz_sub_ui(n, n, 1);
                fmpz_mul(n, n, p);
                break;
            default:
                fmpz_randtest_unsigned(n, state, 2 + n_randint(state, 160));
        }

        if (fmpz_cmp_ui(n, 2) >= 0)
        {
            r1 = ecpp_is_probabprime(n);
            r2 = fmpz_is_probabprime(n);
            if (r1 != r2)
                TEST_FUNCTION_FAIL("n = %{fmpz}: %d, expected %d\n", n, r1, r2);
        }

        fmpz_clear(n);
        fmpz_clear(p);
    }

    TEST_FUNCTION_END(state);
}
