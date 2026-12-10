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
#include "fmpz_vec.h"
#include "ecpp/impl.h"

/* batch smooth parts agree with trial division */
TEST_FUNCTION_START(ecpp_smooth, state)
{
    slong iter;

    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        ecpp_smooth_t S;
        ulong B = 2 + n_randint(state, 3000), p;
        slong k = 1 + n_randint(state, 40), i, j;
        fmpz * m, * s;
        fmpz_t r, t;

        ecpp_smooth_init(S, B);
        m = _fmpz_vec_init(k);
        s = _fmpz_vec_init(k);
        fmpz_init(r); fmpz_init(t);

        for (i = 0; i < k; i++)
        {
            /* random integer times a random product of small primes */
            fmpz_randbits_unsigned(m + i, state, 1 + n_randint(state, 300));
            fmpz_add_ui(m + i, m + i, 1);
            for (j = n_randint(state, 30); j > 0; j--)
            {
                p = n_nth_prime(1 + n_randint(state, 500));
                fmpz_mul_ui(m + i, m + i, p);
            }
        }

        ecpp_smooth_parts(s, m, k, S);

        for (i = 0; i < k; i++)
        {
            fmpz_one(r);
            fmpz_set(t, m + i);
            for (p = 2; p <= B; p = n_nextprime(p, 1))
            {
                while (fmpz_divisible_ui(t, p))
                {
                    fmpz_divexact_ui(t, t, p);
                    fmpz_mul_ui(r, r, p);
                }
            }

            if (!fmpz_equal(r, s + i))
                TEST_FUNCTION_FAIL("B = %wu, m = %{fmpz}, s = %{fmpz}, expected %{fmpz}\n",
                    B, m + i, s + i, r);
        }

        ecpp_smooth_clear(S);
        _fmpz_vec_clear(m, k);
        _fmpz_vec_clear(s, k);
        fmpz_clear(r); fmpz_clear(t);
    }

    TEST_FUNCTION_END(state);
}
