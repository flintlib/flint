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

TEST_FUNCTION_START(ecpp_is_prime, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        fmpz_t n;
        int r, expected;

        fmpz_init(n);

        if (iter < 300)
            fmpz_set_si(n, iter - 10);
        else
            fmpz_randtest_unsigned(n, state, 1 + n_randint(state, 160));

        if (n_randint(state, 2))
            fmpz_nextprime(n, n, 1);

        r = ecpp_is_prime(n);
        expected = (fmpz_sgn(n) > 0) ? fmpz_is_prime(n) : 0;

        if (r != expected)
            TEST_FUNCTION_FAIL("n = %{fmpz}\nr = %d, expected %d\n", n, r, expected);

        fmpz_clear(n);
    }

    TEST_FUNCTION_END(state);
}
