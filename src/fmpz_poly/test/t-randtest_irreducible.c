/*
    Copyright (C) 2026 Akshay Kumar Sharma

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"

TEST_FUNCTION_START(fmpz_poly_randtest_irreducible, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t p;
        fmpz_poly_factor_t fac;
        slong len;
        flint_bitcnt_t bits;
        int algorithm, irreducible;

        fmpz_poly_init(p);
        fmpz_poly_factor_init(fac);

        len = 1 + n_randint(state, 10);
        bits = 1 + n_randint(state, 1 + n_randint(state, 100));

        /* there is no prime constant with one bit */
        if (len == 1)
            bits++;

        fmpz_poly_randtest(p, state, 20, 100);

        algorithm = n_randint(state, 3);
        if (algorithm == 0)
            fmpz_poly_randtest_irreducible(p, state, len, bits);
        else if (algorithm == 1)
            fmpz_poly_randtest_irreducible1(p, state, len, bits);
        else
            fmpz_poly_randtest_irreducible2(p, state, len, bits);

        fmpz_poly_factor(fac, p);

        if (fmpz_poly_degree(p) < 1)
        {
            fmpz_abs(&fac->c, &fac->c);
            irreducible = fmpz_is_prime(&fac->c);
        }
        else
        {
            irreducible = fmpz_is_pm1(&fac->c) && fac->num == 1
                            && fac->exp[0] == 1;
        }

        if (fmpz_poly_length(p) > len
            || (ulong) FLINT_ABS(fmpz_poly_max_bits(p)) > bits
            || !irreducible)
            TEST_FUNCTION_FAIL(
                    "algorithm = %d, len = %wd, bits = %wu\n"
                    "p = %{fmpz_poly}\n",
                    algorithm, len, bits, p);

        fmpz_poly_factor_clear(fac);
        fmpz_poly_clear(p);
    }

    TEST_FUNCTION_END(state);
}
