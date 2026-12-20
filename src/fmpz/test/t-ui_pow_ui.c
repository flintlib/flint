/*
    Copyright (C) 2026 Akshay Kumar Sharma

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gmpcompat.h"
#include "ulong_extras.h"
#include "fmpz.h"

static int
fmpz_ui_pow_ui_matches_mpz(fmpz_t out, mpz_t actual, mpz_t expected,
                          ulong base, ulong exponent)
{
    fmpz_ui_pow_ui(out, base, exponent);
    fmpz_get_mpz(actual, out);
    flint_mpz_set_ui(expected, base);
    flint_mpz_pow_ui(expected, expected, exponent);

    return _fmpz_is_canonical(out) && mpz_cmp(actual, expected) == 0;
}

TEST_FUNCTION_START(fmpz_ui_pow_ui, state)
{
    const ulong bases[] = {0, 1, 2, 3, 6, COEFF_MAX, COEFF_MAX + UWORD(1),
                           UWORD(1) << (FLINT_BITS - 1), UWORD_MAX};
    const ulong exponents[] = {0, 1, 2, 3, FLINT_BITS / 2 + 1,
                               FLINT_BITS - 1, FLINT_BITS, FLINT_BITS + 1,
                               2 * FLINT_BITS + 1, 3 * FLINT_BITS + 1, 1024};
    const size_t num_bases = sizeof(bases) / sizeof(bases[0]);
    const size_t num_exponents = sizeof(exponents) / sizeof(exponents[0]);
    fmpz_t out;
    mpz_t actual, expected;

    fmpz_init(out);
    mpz_init(actual);
    mpz_init(expected);

    for (size_t i = 0; i < num_bases; i++)
    {
        for (size_t j = 0; j < num_exponents; j++)
        {
            ulong b = bases[i], e = exponents[j];
            if (!fmpz_ui_pow_ui_matches_mpz(out, actual, expected, b, e))
                TEST_FUNCTION_FAIL("base = %wu, exponent = %wu\n", b, e);
        }
    }

    for (slong i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        ulong b = n_randtest(state), e = n_randint(state, 1025);
        const ulong pairs[][2] = {
            {b, e},
            {b, exponents[i % num_exponents]},
            {bases[i % num_bases], e},
        };

        for (size_t j = 0; j < sizeof(pairs) / sizeof(pairs[0]); j++)
        {
            ulong base = pairs[j][0], exponent = pairs[j][1];
            if (!fmpz_ui_pow_ui_matches_mpz(out, actual, expected, base, exponent))
                TEST_FUNCTION_FAIL("base = %wu, exponent = %wu\n", base, exponent);
        }
    }

    fmpz_clear(out);
    mpz_clear(actual);
    mpz_clear(expected);

    TEST_FUNCTION_END(state);
}
