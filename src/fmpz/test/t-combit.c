/*
    Copyright (C) 2009 William Hart
    Copyright (C) 2012 Sebastian Pancratz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"

TEST_FUNCTION_START(fmpz_combit, state)
{
    int i, result;

    for (i = 0; i < 10000 * flint_test_multiplier(); i++)
    {
        ulong j;
        fmpz_t a, d;
        mpz_t b, c;

        fmpz_init(a);
        fmpz_init(d);
        mpz_init(b);
        mpz_init(c);

        fmpz_randtest(a, state, 2 * FLINT_BITS);
        j = n_randint(state, 3 * FLINT_BITS);

        /* here changing bit 0 gives a number that is not small */
        if (i == 0)
        {
            fmpz_set_si(a, COEFF_MIN);
            j = 0;
        }

        fmpz_get_mpz(b, a);

        fmpz_combit(a, j);
        mpz_combit(b, j);
        fmpz_get_mpz(c, a);
        fmpz_set_mpz(d, b);

        result = (mpz_cmp(b, c) == 0) && _fmpz_is_canonical(a)
                                      && fmpz_equal(a, d);

        if (!result)
        {
            flint_printf("FAIL:\n");
            flint_printf("a = "), fmpz_print(a), flint_printf("\n");
            gmp_printf("b = %Zd\n", b);
            flint_printf("j = %wd\n", j);
            fflush(stdout);
            flint_abort();
        }

        fmpz_clear(a);
        fmpz_clear(d);
        mpz_clear(c);
        mpz_clear(b);
    }

    TEST_FUNCTION_END(state);
}
