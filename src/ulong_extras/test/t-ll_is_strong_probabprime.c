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

/* reference strong probable prime test with fmpz_powm */
static int
_ref_sprp(const fmpz_t n, const fmpz_t a)
{
    fmpz_t nm1, t, y;
    slong s;
    int res;

    fmpz_init(nm1);
    fmpz_init(t);
    fmpz_init(y);

    fmpz_sub_ui(nm1, n, 1);
    if (fmpz_cmp_ui(a, 1) <= 0 || fmpz_equal(a, nm1))
    {
        res = 1;
    }
    else
    {
        s = fmpz_val2(nm1);
        fmpz_tdiv_q_2exp(t, nm1, s);
        fmpz_powm(y, a, t, n);
        res = fmpz_is_one(y) || fmpz_equal(y, nm1);
        for (s--; s > 0 && !res; s--)
        {
            fmpz_mul(y, y, y);
            fmpz_mod(y, y, n);
            res = fmpz_equal(y, nm1);
        }
    }

    fmpz_clear(nm1);
    fmpz_clear(t);
    fmpz_clear(y);
    return res;
}

TEST_FUNCTION_START(n_ll_is_strong_probabprime, state)
{
    slong iter;
    fmpz_t n, a, p;

    fmpz_init(n);
    fmpz_init(a);
    fmpz_init(p);

    for (iter = 0; iter < 20000 * flint_test_multiplier(); iter++)
    {
        ulong n1, n0, a1, a0;
        int r1, r2;

        /* odd n of two limbs: random, prime, just below B^2, products of
           two primes p (2p - 1) (often pseudoprimes to some bases) */
        do {
            switch (n_randint(state, 5))
            {
                case 0:
                    fmpz_randtest_unsigned(n, state, 2 * FLINT_BITS);
                    break;
                case 1:
                    fmpz_randtest_unsigned(n, state, 2 * FLINT_BITS);
                    fmpz_nextprime(n, n, 0);
                    break;
                case 2:
                    fmpz_one(n);
                    fmpz_mul_2exp(n, n, 2 * FLINT_BITS);
                    fmpz_sub_ui(n, n, 1 + n_randint(state, 2000));
                    break;
                case 3:
                    fmpz_randtest_unsigned(p, state, FLINT_BITS);
                    fmpz_nextprime(p, p, 0);
                    fmpz_mul_2exp(n, p, 1);
                    fmpz_sub_ui(n, n, 1);
                    fmpz_mul(n, n, p);
                    break;
                default:
                    /* small n_hi (the 1.5-limb base-2 code) */
                    fmpz_randtest_unsigned(n, state, FLINT_BITS + 1 + n_randint(state, FLINT_BITS / 2));
            }
        } while (fmpz_size(n) != 2 || fmpz_is_even(n));

        fmpz_get_uiui(&n1, &n0, n);

        /* base: 2, small, random, or one of 0, 1, n - 1 */
        switch (n_randint(state, 4))
        {
            case 0:
                fmpz_set_ui(a, 2);
                break;
            case 1:
                fmpz_set_ui(a, 3 + n_randint(state, 100));
                break;
            case 2:
                fmpz_set_ui(a, n_randint(state, 2));
                if (n_randint(state, 2))
                    fmpz_sub_ui(a, n, 1);
                break;
            default:
                fmpz_randm(a, state, n);
        }

        fmpz_get_uiui(&a1, &a0, a);

        r1 = _ref_sprp(n, a);
        r2 = n_ll_is_strong_probabprime(n1, n0, a1, a0);
        if (r1 != r2)
            TEST_FUNCTION_FAIL("n = %{fmpz}, a = %{fmpz}: %d, expected %d\n", n, a, r2, r1);

        if (fmpz_equal_ui(a, 2) && n_ll_is_strong_probabprime2(n1, n0) != r1)
            TEST_FUNCTION_FAIL("base 2: n = %{fmpz}\n", n);

        /* the fmpz function, which uses this code for two limbs */
        if (fmpz_is_strong_probabprime(n, a) != r1)
            TEST_FUNCTION_FAIL("fmpz: n = %{fmpz}, a = %{fmpz}\n", n, a);
    }

#if FLINT_BITS == 64
    {
        /* the least strong pseudoprimes to the first 12 and 13 prime
           bases (Sorenson and Webster) */
        static const char * spsp[] = { "318665857834031151167461",
            "3317044064679887385961981" };
        static const ulong bases[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43 };
        slong i, j;

        for (i = 0; i < 2; i++)
        {
            ulong n1, n0;
            fmpz_set_str(n, spsp[i], 10);
            fmpz_get_uiui(&n1, &n0, n);
            for (j = 0; j < 12 + i; j++)
                if (!n_ll_is_strong_probabprime(n1, n0, 0, bases[j]))
                    TEST_FUNCTION_FAIL("spsp %s, base %wu\n", spsp[i], bases[j]);
            if (n_ll_is_strong_probabprime(n1, n0, 0, bases[12 + i]))
                TEST_FUNCTION_FAIL("spsp %s, base %wu\n", spsp[i], bases[12 + i]);
        }
    }
#endif

    fmpz_clear(n);
    fmpz_clear(a);
    fmpz_clear(p);

    TEST_FUNCTION_END(state);
}
