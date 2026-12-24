/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gmpcompat.h"
#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "ulong_extras/ll_miller.h"

TEST_FUNCTION_START(n_ll_is_prime, state)
{
#if FLINT_BITS == 64

    int i, res;
    ulong hi, lo;

    fmpz_t f;
    fmpz_init(f);

    static const char * testcases[] = {
        /* Composites that pass many SPRP tests, from Sorenson-Webster */
        "-" "3404730287403079539471001",  /* oversize */
        "-" "3317044064679887385961981",  /* oversize */
        "0" "3110269097300703345712981",
        "0" "360681321802296925566181",
        "0" "164280218643672633986221",
        "0" "318665857834031151167461",
        "0" "7395010240794120709381",
        "0" "164280218643672633986221",
        "0" "318665857834031151167461",
        "0" "2995741773170734841812261",
        "0" "667636712015520329618581",
        "0" "3110269097300703345712981",
        "0" "552727880697763694556181",
        "0" "360681321802296925566181",
        "0" "7395010240794120709381",
        "0" "164280218643672633986221",
        /* largest certain prime for Sorenson-Webster */
        "1" "3317044064679887385961813",
        /* Some other easy composites */
        "0" "1180591620717411303428",
        "0" "1180591620717411303431",
        /* close to the boundary */
        "0" "340282366920938463463374607431768211451",
        "0" "340282366920938463463374607431768211441",
        "0" "340282366920938463463374607431768211453",
        "-" "340282366920938463463374607431768211297",
        "0" "340282366920938457671096968286969004029",
        "-" "340282366920938457671096968286969003909",
        "0" "340282366920938457744883944581807210495",
        "-" "340282366920938457744883944581807210471",
    };

    for (i = 0; i < sizeof(testcases) / sizeof(testcases[0]); i++)
    {
        fmpz_set_str(f, testcases[i] + 1, 10);
        fmpz_get_uiui(&hi, &lo, f);

        int expect = (testcases[i][0] == '0') ? 0 : ((testcases[i][0] == '1') ? 1 : -1);

        /* the expected values are those of n_ll_is_prime_sw */
        if ((res = n_ll_is_prime_sw(hi, lo)) != expect)
        {
            flint_printf("FAIL (n_ll_is_prime_sw)\n");
            flint_printf("%s,  %d,  %d\n", testcases[i] + 1, res, expect);
            flint_abort();
        }

        /* n_ll_is_prime and Miller's test decide all of them */
        if (expect == -1)
            expect = fmpz_is_probabprime(f);
        if ((res = n_ll_is_prime(hi, lo)) != expect)
        {
            flint_printf("FAIL (n_ll_is_prime)\n");
            flint_printf("%s,  %d,  %d\n", testcases[i] + 1, res, expect);
            flint_abort();
        }
        if ((res = n_ll_is_prime_miller(hi, lo)) != expect)
        {
            flint_printf("FAIL (n_ll_is_prime_miller)\n");
            flint_printf("%s,  %d,  %d\n", testcases[i] + 1, res, expect);
            flint_abort();
        }
        for (res = 0; res <= 5; res++)
        {
            int r = _n_ll_is_prime_miller_kernel(hi, lo, res);
            if (r != -1 && r != expect)
            {
                flint_printf("FAIL (kernel %d)\n", res);
                flint_printf("%s,  %d,  %d\n", testcases[i] + 1, r, expect);
                flint_abort();
            }
        }
    }

    fmpz_clear(f);

#endif

    /* random two-limb n: n_ll_is_prime and n_ll_is_prime_miller (and every
       Miller kernel compiled in) agree with a BPSW test, exact in this range;
       n_ll_is_prime_sw returns -1 (for base-2 strong probable primes) only
       beyond the Sorenson-Webster bound (never with 32-bit limbs) */
    {
        fmpz_t n, p;
        slong iter;

        fmpz_init(n);
        fmpz_init(p);

        for (iter = 0; iter < 5000 * flint_test_multiplier(); iter++)
        {
            ulong n1, n0;
            int r, e;

            /* (a large prime costs a full Miller test, so about one n in
               five is prime) */
            do {
                switch (n_randint(state, 8))
                {
                    case 7:     /* near 2^128 (canonical portable kernel) */
                        fmpz_one_2exp(n, 2 * FLINT_BITS);
                        fmpz_sub_ui(n, n, 1 + n_randint(state, UWORD(1) << 20));
                        if (n_randint(state, 2))
                        {
                            fmpz_sub_ui(n, n, UWORD(1) << 21);
                            fmpz_nextprime(n, n, 0);
                        }
                        break;
                    case 0:
                    case 1:
                    case 2:
                        fmpz_randtest_unsigned(n, state, 2 * FLINT_BITS);
                        break;
                    case 6:
                        fmpz_randtest_unsigned(n, state, 2 * FLINT_BITS);
                        fmpz_nextprime(n, n, 0);
                        break;
                    default:
                        fmpz_randtest_unsigned(p, state, n_randint(state, 2) ? FLINT_BITS : 46);
                        fmpz_nextprime(p, p, 0);
                        fmpz_mul_2exp(n, p, 1);
                        fmpz_sub_ui(n, n, 1);
                        fmpz_mul(n, n, p);
                }
            } while (fmpz_size(n) != 2);

            fmpz_get_uiui(&n1, &n0, n);
            e = fmpz_is_probabprime(n);

            r = n_ll_is_prime_sw(n1, n0);
            if (!(r == e || (r == -1 && FLINT_BITS == 64 && fmpz_bits(n) >= 82)))
                TEST_FUNCTION_FAIL("sw: n = %{fmpz}: %d, expected %d\n", n, r, e);

            /* where the Sorenson-Webster test is undecided, n_ll_is_prime
               runs Miller's test, which costs the most and is checked
               below on every n; n_ll_is_prime is checked on every fourth
               such n */
            if (r != -1 || iter % 4 == 0)
            {
                r = n_ll_is_prime(n1, n0);
                if (r != e)
                    TEST_FUNCTION_FAIL("n = %{fmpz}: %d, expected %d\n", n, r, e);
            }

            r = n_ll_is_prime_miller(n1, n0);
            if (r != e)
                TEST_FUNCTION_FAIL("miller: n = %{fmpz}: %d, expected %d\n", n, r, e);

            /* the kernels test Miller's bases, so they decide every odd n;
               a prime costs a full Miller test per kernel, so each n goes
               to one kernel in turn (each kernel still sees every kind of
               n, and the fixed cases above run all kernels) */
            if (n0 % 2 == 1)
            {
                int k = iter % 6;
                r = _n_ll_is_prime_miller_kernel(n1, n0, k);
                if (r != -1 && r != e)
                    TEST_FUNCTION_FAIL("kernel %d: n = %{fmpz}: %d, expected %d\n", k, n, r, e);
            }
        }

        fmpz_clear(n);
        fmpz_clear(p);
    }

    TEST_FUNCTION_END(state);
}
