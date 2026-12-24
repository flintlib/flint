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
#include "thread_support.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "ulong_extras/ll_miller.h"

/* the IFMA kernels must agree (n odd, 2 to 4 limbs); a prime costs a full
   Miller test per kernel, so each n goes to one of the limb counts that fit
   n and one thread count, chosen by k in turn */
static int
check_kernels(const fmpz_t n, int expect, slong k)
{
#if N_LL_MILLER_HAVE_IFMA
    if (COEFF_IS_MPZ(*n) && fmpz_is_odd(n))
    {
        mpz_ptr z = COEFF_TO_PTR(*n);
        slong size = z->_mp_size, bits = fmpz_bits(n);
        n_ll_miller_struct P;
        const ulong * bases;
        slong nb;
        int nl, threads;

        if (size < 2 || size > N_LL_MILLER_MAXLIMBS)
            return 1;

        nb = _n_ll_miller_bases(&bases, z->_mp_d, size);
        _n_ll_miller_init_mpn(&P, z->_mp_d, size, bases, nb);

        /* the limb counts nl0, ..., 5 fit n */
        for (nl = 2; nl <= 5 && bits > 52 * nl - 2; nl++)
            ;
        if (nl <= 5)
        {
            threads = ((k / (6 - nl)) % 2) ? 3 : 1;
            nl += k % (6 - nl);
            if (_n_ll_miller_ifma(&P, nl, threads) != expect)
                return 0;
        }
    }
#endif
    return 1;
}

TEST_FUNCTION_START(fmpz_is_prime_miller, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpz_t n, p, q;
        flint_bitcnt_t bits;
        int r, e;

        fmpz_init(n);
        fmpz_init(p);
        fmpz_init(q);

        flint_set_num_threads(1 + n_randint(state, 4));
        /* (the cost of a prime grows like bits^4; a quarter of the n
           cover all sizes up to 300 bits, that is, every limb count) */
        bits = 2 + n_randint(state, n_randint(state, 4) ? 120 : 300);

        switch (n_randint(state, 5))
        {
            case 0:     /* a random prime */
                fmpz_randprime(n, state, bits, 0);
                break;
            case 1:     /* a product of two primes */
                fmpz_randprime(p, state, 2 + bits / 2, 0);
                fmpz_randprime(q, state, 2 + bits / 2 + n_randint(state, 20), 0);
                fmpz_mul(n, p, q);
                break;
            case 2:     /* a Chernick Carmichael number (6k+1)(12k+1)(18k+1),
                           else any such product */
                {
                    slong j;
                    fmpz_t f;
                    fmpz_init(f);
                    for (j = 0; j < 1000; j++)
                    {
                        fmpz_randbits(p, state, FLINT_MAX(bits / 3, 4));
                        fmpz_abs(p, p);
                        fmpz_mul_ui(p, p, 6);
                        fmpz_add_ui(f, p, 1);
                        if (!fmpz_is_probabprime(f)) continue;
                        fmpz_mul_2exp(q, p, 1);
                        fmpz_add_ui(q, q, 1);
                        if (!fmpz_is_probabprime(q)) continue;
                        fmpz_mul(f, f, q);
                        fmpz_mul_ui(q, p, 3);
                        fmpz_add_ui(q, q, 1);
                        if (!fmpz_is_probabprime(q)) continue;
                        break;
                    }
                    fmpz_mul_ui(n, p, 6);
                    fmpz_add_ui(n, n, 1);
                    fmpz_mul_2exp(q, p, 1);
                    fmpz_add_ui(q, q, 1);
                    fmpz_mul(n, n, q);
                    fmpz_mul_ui(q, p, 3);
                    fmpz_add_ui(q, q, 1);
                    fmpz_mul(n, n, q);
                    fmpz_clear(f);
                }
                break;
            case 3:     /* a prime times a small prime */
                fmpz_randprime(n, state, bits, 0);
                fmpz_mul_ui(n, n, n_nth_prime(1 + n_randint(state, 4000)));
                break;
            default:    /* a random integer */
                fmpz_randbits(n, state, bits);
                if (n_randint(state, 8) == 0)
                    fmpz_neg(n, n);
                break;
        }

        e = (fmpz_sgn(n) > 0) && fmpz_is_probabprime(n);

        r = fmpz_is_prime_miller(n);
        if (r != e)
            TEST_FUNCTION_FAIL("n = %{fmpz}: %d, expected %d\n", n, r, e);

        r = fmpz_is_prime(n);
        if (r != e)
            TEST_FUNCTION_FAIL("fmpz_is_prime: n = %{fmpz}: %d, expected %d\n", n, r, e);

        if (fmpz_sgn(n) > 0 && !check_kernels(n, e, iter))
            TEST_FUNCTION_FAIL("kernels: n = %{fmpz}, expected %d\n", n, e);

        fmpz_clear(n);
        fmpz_clear(p);
        fmpz_clear(q);
    }

    /* the bases are the primes up to (ln n)^2, also for large n, and at
       most those up to (ln n)^2 + 1 (the bound is rounded up) */
    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        fmpz_t n;
        const ulong * bases;
        slong nb;
        double L;
        mpz_ptr z;

        fmpz_init(n);
        fmpz_randtest_unsigned(n, state, 65 + n_randint(state, 3000));
        if (fmpz_size(n) >= 2)
        {
            z = COEFF_TO_PTR(*n);
            nb = _n_ll_miller_bases(&bases, z->_mp_d, z->_mp_size);
            L = fmpz_dlog(n);
            if (!(nb >= 1 && bases[nb - 1] <= L * L * (1 + 1e-9) + 1 &&
                    bases[nb] >= L * L * (1 - 1e-9)))
                TEST_FUNCTION_FAIL("bases: n = %{fmpz}, nb = %wd\n", n, nb);
        }
        fmpz_clear(n);
    }

    /* strong pseudoprimes to many bases */
    {
        static const char * spsp[] = {
            "3825123056546413051",
            "318665857834031151167461",
            "3317044064679887385961981",
            "3404730287403079539471001",
            /* Carmichael numbers (6k+1)(12k+1)(18k+1) that are strong
               probable primes to base 2, of 147, 195 and 246 bits */
            "154783879281249153158363947269291493221231721",
            "44473266604966885377379700656775680434745690156528016018761",
            "90173865561072476526827723293959240527709218289249477679907516860834515241",
            NULL,
        };
        slong i, k;
        fmpz_t n;
        fmpz_init(n);
        for (i = 0; spsp[i] != NULL; i++)
        {
            fmpz_set_str(n, spsp[i], 10);
            if (fmpz_is_prime_miller(n) != 0)
                TEST_FUNCTION_FAIL("n = %{fmpz}\n", n);
            /* (every limb count and thread count) */
            for (k = 0; k < 8; k++)
                if (!check_kernels(n, 0, k))
                    TEST_FUNCTION_FAIL("kernels: n = %{fmpz}\n", n);
        }
        fmpz_clear(n);
    }

    flint_set_num_threads(1);

    TEST_FUNCTION_END(state);
}
