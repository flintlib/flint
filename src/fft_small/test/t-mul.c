/*
    Copyright (C) 2022 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gmpcompat.h"
#include "test_helpers.h"
#include "ulong_extras.h"
#include "fft_small.h"
#include "machine_vectors.h"

/* Whether {d, an + bn} = {a, an} {b, bn}, checked exactly in the low limb
   and modulo two random primes of 62 bits, in time linear in the size:
   much cheaper than computing the product with mpn_mul. A wrong product of
   up to 10^5 limbs passes with probability below 2^-70 (each prime divides
   the error with probability below 2^-35). */
static int
_check_mul_fingerprint(nn_srcptr d, nn_srcptr a, ulong an, nn_srcptr b, ulong bn, flint_rand_t state)
{
    int k;

    if (d[0] != a[0] * b[0])
        return 0;

    for (k = 0; k < 2; k++)
    {
        ulong p = n_randprime(state, 62, 0);
        ulong pinv = n_preinvert_limb(p);
        ulong x = mpn_mod_1(a, an, p);
        ulong y = mpn_mod_1(b, bn, p);

        if (n_mulmod2_preinv(x, y, p, pinv) != mpn_mod_1(d, an + bn, p))
            return 0;
    }

    return 1;
}

void test_mul(mpn_ctx_t R, ulong maxsize, ulong nreps, flint_rand_t state)
{
    ulong * a, * b, * c, *d;

    a = FLINT_ARRAY_ALLOC(maxsize, ulong);
    b = FLINT_ARRAY_ALLOC(maxsize, ulong);
    c = FLINT_ARRAY_ALLOC(maxsize, ulong);
    d = FLINT_ARRAY_ALLOC(maxsize, ulong);

    for (ulong rep = 0; rep < nreps; rep++)
    {
        ulong an = 2 + n_randint(state, maxsize - 4);
        ulong bn = 1 + n_randint(state, n_min(an, maxsize - an));

        for (ulong i = 0; i < maxsize; i++)
        {
            a[i] = n_randlimb(state);
            b[i] = n_randlimb(state);
            c[i] = n_randlimb(state);
            d[i] = n_randlimb(state);
        }

        mpn_ctx_mpn_mul(R, d, a, an, b, bn);

        /* exact low windows through mul_range (the np2 dispatch) */
        {
            ulong hw = 1 + n_randint(state, an + bn);
            nn_ptr zw = FLINT_ARRAY_ALLOC(hw, ulong);
            _mpn_ctx_mpn_mul_range(R, zw, 0, hw, a, an, b, bn);
            if (mpn_cmp(zw, d, hw) != 0)
            {
                flint_printf("FAIL: low window: an = %wu, bn = %wu, "
                             "hw = %wu\n", an, bn, hw);
                flint_abort();
            }
            flint_free(zw);
        }
        /* (the full product is only computed for the report of a failure) */
        if (!_check_mul_fingerprint(d, a, an, b, bn, state))
        {
            mpn_mul(c, a, an, b, bn);
            for (ulong i = 0; i < an + bn; i++)
            {
                if (c[i] != d[i])
                {
                    flint_printf("\nFAILED\n");
                    flint_printf("an = %wu, bn = %wu\n", an, bn);
                    flint_printf("limb[%wu] = 0x%wx should be 0x%wx\n", i, d[i], c[i]);
                    fflush(stdout);
                    flint_abort();
                }
            }
        }

        mpn_ctx_mpn_mul(R, d, b, bn, b, bn);
        if (!_check_mul_fingerprint(d, b, bn, b, bn, state))
        {
            mpn_sqr(c, b, bn);
            for (ulong i = 0; i < 2 * bn; i++)
            {
                if (c[i] != d[i])
                {
                    flint_printf("\nFAILED (squaring)\n");
                    flint_printf("bn = %wu\n", bn);
                    flint_printf("limb[%wu] = 0x%wx should be 0x%wx\n", i, d[i], c[i]);
                    fflush(stdout);
                    flint_abort();
                }
            }
        }

        /* (each new thread count recreates the pool's threads) */
        if (rep % 8 == 7)
            flint_set_num_threads(1 + n_randint(state, 10));
    }

    flint_free(a);
    flint_free(b);
    flint_free(c);
    flint_free(d);
}

TEST_FUNCTION_START(mpn_ctx_mpn_mul, state)
{
    {
        mpn_ctx_t R;
        mpn_ctx_init(R, UWORD(0x0003f00000000001));
        test_mul(R, 10000, 1000 * flint_test_multiplier(), state);
        test_mul(R, 50000, 100 * flint_test_multiplier(), state);
        mpn_ctx_clear(R);
    }

    TEST_FUNCTION_END(state);
}
