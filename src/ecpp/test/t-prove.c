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

TEST_FUNCTION_START(ecpp_prove, state)
{
    slong iter, i;

    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        fmpz_t n, p;
        ecpp_cert_t cert;
        slong bits;
        int r, expected;

        fmpz_init(n);
        fmpz_init(p);
        ecpp_cert_init(cert);

        bits = 2 + n_randint(state, (iter % 10 == 0) ? 400 : 180);

        switch (n_randint(state, 4))
        {
            case 0:
                /* random prime */
                fmpz_randprime(n, state, FLINT_MAX(bits, 2), 1);
                expected = 1;
                break;
            case 1:
                /* product of two primes */
                fmpz_randprime(n, state, bits / 2 + 2, 0);
                fmpz_randprime(p, state, bits / 2 + 2, 0);
                fmpz_mul(n, n, p);
                expected = 0;
                break;
            case 2:
                /* random number */
                fmpz_randtest_unsigned(n, state, bits);
                expected = fmpz_is_prime(n);
                break;
            default:
                /* prime near 2^64 */
                fmpz_one(n);
                fmpz_mul_2exp(n, n, 62 + n_randint(state, 4));
                fmpz_add_ui(n, n, n_randint(state, 1000));
                fmpz_nextprime(n, n, 1);
                expected = 1;
        }

        /* also exercise the batch smoothness test of large sizes */
        {
            slong saved = ecpp_smooth_batch_bits;
            ecpp_smooth_batch_bits = (iter % 3 == 0) ? 0 : saved;
            r = ecpp_prove(cert, n);
            ecpp_smooth_batch_bits = saved;
        }

        if (r != expected || (r == 1 && !ecpp_verify(cert, n)))
            TEST_FUNCTION_FAIL("n = %{fmpz}\nr = %d, expected %d\n", n, r, expected);

        if (r != 1 && cert->length != 0)
            TEST_FUNCTION_FAIL("nonempty certificate for n = %{fmpz}\n", n);

        /* the prover never makes steps with q = m */
        for (i = 0; i < cert->length; i++)
            if (fmpz_equal(cert->steps[i].q, cert->steps[i].m))
                TEST_FUNCTION_FAIL("step with q = m for n = %{fmpz}\n", n);

        fmpz_clear(n);
        fmpz_clear(p);
        ecpp_cert_clear(cert);
    }

    TEST_FUNCTION_END(state);
}
