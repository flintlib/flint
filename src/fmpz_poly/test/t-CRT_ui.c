/*
    Copyright (C) 2007 William Hart and David Harvey
    Copyright (C) 2011 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "nmod_poly.h"
#include "fmpz.h"
#include "fmpz_poly.h"

TEST_FUNCTION_START(fmpz_poly_CRT_ui, state)
{
    int i;

    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        slong bits, prime_bits, length, num_primes, j;
        fmpz_t mod;
        fmpz_poly_t A, B, C;
        nmod_poly_t Amod;
        ulong primes[1000];

        bits = n_randint(state, 500) + 1;
        length = n_randint(state, 30) + 1;
        prime_bits = 1 + n_randint(state, FLINT_BITS - 1);

        fmpz_poly_init(A);
        fmpz_poly_init(B);
        fmpz_poly_init(C);

        fmpz_poly_randtest(A, state, length, bits);

        fmpz_init(mod);
        num_primes = 0;
        primes[0] = n_nextprime(UWORD(1) << prime_bits, 0);
        fmpz_set_ui(mod, primes[0]);

        /* + 1 for sign */
        while (fmpz_bits(mod) <= bits + 1)
        {
            primes[num_primes + 1] = n_nextprime(primes[num_primes], 0);
            fmpz_mul_ui(mod, mod, primes[num_primes + 1]);
            num_primes++;
        }

        num_primes++;

        nmod_poly_init(Amod, primes[0]);
        fmpz_poly_get_nmod_poly(Amod, A);
        fmpz_poly_set_nmod_poly(B, Amod);
        fmpz_set_ui(mod, primes[0]);

        for (j = 1; j < num_primes; j++)
        {
            nmod_poly_clear(Amod);
            nmod_poly_init(Amod, primes[j]);
            fmpz_poly_get_nmod_poly(Amod, A);
            fmpz_poly_CRT_ui(B, B, mod, Amod, 1);
            fmpz_mul_ui(mod, mod, primes[j]);
        }

        if (!fmpz_poly_equal(B, A))
        {
            flint_printf("FAIL!\n");
            flint_printf("primes: ");
            for (j = 0; j < num_primes; j++)
                flint_printf("%wu ", primes[j]);
            flint_printf("\nA: \n");
            fmpz_poly_print(A);
            flint_printf("\nB: \n");
            fmpz_poly_print(B);
            flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        nmod_poly_clear(Amod);
        fmpz_poly_clear(A);
        fmpz_poly_clear(B);
        fmpz_poly_clear(C);
        fmpz_clear(mod);
    }

    /* Output not aliased with poly1, inputs of different lengths */
    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        fmpz_poly_t A, B, C, D;
        nmod_poly_t Amod, Bmod;
        fmpz_t m1;
        ulong p;
        int sign;

        fmpz_poly_init(A);
        fmpz_poly_init(B);
        fmpz_poly_init(C);
        fmpz_poly_init(D);
        fmpz_init(m1);

        sign = n_randint(state, 2);
        p = n_randtest_prime(state, 0);

        do {
            fmpz_randtest_unsigned(m1, state, 1 + n_randint(state, 200));
            fmpz_add_ui(m1, m1, 1);
        } while (fmpz_fdiv_ui(m1, p) == 0);

        fmpz_poly_randtest(A, state, n_randint(state, 20), 300);
        fmpz_poly_scalar_mod_fmpz(A, A, m1);

        nmod_poly_init(Amod, p);
        nmod_poly_init(Bmod, p);
        nmod_poly_randtest(Amod, state, n_randint(state, 20));

        fmpz_poly_randtest(C, state, n_randint(state, 20), 100);
        fmpz_poly_CRT_ui(C, A, m1, Amod, sign);

        fmpz_poly_set(D, A);
        fmpz_poly_CRT_ui(D, D, m1, Amod, sign);

        /* check the congruences */
        fmpz_poly_scalar_mod_fmpz(B, C, m1);
        fmpz_poly_get_nmod_poly(Bmod, C);

        if (!fmpz_poly_equal(C, D) || !fmpz_poly_equal(B, A)
                || !nmod_poly_equal(Bmod, Amod))
        {
            flint_printf("FAIL (no aliasing):\n");
            flint_printf("A = "), fmpz_poly_print(A), flint_printf("\n");
            flint_printf("Amod = "), nmod_poly_print(Amod), flint_printf("\n");
            flint_printf("C = "), fmpz_poly_print(C), flint_printf("\n");
            flint_printf("D = "), fmpz_poly_print(D), flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        nmod_poly_clear(Amod);
        nmod_poly_clear(Bmod);
        fmpz_poly_clear(A);
        fmpz_poly_clear(B);
        fmpz_poly_clear(C);
        fmpz_poly_clear(D);
        fmpz_clear(m1);
    }

    TEST_FUNCTION_END(state);
}
