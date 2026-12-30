/*
    Copyright (C) 2014 Alex J. Best

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "ulong_extras.h"
#include "nmod_mat.h"
#include "fmpz_mat.h"

TEST_FUNCTION_START(fmpz_mat_hnf_pernet_stein, state)
{
    slong iter;

    /* matrices of random rank */
    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        fmpz_mat_t A, B, H, H2;
        slong m, n, r, b, d;
        int equal;

        n = 1 + n_randint(state, 10);
        m = 1 + n_randint(state, 10);
        r = n_randint(state, FLINT_MIN(m, n) + 1);

        fmpz_mat_init(A, m, n);
        fmpz_mat_init(B, m, n);
        fmpz_mat_init(H, m, n);
        fmpz_mat_init(H2, m, n);

        /* sparse */
        b = 1 + n_randint(state, 10) * n_randint(state, 10);
        d = n_randint(state, 2*m*n + 1);
        fmpz_mat_randrank(A, state, r, b);

        /* dense */
        if (n_randint(state, 2))
            fmpz_mat_randops(A, state, d);

        fmpz_mat_hnf_pernet_stein(H, A, state);

        if (!fmpz_mat_is_in_hnf(H))
        {
            flint_printf("FAIL:\n");
            flint_printf("matrix not in hnf!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_hnf_classical(H2, A);
        equal = fmpz_mat_equal(H, H2);

        if (!equal)
        {
            flint_printf("FAIL:\n");
            flint_printf("hnfs produced by different methods should be the same!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fmpz_mat_print_pretty(H2); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_hnf_pernet_stein(H2, H, state);
        equal = fmpz_mat_equal(H, H2);

        if (!equal)
        {
            flint_printf("FAIL:\n");
            flint_printf("hnf of a matrix in hnf should be the same!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fmpz_mat_print_pretty(H2); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_clear(H2);
        fmpz_mat_clear(H);
        fmpz_mat_clear(B);
        fmpz_mat_clear(A);
    }

    /* matrices with random entries */
    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        fmpz_mat_t A, B, H, H2;
        slong m, n, b;
        int equal;

        n = 1 + n_randint(state, 10);
        m = 1 + n_randint(state, 10);

        fmpz_mat_init(A, m, n);
        fmpz_mat_init(B, m, n);
        fmpz_mat_init(H, m, n);
        fmpz_mat_init(H2, m, n);

        b = 1 + n_randint(state, 8) * n_randint(state, 8);
        fmpz_mat_randtest(A, state, b);

        fmpz_mat_hnf_pernet_stein(H, A, state);

        if (!fmpz_mat_is_in_hnf(H))
        {
            flint_printf("FAIL:\n");
            flint_printf("matrix not in hnf!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_hnf_classical(H2, A);
        equal = fmpz_mat_equal(H, H2);

        if (!equal)
        {
            flint_printf("FAIL:\n");
            flint_printf("hnfs produced by different methods should be the same!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fmpz_mat_print_pretty(H2); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_hnf_pernet_stein(H2, H, state);
        equal = fmpz_mat_equal(H, H2);

        if (!equal)
        {
            flint_printf("FAIL:\n");
            flint_printf("hnf of a matrix in hnf should be the same!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fmpz_mat_print_pretty(H2); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_clear(H2);
        fmpz_mat_clear(H);
        fmpz_mat_clear(B);
        fmpz_mat_clear(A);
    }

    /*
        entries 0, 1, -1 and the first prime used for the determinants
        (above 2^59), so that only one of the two denominators computed
        alongside them is divisible by it; this used to throw
        an exception (impossible inverse)
    */
    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        fmpz_mat_t A, H, H2;
        slong m, n, i, j;
        ulong p = n_nextprime(UWORD(1) << NMOD_MAT_OPTIMAL_MODULUS_BITS, 0);

        m = 3 + n_randint(state, 4);
        n = 3 + n_randint(state, 4);

        fmpz_mat_init(A, m, n);
        fmpz_mat_init(H, m, n);
        fmpz_mat_init(H2, m, n);

        for (i = 0; i < m; i++)
        {
            for (j = 0; j < n; j++)
            {
                if (n_randint(state, 4) == 0)
                    fmpz_set_ui(fmpz_mat_entry(A, i, j), p);
                else
                    fmpz_set_si(fmpz_mat_entry(A, i, j),
                        (slong) n_randint(state, 4) - 2);
            }
        }

        fmpz_mat_hnf_pernet_stein(H, A, state);
        fmpz_mat_hnf_classical(H2, A);

        if (!fmpz_mat_equal(H, H2))
        {
            flint_printf("FAIL (bad primes):\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fmpz_mat_print_pretty(H2); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_clear(H2);
        fmpz_mat_clear(H);
        fmpz_mat_clear(A);
    }

    {
        /* a 5 x 4 matrix of rank 3 for which fmpz_mat_hnf threw */
        fmpz_mat_t A, H, H2;
        ulong p = n_nextprime(UWORD(1) << NMOD_MAT_OPTIMAL_MODULUS_BITS, 0);

        fmpz_mat_init(A, 5, 4);
        fmpz_mat_init(H, 5, 4);
        fmpz_mat_init(H2, 5, 4);

        fmpz_set_ui(fmpz_mat_entry(A, 0, 1), p);
        fmpz_set_si(fmpz_mat_entry(A, 0, 2), -1);
        fmpz_one(fmpz_mat_entry(A, 1, 1));
        fmpz_one(fmpz_mat_entry(A, 1, 2));
        fmpz_one(fmpz_mat_entry(A, 1, 3));
        fmpz_set_si(fmpz_mat_entry(A, 2, 0), -1);
        fmpz_set_si(fmpz_mat_entry(A, 2, 1), -1);
        fmpz_set_si(fmpz_mat_entry(A, 2, 2), -1);
        fmpz_set_ui(fmpz_mat_entry(A, 2, 3), p);

        fmpz_mat_hnf(H, A);
        fmpz_mat_hnf_classical(H2, A);

        if (!fmpz_mat_equal(H, H2))
        {
            flint_printf("FAIL (bad prime, fixed input):\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fmpz_mat_print_pretty(H2); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_clear(H2);
        fmpz_mat_clear(H);
        fmpz_mat_clear(A);
    }

    /*
        nonsingular matrices with many elementary divisors 2 and 6, whose
        (n-1)-minors are all multiples of |det| / d_n, far beyond a word
    */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        fmpz_mat_t A, H, H2;
        fmpz_t det;
        slong n, i, j, k;
        int equal;

        n = 80 + n_randint(state, 30);

        fmpz_mat_init(A, n, n);
        fmpz_mat_init(H, n, n);
        fmpz_mat_init(H2, n, n);
        fmpz_init(det);

        /* an HNF: pivots 2 or 6, a few reduced entries above them */
        fmpz_one(det);
        for (i = 0; i < n; i++)
        {
            fmpz_set_ui(fmpz_mat_entry(A, i, i), n_randint(state, 4) ? 2 : 6);
            fmpz_mul(det, det, fmpz_mat_entry(A, i, i));
        }

        for (k = 0; k < n / 4; k++)
        {
            i = n_randint(state, n);
            j = n_randint(state, n);
            if (i < j)
                fmpz_set_ui(fmpz_mat_entry(A, i, j),
                    n_randint(state, fmpz_get_ui(fmpz_mat_entry(A, j, j))));
        }

        if (n_randint(state, 2))
            fmpz_mat_randops(A, state, n_randint(state, 4 * n));

        fmpz_mat_hnf_pernet_stein(H, A, state);

        if (!fmpz_mat_is_in_hnf(H))
        {
            flint_printf("FAIL:\n");
            flint_printf("matrix not in hnf!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_hnf_modular(H2, A, det);
        equal = fmpz_mat_equal(H, H2);

        if (!equal)
        {
            flint_printf("FAIL:\n");
            flint_printf("hnfs produced by different methods should be the same!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fmpz_mat_print_pretty(H2); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mat_hnf_pernet_stein(H2, H, state);
        equal = fmpz_mat_equal(H, H2);

        if (!equal)
        {
            flint_printf("FAIL:\n");
            flint_printf("hnf of a matrix in hnf should be the same!\n");
            fmpz_mat_print_pretty(A); flint_printf("\n\n");
            fmpz_mat_print_pretty(H); flint_printf("\n\n");
            fmpz_mat_print_pretty(H2); flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_clear(det);
        fmpz_mat_clear(H2);
        fmpz_mat_clear(H);
        fmpz_mat_clear(A);
    }

    TEST_FUNCTION_END(state);
}
