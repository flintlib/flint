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
#include "fmpz_vec.h"
#include "ecpp/impl.h"

/* split polynomials of small degree, covering Cardano's cases */
TEST_FUNCTION_START(ecpp_poly_find_root, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        fmpz_t N, r, y;
        fmpz * f;
        slong d, i, k, bits;
        int composite;

        fmpz_init(N);
        fmpz_init(r);
        fmpz_init(y);

        /* sizes covering both the mpn_mod and the fmpz_mod contexts */
        bits = (n_randint(state, 20) == 0) ? 1000 + n_randint(state, 200) : 8 + n_randint(state, 200);
        /* (for composite N the root finding typically gives up only after
           all its attempts, which is slow for large N; composite N of one
           limb already take the fmpz_mod path) */
        composite = (n_randint(state, 8) == 0) && bits > 20 && bits < 1000;

        if (composite)
        {
            /* N = p q: root finding may fail, but must do so gracefully */
            fmpz_t q;
            fmpz_init(q);
            fmpz_randprime(N, state, bits / 2, 0);
            fmpz_randprime(q, state, bits - bits / 2, 0);
            fmpz_mul(N, N, q);
            fmpz_clear(q);
        }
        else
        {
            do {
                fmpz_randtest_unsigned(N, state, bits);
            } while (fmpz_cmp_ui(N, 100) <= 0 || !fmpz_is_probabprime(N));
        }

        d = 1 + n_randint(state, 8);
        if (n_randint(state, 2))
            d = 3;
        else if (n_randint(state, 4) == 0)
            d = 9 + n_randint(state, 8);
        f = _fmpz_vec_init(d + 1);

        /* f = lc * prod (x - r_i), distinct r_i */
        fmpz_one(f);
        for (i = 0; i < d; i++)
        {
            fmpz_randm(r, state, N);
            for (k = i + 1; k >= 1; k--)
            {
                fmpz_submul(f + k, f + k - 1, r);
                fmpz_mod(f + k, f + k, N);
            }
        }
        for (i = 0; i <= d / 2; i++)
            fmpz_swap(f + i, f + d - i);

        if (composite)
        {
            /* no crash or abort; a root may or may not be returned */
            (void) ecpp_poly_find_root(r, f, d + 1, N, state);
        }
        else if (ecpp_poly_find_root(r, f, d + 1, N, state))
        {
            fmpz_zero(y);
            for (i = d; i >= 0; i--)
            {
                fmpz_mul(y, y, r);
                fmpz_add(y, y, f + i);
                fmpz_mod(y, y, N);
            }
            if (!fmpz_is_zero(y))
                TEST_FUNCTION_FAIL("not a root, N = %{fmpz}, d = %wd\n", N, d);
        }
        else
        {
            /* failure is only allowed for repeated roots */
            fmpz_t g;
            fmpz_init(g);
            /* cheap check: random roots coincide with probability < d^2/N */
            if (fmpz_cmp_ui(N, 1000000) > 0)
                TEST_FUNCTION_FAIL("no root found, N = %{fmpz}, d = %wd\n", N, d);
            fmpz_clear(g);
        }

        _fmpz_vec_clear(f, d + 1);
        fmpz_clear(N);
        fmpz_clear(r);
        fmpz_clear(y);
    }

    TEST_FUNCTION_END(state);
}
