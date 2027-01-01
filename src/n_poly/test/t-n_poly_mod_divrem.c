/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "nmod.h"
#include "n_poly.h"

static void
_n_poly_mod_randtest(n_poly_t A, flint_rand_t state, slong len, nmod_t mod)
{
    slong i;

    n_poly_fit_length(A, len);
    for (i = 0; i < len; i++)
        A->coeffs[i] = n_randint(state, mod.n);
    A->length = len;
    _n_poly_normalise(A);
}

/* divisions and series division with outputs aliased with inputs */
TEST_FUNCTION_START(n_poly_mod_divrem, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        n_poly_t A, B, Q, R, Q2, R2;
        nmod_t mod;
        slong n;
        int which;

        nmod_init(&mod, n_randtest_prime(state, 0));

        n_poly_init(A);
        n_poly_init(B);
        n_poly_init(Q);
        n_poly_init(R);
        n_poly_init(Q2);
        n_poly_init(R2);

        _n_poly_mod_randtest(A, state, n_randint(state, 30), mod);
        do {
            _n_poly_mod_randtest(B, state, 1 + n_randint(state, 20), mod);
        } while (B->length == 0 || B->coeffs[0] == 0);

        which = n_randint(state, 4);

        /* divrem */
        n_poly_mod_divrem(Q, R, A, B, mod);
        if (which == 0)
        {
            n_poly_set(Q2, A);
            n_poly_mod_divrem(Q2, R2, Q2, B, mod);
        }
        else if (which == 1)
        {
            n_poly_set(Q2, B);
            n_poly_mod_divrem(Q2, R2, A, Q2, mod);
        }
        else if (which == 2)
        {
            n_poly_set(R2, A);
            n_poly_mod_divrem(Q2, R2, R2, B, mod);
        }
        else
        {
            n_poly_set(R2, B);
            n_poly_mod_divrem(Q2, R2, A, R2, mod);
        }

        if (!n_poly_equal(Q, Q2) || !n_poly_equal(R, R2))
        {
            flint_printf("FAIL (divrem aliasing)\n");
            flint_printf("which = %d\n", which);
            fflush(stdout);
            flint_abort();
        }

        /* div_series */
        n = 1 + n_randint(state, 30);
        n_poly_mod_div_series(Q, A, B, n, mod);
        if (n_randint(state, 2))
        {
            n_poly_set(Q2, A);
            n_poly_mod_div_series(Q2, Q2, B, n, mod);
        }
        else
        {
            n_poly_set(Q2, B);
            n_poly_mod_div_series(Q2, A, Q2, n, mod);
        }

        if (!n_poly_equal(Q, Q2))
        {
            flint_printf("FAIL (div_series aliasing)\n");
            fflush(stdout);
            flint_abort();
        }

        n_poly_clear(A);
        n_poly_clear(B);
        n_poly_clear(Q);
        n_poly_clear(R);
        n_poly_clear(Q2);
        n_poly_clear(R2);
    }

    TEST_FUNCTION_END(state);
}
