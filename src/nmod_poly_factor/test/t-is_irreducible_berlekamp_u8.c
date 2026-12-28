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
#include "nmod_poly.h"
#include "nmod_poly_factor.h"

/* irreducibility by an independent factorisation (Cantor-Zassenhaus) */
static int
_is_irreducible_cz(const nmod_poly_t f)
{
    nmod_poly_factor_t F;
    int res;

    if (f->length <= 2)
        return 1;

    nmod_poly_factor_init(F);
    nmod_poly_factor_cantor_zassenhaus(F, f);
    res = (F->num == 1 && F->exp[0] == 1);
    nmod_poly_factor_clear(F);
    return res;
}

TEST_FUNCTION_START(nmod_poly_is_irreducible_berlekamp_u8, state)
{
    slong iter;

    for (iter = 0; iter < 150 * flint_test_multiplier(); iter++)
    {
        static const ulong primes[9] = {2, 3, 5, 7, 11, 13, 17, 61, 127};
        ulong p = primes[n_randint(state, 9)];
        nmod_poly_t f, g;
        slong n = 2 + n_randint(state, n_randint(state, 10) == 0 ? 400 : 150);
        int expect, got;

        nmod_poly_init(f, p);
        nmod_poly_init(g, p);

        switch (n_randint(state, 4))
        {
            case 0:
                /* random, mostly reducible, not necessarily squarefree or
                   monic */
                do
                    nmod_poly_randtest(f, state, n + 1);
                while (f->length < 2);
                break;
            case 1:
                /* irreducible */
                nmod_poly_randtest_monic_irreducible(f, state, n + 1);
                break;
            default:
                /* product of two irreducibles, both of large degree as a
                   rule (no small factors for the cheap filters to find) */
                {
                    slong d = 1 + n_randint(state, n / 2 + 1);
                    nmod_poly_randtest_monic_irreducible(f, state, d + 1);
                    nmod_poly_randtest_monic_irreducible(g, state, n - d + 1);
                    nmod_poly_mul(f, f, g);
                    nmod_poly_scalar_mul_nmod(f, f, 1 + n_randint(state, p - 1));
                }
                break;
        }

        expect = _is_irreducible_cz(f);

        got = nmod_poly_is_irreducible(f);
        if (got != expect)
        {
            flint_printf("FAIL (nmod_poly_is_irreducible)\n");
            flint_printf("p = %wu, f = ", p); nmod_poly_print(f);
            flint_printf("\ngot %d, expected %d\n", got, expect);
            fflush(stdout);
            flint_abort();
        }

        if (f->length > 2 && nmod_poly_is_squarefree(f))
        {
            got = _nmod_poly_is_irreducible_berlekamp_u8(f);
            if (got != expect)
            {
                flint_printf("FAIL (_nmod_poly_is_irreducible_berlekamp_u8)\n");
                flint_printf("p = %wu, f = ", p); nmod_poly_print(f);
                flint_printf("\ngot %d, expected %d\n", got, expect);
                fflush(stdout);
                flint_abort();
            }
        }

        nmod_poly_clear(f);
        nmod_poly_clear(g);
    }

    TEST_FUNCTION_END(state);
}
