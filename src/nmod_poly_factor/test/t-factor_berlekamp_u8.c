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

TEST_FUNCTION_START(nmod_poly_factor_berlekamp_u8, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        static const ulong primes[11] = {2, 3, 5, 7, 11, 13, 17, 31, 61, 101, 127};
        ulong p = primes[n_randint(state, 11)];
        nmod_poly_t f, g, prod;
        nmod_poly_factor_t F, G;
        slong i, r;

        nmod_poly_init(f, p);
        nmod_poly_init(g, p);
        nmod_poly_init(prod, p);
        nmod_poly_factor_init(F);
        nmod_poly_factor_init(G);

        switch (n_randint(state, 5))
        {
            case 0:
                /* small random squarefree, including degree < p */
                do
                    nmod_poly_randtest_monic(f, state, 3 + n_randint(state, 20));
                while (!nmod_poly_is_squarefree(f));
                break;
            case 1:
                /* larger random squarefree (occasionally large enough for
                   the recursive LU) */
                do
                    nmod_poly_randtest_monic(f, state,
                        3 + n_randint(state, n_randint(state, 4) == 0 ? 400 : 120));
                while (!nmod_poly_is_squarefree(f));
                break;
            case 2:
                /* products of irreducibles of one or two moderate degrees
                   (the byte DDF stage, and the splitting of factors of
                   equal degree) */
                nmod_poly_one(f);
                {
                    slong d1 = 1 + n_randint(state, 12), d2 = 1 + n_randint(state, 30);
                    r = 2 + n_randint(state, 12);
                    for (i = 0; i < r; i++)
                    {
                        nmod_poly_randtest_monic_irreducible(g, state, 1 + (n_randint(state, 3) ? d1 : d2));
                        nmod_poly_mul(g, f, g);
                        if (nmod_poly_is_squarefree(g))
                            nmod_poly_swap(f, g);
                    }
                }
                if (f->length < 2)
                    nmod_poly_set_coeff_ui(f, 1, 1);
                break;
            default:
                /* products of many distinct small irreducibles */
                nmod_poly_one(f);
                r = 1 + n_randint(state, 60);
                for (i = 0; i < r; i++)
                {
                    nmod_poly_randtest_monic_irreducible(g, state, 2 + n_randint(state, 5));
                    nmod_poly_mul(g, f, g);
                    if (nmod_poly_is_squarefree(g))
                        nmod_poly_swap(f, g);
                }
                if (f->length < 3)
                    nmod_poly_set_coeff_ui(f, 2, 1);   /* x^2 + ... */
                if (!nmod_poly_is_squarefree(f))
                {
                    nmod_poly_zero(f);
                    nmod_poly_set_coeff_ui(f, 2, 1);
                    nmod_poly_set_coeff_ui(f, 1, 1);
                }
                break;
        }

        r = _nmod_poly_factor_berlekamp_u8(F, f, state);
        nmod_poly_factor_cantor_zassenhaus(G, f);

        if (r != F->num || r != G->num)
        {
            flint_printf("FAIL (number of factors)\n");
            flint_printf("p = %wu, f = ", p); nmod_poly_print(f);
            flint_printf("\nr = %wd, F->num = %wd, expected %wd\n", r, F->num, G->num);
            fflush(stdout);
            flint_abort();
        }

        nmod_poly_one(prod);
        for (i = 0; i < F->num; i++)
        {
            if (F->exp[i] != 1 || !nmod_poly_is_monic(F->p + i) ||
                !nmod_poly_is_irreducible(F->p + i))
            {
                flint_printf("FAIL (factor not monic irreducible)\n");
                flint_printf("p = %wu, f = ", p); nmod_poly_print(f);
                flint_printf("\n");
                fflush(stdout);
                flint_abort();
            }
            nmod_poly_mul(prod, prod, F->p + i);
        }

        if (!nmod_poly_equal(prod, f))
        {
            flint_printf("FAIL (product)\n");
            flint_printf("p = %wu, f = ", p); nmod_poly_print(f);
            flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        nmod_poly_clear(f);
        nmod_poly_clear(g);
        nmod_poly_clear(prod);
        nmod_poly_factor_clear(F);
        nmod_poly_factor_clear(G);
    }

    TEST_FUNCTION_END(state);
}
