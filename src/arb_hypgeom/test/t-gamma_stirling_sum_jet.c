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
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

TEST_FUNCTION_START(arb_hypgeom_gamma_stirling_sum_jet, state)
{
    slong iter;

    for (iter = 0; iter < 5000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t z, s1, s2;
        slong prec, N, K, j;

        prec = 2 + n_randint(state, 1500);
        N = n_randint(state, 300);
        K = n_randint(state, 20);
        j = n_randint(state, 12);

        arb_init(z);
        arb_init(s1);
        arb_init(s2);

        arb_randtest(z, state, prec, 10 + n_randint(state, 200));

        _arb_hypgeom_gamma_stirling_sum_horner_j(s1, z, j, N, prec);
        _arb_hypgeom_gamma_stirling_sum_improved_j(s2, z, j, N, K, prec);

        if (!arb_overlaps(s1, s2))
        {
            flint_printf("FAIL\n\n");
            flint_printf("j = %wd, N = %wd, K = %wd, prec = %wd\n\n", j, N, K, prec);
            flint_printf("z = "); arb_printn(z, 1000, 0); flint_printf("\n\n");
            flint_printf("s1 = "); arb_printn(s1, 1000, 0); flint_printf("\n\n");
            flint_printf("s2 = "); arb_printn(s2, 1000, 0); flint_printf("\n\n");
            flint_abort();
        }

        if (j == 0)
        {
            arb_hypgeom_gamma_stirling_sum_horner(s1, z, N, prec);

            if (!arb_overlaps(s1, s2))
            {
                flint_printf("FAIL (j = 0)\n\n");
                flint_printf("N = %wd, K = %wd, prec = %wd\n\n", N, K, prec);
                flint_printf("z = "); arb_printn(z, 1000, 0); flint_printf("\n\n");
                flint_printf("s1 = "); arb_printn(s1, 1000, 0); flint_printf("\n\n");
                flint_printf("s2 = "); arb_printn(s2, 1000, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        arb_clear(z);
        arb_clear(s1);
        arb_clear(s2);
    }

    TEST_FUNCTION_END(state);
}
