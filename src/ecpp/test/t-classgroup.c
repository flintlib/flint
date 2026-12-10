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
#include "ecpp/impl.h"

/* group axioms for the composition of reduced forms, and the class number */
TEST_FUNCTION_START(ecpp_classgroup, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        const ecpp_disc_struct * tab;
        slong len, D, i, j, k, a, b, c;
        ecpp_clgrp_t G;

        len = ecpp_disc_table(&tab, 20000);
        D = tab[n_randint(state, len)].D;

        ecpp_clgrp_init(G, D);

        if (G->h != ecpp_class_number(D))
            TEST_FUNCTION_FAIL("D = %wd, h = %wd\n", D, G->h);

        for (k = 0; k < 10; k++)
        {
            i = n_randint(state, G->h);
            j = n_randint(state, G->h);
            a = n_randint(state, G->h);
            b = ecpp_clgrp_mul(G, ecpp_clgrp_mul(G, i, j), a);
            c = ecpp_clgrp_mul(G, i, ecpp_clgrp_mul(G, j, a));
            if (b != c)
                TEST_FUNCTION_FAIL("associativity, D = %wd\n", D);
            if (ecpp_clgrp_mul(G, i, j) != ecpp_clgrp_mul(G, j, i))
                TEST_FUNCTION_FAIL("commutativity, D = %wd\n", D);
            if (ecpp_clgrp_mul(G, i, 0) != i)
                TEST_FUNCTION_FAIL("identity, D = %wd\n", D);
            if (ecpp_clgrp_mul(G, i, ecpp_clgrp_inv(G, i)) != 0)
                TEST_FUNCTION_FAIL("inverse, D = %wd\n", D);
            /* genus characters are homomorphisms */
            for (a = 0; a < 3; a++)
            {
                slong pd = ecpp_prime_disc(n_randint(state, 20));
                /* pd must be a prime discriminant factor: D / pd = 1 mod 4 */
                if (D % pd == 0 && (((D / pd) % 4 + 4) % 4) == 1 && ecpp_qf_genus_char(G->forms + ecpp_clgrp_mul(G, i, j), pd) !=
                    ecpp_qf_genus_char(G->forms + i, pd) * ecpp_qf_genus_char(G->forms + j, pd))
                    TEST_FUNCTION_FAIL("genus character %wd, D = %wd\n", pd, D);
            }
        }

        ecpp_clgrp_clear(G);
    }

    TEST_FUNCTION_END(state);
}
