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
#include "fmpq.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

TEST_FUNCTION_START(arb_hypgeom_digamma_fmpq_saddle, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq_t q;
        arb_t y, z, t;
        slong prec;
        int ok;

        prec = 2 + n_randint(state, n_randint(state, 10) == 0 ? 6000 : 500);

        fmpq_init(q);
        arb_init(y);
        arb_init(z);
        arb_init(t);

        /* x around 2^k (k up to 40) times prec, or tiny */
        fmpz_randtest_unsigned(fmpq_numref(q), state, 2 + n_randint(state, 40));
        fmpz_mul_ui(fmpq_numref(q), fmpq_numref(q), 1 + n_randint(state, 30) * prec);
        fmpz_set_ui(fmpq_denref(q), 1 + n_randint(state, n_randint(state, 2) ? 12 : 100000));
        fmpq_canonicalise(q);

        ok = _arb_hypgeom_digamma_fmpq_saddle(y, q, prec);

        if (ok)
        {
            arb_set_fmpq(t, q, prec + 50);
            arb_digamma(z, t, prec + 30);

            if (!arb_overlaps(y, z) ||
                arb_rel_accuracy_bits(y) < prec - 2)
            {
                flint_printf("FAIL\n\n");
                flint_printf("prec = %wd, q = ", prec); fmpq_print(q); flint_printf("\n\n");
                flint_printf("y = "); arb_printd(y, 50); flint_printf("\n\n");
                flint_printf("z = "); arb_printd(z, 50); flint_printf("\n\n");
                flint_abort();
            }
        }

        fmpq_clear(q);
        arb_clear(y);
        arb_clear(z);
        arb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
