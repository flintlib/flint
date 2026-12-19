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
#include "acb.h"
#include "arb_hypgeom.h"

TEST_FUNCTION_START(arb_hypgeom_digamma_fmpq, state)
{
    slong iter;

    for (iter = 0; iter < 3000 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq_t q;
        arb_t y, t;
        acb_t z;
        slong prec;

        prec = 2 + n_randint(state, n_randint(state, 10) == 0 ? 3000 : 300);

        fmpq_init(q);
        arb_init(y);
        arb_init(t);
        acb_init(z);

        fmpz_set_si(fmpq_numref(q), (slong) n_randint(state, 4000) - 2000);
        fmpz_set_ui(fmpq_denref(q), 1 + n_randint(state, n_randint(state, 2) ? 12 : 200));
        fmpq_canonicalise(q);

        arb_hypgeom_digamma_fmpq(y, q, prec);

        /* the complex algorithm on a non-real ball containing q */
        arb_set_fmpq(acb_realref(z), q, prec + 60);
        mag_set_ui_2exp_si(arb_radref(acb_imagref(z)), 1, -prec - 80);
        acb_digamma(z, z, prec + 30);

        if (!arb_overlaps(y, acb_realref(z)))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("prec = %wd, q = ", prec); fmpq_print(q); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(acb_realref(z), 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        if (fmpq_sgn(q) > 0 && prec >= 20 && arb_rel_accuracy_bits(y) < prec - 8 &&
            arb_rel_accuracy_bits(acb_realref(z)) > prec + 8)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("prec = %wd, acc = %wd, q = ", prec, arb_rel_accuracy_bits(y)); fmpq_print(q); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        fmpq_clear(q);
        arb_clear(y);
        arb_clear(t);
        acb_clear(z);
    }

    TEST_FUNCTION_END(state);
}
