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
#include "ulong_extras.h"
#include "arb_hypgeom.h"

TEST_FUNCTION_START(arb_hypgeom_lgamma_fmpq, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t r, s, x;
        fmpq_t q;
        slong prec, acc;

        prec = 2 + n_randint(state, 1 << n_randint(state, 11));

        arb_init(r);
        arb_init(s);
        arb_init(x);
        fmpq_init(q);

        /* small, medium and huge x, with small or large denominators */
        fmpz_randtest_not_zero(fmpq_denref(q), state, 1 + n_randint(state, 40));
        fmpz_abs(fmpq_denref(q), fmpq_denref(q));
        switch (n_randint(state, 4))
        {
            case 0:
                fmpz_set_ui(fmpq_numref(q), n_randint(state, 5));
                fmpz_mul(fmpq_numref(q), fmpq_numref(q), fmpq_denref(q));
                fmpz_add_ui(fmpq_numref(q), fmpq_numref(q), n_randint(state, 3));
                break;
            case 1:
                fmpz_randtest_unsigned(fmpq_numref(q), state, 2 + n_randint(state, 40));
                break;
            case 2:
                fmpz_randtest_unsigned(fmpq_numref(q), state, 2 + n_randint(state, 300));
                break;
            default:
                fmpz_set_ui(fmpq_numref(q), 1 + n_randint(state, 1000));
                fmpz_mul(fmpq_numref(q), fmpq_numref(q), fmpq_denref(q));
        }
        if (n_randint(state, 8) == 0)
            fmpz_neg(fmpq_numref(q), fmpq_numref(q));
        fmpq_canonicalise(q);

        arb_hypgeom_lgamma_fmpq(r, q, prec);

        if (fmpq_sgn(q) <= 0)
        {
            if (arb_is_finite(r))
            {
                flint_printf("FAIL: x <= 0\n\n");
                fmpq_print(q); flint_printf("\n\n");
                flint_abort();
            }
        }
        else
        {
            /* reference: log Gamma of an inexact ball around x (avoiding
               the exact case, which calls arb_hypgeom_lgamma_fmpq) */
            slong wp = prec + 30 + fmpz_bits(fmpq_numref(q)) + fmpz_bits(fmpq_denref(q));
            arb_set_fmpq(x, q, wp);
            mag_add_ui_2exp_si(arb_radref(x), arb_radref(x), 1, -wp - 10 + (slong) fmpz_bits(fmpq_numref(q)) - (slong) fmpz_bits(fmpq_denref(q)));
            arb_hypgeom_lgamma(s, x, wp);

            if (!arb_overlaps(r, s))
            {
                flint_printf("FAIL: containment\n\n");
                flint_printf("prec = %wd\n", prec);
                flint_printf("q = "); fmpq_print(q); flint_printf("\n\n");
                flint_printf("r = "); arb_printd(r, prec / 3.33 + 1); flint_printf("\n\n");
                flint_printf("s = "); arb_printd(s, prec / 3.33 + 1); flint_printf("\n\n");
                flint_abort();
            }

            /* relative accuracy, also near the zeros at 1 and 2 (where
               the extra precision is limited to prec) */
            acc = arb_rel_accuracy_bits(r);
            if (arf_cmpabs_2exp_si(arb_midref(s), 4 - prec) > 0 && !arb_contains_si(s, 0)
                && acc < prec - 4)
            {
                flint_printf("FAIL: accuracy\n\n");
                flint_printf("prec = %wd, acc = %wd\n", prec, acc);
                flint_printf("q = "); fmpq_print(q); flint_printf("\n\n");
                flint_printf("r = "); arb_printd(r, prec / 3.33 + 1); flint_printf("\n\n");
                flint_abort();
            }

            /* consistency with arb_hypgeom_lgamma at an exact dyadic */
            if (fmpz_val2(fmpq_denref(q)) + 1 == (slong) fmpz_bits(fmpq_denref(q)))
            {
                arb_set_fmpq(x, q, wp);
                if (arb_is_exact(x))
                {
                    arb_hypgeom_lgamma(s, x, prec);
                    if (!arb_overlaps(r, s))
                    {
                        flint_printf("FAIL: dyadic\n\n");
                        flint_printf("q = "); fmpq_print(q); flint_printf("\n\n");
                        flint_abort();
                    }
                }
            }
        }

        arb_clear(r);
        arb_clear(s);
        arb_clear(x);
        fmpq_clear(q);
    }

    TEST_FUNCTION_END(state);
}
