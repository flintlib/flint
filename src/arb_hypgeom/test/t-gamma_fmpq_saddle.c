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
#include "thread_support.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

TEST_FUNCTION_START(arb_hypgeom_gamma_fmpq_saddle, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t r, s;
        fmpq_t q;
        slong prec, accuracy;
        double xmin;
        int method, ok;

        prec = 32 + n_randint(state, 1 << n_randint(state, 12));

        arb_init(r);
        arb_init(s);
        fmpq_init(q);

        /* x = a/b with b up to 2^(1..64), x from about prec to huge */
        fmpz_randtest_not_zero(fmpq_denref(q), state, 1 + n_randint(state, 64));
        fmpz_abs(fmpq_denref(q), fmpq_denref(q));
        switch (n_randint(state, 3))
        {
            case 0:
                fmpz_set_ui(fmpq_numref(q), 1 + n_randint(state, 40 * prec));
                break;
            case 1:
                fmpz_set_ui(fmpq_numref(q), 20 * prec + n_randint(state, 1000 * prec));
                break;
            default:
                fmpz_randtest_unsigned(fmpq_numref(q), state, 2 + n_randint(state, 100));
                fmpz_add_ui(fmpq_numref(q), fmpq_numref(q), 1);
        }
        fmpz_mul(fmpq_numref(q), fmpq_numref(q), fmpq_denref(q));
        fmpz_add_ui(fmpq_numref(q), fmpq_numref(q), n_randint(state, 1000));
        fmpq_canonicalise(q);

        method = n_randint(state, 2) ? 3 : 1;
        xmin = (method == 3) ? 20.0 * (prec + 20) + 200 : 6.0 * (prec + 20) + 200;
        if (n_randint(state, 2))
            xmin *= 1.0 + n_randint(state, 4);

        if (n_randint(state, 8) == 0)
            flint_set_num_threads(1 + n_randint(state, 3));

        ok = _arb_hypgeom_gamma_fmpq_saddle(r, q, prec, method, xmin);

        flint_set_num_threads(1);

        if (!ok)
        {
            flint_printf("FAIL: not applicable\n\n");
            flint_printf("prec = %wd, method = %d, xmin = %g\n", prec, method, xmin);
            flint_printf("q = "); fmpq_print(q); flint_printf("\n\n");
            flint_abort();
        }

        arb_set_fmpq(s, q, prec + 10 + fmpz_bits(fmpq_numref(q)));
        arb_hypgeom_gamma(s, s, prec);

        if (!arb_overlaps(r, s))
        {
            flint_printf("FAIL: containment\n\n");
            flint_printf("prec = %wd, method = %d, xmin = %g\n", prec, method, xmin);
            flint_printf("q = "); fmpq_print(q); flint_printf("\n\n");
            flint_printf("r = "); arb_printd(r, prec / 3.33); flint_printf("\n\n");
            flint_printf("s = "); arb_printd(s, prec / 3.33); flint_printf("\n\n");
            flint_abort();
        }

        accuracy = arb_rel_accuracy_bits(r);

        if (accuracy < prec - 6)
        {
            flint_printf("FAIL: poor accuracy\n\n");
            flint_printf("prec = %wd, method = %d, xmin = %g, accuracy = %wd\n",
                prec, method, xmin, accuracy);
            flint_printf("q = "); fmpq_print(q); flint_printf("\n\n");
            flint_printf("r = "); arb_printd(r, prec / 3.33); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(r);
        arb_clear(s);
        fmpq_clear(q);
    }

    /* the dispatch of arb_hypgeom_gamma_fmpq at a precision where the
       saddle-point series is used */
    for (iter = 0; iter < (slong) (2 * 0.1 * flint_test_multiplier()) + 1; iter++)
    {
        arb_t r, s;
        fmpq_t q;
        slong prec = 160000 + n_randint(state, 20000);

        arb_init(r);
        arb_init(s);
        fmpq_init(q);

        fmpz_set_ui(fmpq_denref(q), 1 + n_randint(state, 100));
        fmpz_set_ui(fmpq_numref(q), (60 + n_randint(state, 1000)) * (ulong) prec);
        fmpz_mul(fmpq_numref(q), fmpq_numref(q), fmpq_denref(q));
        fmpz_add_ui(fmpq_numref(q), fmpq_numref(q), n_randint(state, 100));
        fmpq_canonicalise(q);

        arb_hypgeom_gamma_fmpq(r, q, prec);
        arb_set_fmpq(s, q, prec + 30 + fmpz_bits(fmpq_numref(q)));
        arb_hypgeom_gamma(s, s, prec + 30);

        if (!arb_overlaps(r, s) || arb_rel_accuracy_bits(r) < prec - 6)
        {
            flint_printf("FAIL: dispatch\n\n");
            flint_printf("prec = %wd\n", prec);
            flint_printf("q = "); fmpq_print(q); flint_printf("\n\n");
            flint_abort();
        }

        /* log Gamma by the saddle-point series for Gamma* */
        arb_log(s, r, prec);
        arb_hypgeom_lgamma_fmpq(r, q, prec);

        if (!arb_overlaps(r, s) || arb_rel_accuracy_bits(r) < prec - 6)
        {
            flint_printf("FAIL: lgamma dispatch\n\n");
            flint_printf("prec = %wd\n", prec);
            flint_printf("q = "); fmpq_print(q); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(r);
        arb_clear(s);
        fmpq_clear(q);
    }

    TEST_FUNCTION_END(state);
}
