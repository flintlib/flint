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

TEST_FUNCTION_START(arb_hypgeom_gamma_saddle_bgs, state)
{
    slong iter;

    /* against the Stirling series */
    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t x, y, z, t;
        slong prec, acc1, acc2;
        int kind, ok;

        if (n_randint(state, 30) == 0)
            prec = 20000 + n_randint(state, 5000);   /* fixed-point products */
        else
            prec = 64 + n_randint(state, n_randint(state, 4) ? 500 : 3000);

        kind = n_randint(state, 3);

        arb_init(x);
        arb_init(y);
        arb_init(z);
        arb_init(t);

        arb_urandom(x, state, prec);
        arb_add_ui(x, x, 1, prec);
        arb_mul_ui(x, x, prec, prec);
        arb_mul_ui(x, x, 20 + n_randint(state, 2000), prec);
        if (n_randint(state, 4) == 0)
            arb_mul_2exp_si(x, x, n_randint(state, 30));

        if (n_randint(state, 2))
            mag_set_ui_2exp_si(arb_radref(x), 1, -prec - (slong) n_randint(state, 20));

        if (kind == 0)
            ok = arb_hypgeom_gamma_saddle_bgs(y, x, prec);
        else
            ok = _arb_hypgeom_gamma_saddle_bgs(y, x, kind, prec);

        if (ok)
        {
            if (kind == 0)
                arb_hypgeom_gamma_stirling(z, x, 0, prec);
            else if (kind == 1)
                arb_hypgeom_gamma_stirling(z, x, 1, prec);
            else
                arb_hypgeom_lgamma(z, x, prec);

            acc1 = arb_rel_accuracy_bits(y);
            acc2 = FLINT_MIN(arb_rel_accuracy_bits(z), prec);

            if (!arb_overlaps(y, z) || acc1 < acc2 - 10)
            {
                flint_printf("FAIL: kind = %d, prec = %wd, acc1 = %wd, acc2 = %wd\n\n",
                    kind, prec, acc1, acc2);
                flint_printf("x = "); arb_printn(x, 50, 0); flint_printf("\n\n");
                flint_printf("y = "); arb_printn(y, 50, 0); flint_printf("\n\n");
                flint_printf("z = "); arb_printn(z, 50, 0); flint_printf("\n\n");
                flint_abort();
            }
        }
        else if (arf_cmp_ui(arb_midref(x), 50 * prec) > 0)
        {
            flint_printf("FAIL: not applicable\n\n");
            flint_printf("prec = %wd, x = ", prec); arb_printn(x, 50, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(x);
        arb_clear(y);
        arb_clear(z);
        arb_clear(t);
    }

    /* Gamma* against the binary splitting with exact integer matrices */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t y, z;
        fmpq_t q;
        arf_t s;
        slong prec;
        int ok1, ok2;

        prec = 64 + n_randint(state, 2000);

        arb_init(y);
        arb_init(z);
        fmpq_init(q);
        arf_init(s);

        arf_set_ui(s, prec * (10 + n_randint(state, 1000)));
        arf_add_ui(s, s, n_randint(state, 1000), ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_mul_2exp_si(s, s, -(slong) n_randint(state, 8));
        arf_get_fmpq(q, s);

        ok1 = _arb_hypgeom_gamma_star_p3_bgs(y, s, prec);
        ok2 = _arb_hypgeom_gamma_star_fmpq_p3(z, q, prec);

        if (ok1 != ok2 || (ok1 && (!arb_overlaps(y, z) ||
            arb_rel_accuracy_bits(y) < prec - 4)))
        {
            flint_printf("FAIL: Gamma*\n\n");
            flint_printf("prec = %wd, ok1 = %d, ok2 = %d, s = ", prec, ok1, ok2);
            arf_printd(s, 30); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 50, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 50, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(y);
        arb_clear(z);
        fmpq_clear(q);
        arf_clear(s);
    }

    TEST_FUNCTION_END(state);
}
