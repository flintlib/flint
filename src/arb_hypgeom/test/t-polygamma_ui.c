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
#include "acb.h"
#include "arb_hypgeom.h"

TEST_FUNCTION_START(arb_hypgeom_polygamma_ui, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t x, y, f;
        acb_t s, z;
        ulong m;
        slong prec;

        prec = 2 + n_randint(state, n_randint(state, 10) == 0 ? 2000 : 300);
        m = 1 + n_randint(state, n_randint(state, 4) == 0 ? 60 : 6);

        arb_init(x);
        arb_init(y);
        arb_init(f);
        acb_init(s);
        acb_init(z);

        arb_randtest(x, state, 1 + n_randint(state, 1000), 1 + n_randint(state, 12));
        if (n_randint(state, 2))
            arb_get_mid_arb(x, x);

        arb_hypgeom_polygamma_ui(y, m, x, prec);

        /* psi^(m)(x) = (-1)^(m+1) m! zeta(m+1, x) */
        acb_set_ui(s, m + 1);
        acb_set_arb(z, x);
        acb_hurwitz_zeta(z, s, z, prec + 20);
        arb_fac_ui(f, m, prec + 20);
        arb_mul(acb_realref(z), acb_realref(z), f, prec + 20);
        if (m % 2 == 0)
            arb_neg(acb_realref(z), acb_realref(z));

        if (!arb_overlaps(y, acb_realref(z)))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("prec = %wd, m = %wu\n\n", prec, m);
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(acb_realref(z), 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        if (arb_is_exact(x) && arb_is_positive(x) && arf_cmpabs_2exp_si(arb_midref(x), 20) < 0 &&
            arf_cmpabs_2exp_si(arb_midref(x), -20) > 0 && prec >= 20 &&
            arb_rel_accuracy_bits(y) < prec - 20)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("prec = %wd, m = %wu, acc = %wd\n\n", prec, m, arb_rel_accuracy_bits(y));
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(x);
        arb_clear(y);
        arb_clear(f);
        acb_clear(s);
        acb_clear(z);
    }

    TEST_FUNCTION_END(state);
}
