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

TEST_FUNCTION_START(arb_hypgeom_gamma_bsgs, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t x, y, z;
        slong prec, acc1, acc2;
        int kind, ok;

        prec = 2 + n_randint(state, n_randint(state, 4) ? 500 : 4000);
        kind = n_randint(state, 3);

        arb_init(x);
        arb_init(y);
        arb_init(z);

        arb_urandom(x, state, prec);

        switch (n_randint(state, 7))
        {
            case 0:
                arb_add_ui(x, x, 1, prec);
                break;
            case 1:
                arb_mul_ui(x, x, 1 + n_randint(state, 200), prec);
                break;
            case 2:
                arb_mul_ui(x, x, 1 + n_randint(state, 200), prec);
                arb_neg(x, x);
                break;
            case 3:
                /* tiny */
                arb_mul_2exp_si(x, x, -(slong) n_randint(state, 200));
                if (n_randint(state, 2))
                    arb_neg(x, x);
                break;
            case 4:
                /* near a pole or near 1, 2 */
                arb_mul_2exp_si(x, x, -(slong) n_randint(state, 200));
                arb_add_si(x, x, (slong) n_randint(state, 30) - 25, prec + 300);
                break;
            case 5:
                /* large (the cost grows linearly with x, so mostly up to
                   2^20; from 2^24 on, the algorithm declines) */
                if (n_randint(state, 8) == 0)
                {
                    arb_add_ui(x, x, 1, prec);
                    arb_mul_2exp_si(x, x, 24 + n_randint(state, 6));
                }
                else
                {
                    arb_mul_2exp_si(x, x, n_randint(state, 21));
                }
                break;
            default:
                arb_randtest(x, state, prec, 1 + n_randint(state, 10));
        }

        if (n_randint(state, 2))
            mag_set_ui_2exp_si(arb_radref(x), 1, -prec - (slong) n_randint(state, 20));
        else if (n_randint(state, 4) == 0)
            mag_set_ui_2exp_si(arb_radref(x), 1, -(slong) n_randint(state, 20));

        ok = _arb_hypgeom_gamma_bsgs(y, x, kind, prec);

        if (ok)
        {
            if (kind == 0)
                arb_hypgeom_gamma(z, x, prec);
            else if (kind == 1)
                arb_hypgeom_rgamma(z, x, prec);
            else
                arb_hypgeom_lgamma(z, x, prec);

            if (!arb_overlaps(y, z))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("kind = %d, prec = %wd\n\n", kind, prec);
                flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
                flint_abort();
            }

            acc1 = arb_rel_accuracy_bits(y);
            acc2 = FLINT_MIN(arb_rel_accuracy_bits(z), prec);

            /* near the zeros of log Gamma at 1 and 2, the error of
               _arb_hypgeom_gamma_bsgs is absolute (arb_hypgeom_lgamma
               raises the precision there) */
            if (kind == 2 && acc2 > 0)
            {
                arf_t t;
                arf_init(t);
                arf_sub_ui(t, arb_midref(x), arf_cmp_d(arb_midref(x), 1.5) < 0 ? 1 : 2,
                    ARF_PREC_EXACT, ARF_RND_DOWN);
                if (arf_is_zero(t))
                    acc2 = 0;
                else if (arf_cmpabs_2exp_si(t, -2) < 0)
                    acc2 += arf_abs_bound_lt_2exp_si(t);
                arf_clear(t);
            }

            if (acc2 > 0 && acc1 < acc2 - 10)
            {
                flint_printf("FAIL: accuracy\n\n");
                flint_printf("kind = %d, prec = %wd, acc1 = %wd, acc2 = %wd\n\n", kind, prec, acc1, acc2);
                flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }
        else if (arb_is_finite(x) && arf_cmpabs_2exp_si(arb_midref(x), 20) < 0 &&
            mag_cmp_2exp_si(arb_radref(x), -29) < 0 && (kind != 2 || arb_is_positive(x)))
        {
            flint_printf("FAIL: not applicable\n\n");
            flint_printf("kind = %d, prec = %wd\n\n", kind, prec);
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* the public function, with fallback */
        if (kind == 0 && n_randint(state, 4) == 0)
        {
            arb_hypgeom_gamma_bsgs(y, x, prec);
            arb_hypgeom_gamma(z, x, prec);

            if (!arb_overlaps(y, z))
            {
                flint_printf("FAIL: overlap (arb_hypgeom_gamma_bsgs)\n\n");
                flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        arb_clear(x);
        arb_clear(y);
        arb_clear(z);
    }

    TEST_FUNCTION_END(state);
}
