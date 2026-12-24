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
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* x += sign * r exactly */
static void
_arf_addmul_mag(arf_t x, const mag_t r, int sign)
{
    arf_t t;
    arf_init(t);
    arf_set_mag(t, r);
    if (sign < 0)
        arf_neg(t, t);
    arf_add(x, x, t, ARF_PREC_EXACT, ARF_RND_DOWN);
    arf_clear(t);
}

TEST_FUNCTION_START(acb_hypgeom_gamma_bsgs, state)
{
    slong iter;

    for (iter = 0; iter < 500 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t x, y, z;
        slong prec, acc1, acc2;
        int kind, ok;

        prec = 2 + n_randint(state, n_randint(state, 4) ? 500 : 3000);
        kind = n_randint(state, 3);

        acb_init(x);
        acb_init(y);
        acb_init(z);

        arb_urandom(acb_realref(x), state, prec);
        arb_urandom(acb_imagref(x), state, prec);

        switch (n_randint(state, 6))
        {
            case 0:
                arb_add_ui(acb_realref(x), acb_realref(x), 1, prec);
                break;
            case 1:
                arb_mul_ui(acb_realref(x), acb_realref(x), 1 + n_randint(state, 200), prec);
                break;
            case 2:
                arb_mul_ui(acb_realref(x), acb_realref(x), 1 + n_randint(state, 200), prec);
                arb_neg(acb_realref(x), acb_realref(x));
                break;
            case 3:
                /* near a pole */
                arb_mul_2exp_si(acb_realref(x), acb_realref(x), -(slong) n_randint(state, 100));
                arb_add_si(acb_realref(x), acb_realref(x), (slong) n_randint(state, 30) - 25, prec + 300);
                break;
            case 4:
                arb_mul_2exp_si(acb_realref(x), acb_realref(x), n_randint(state, 20));
                break;
            default:
                arb_randtest(acb_realref(x), state, prec, 1 + n_randint(state, 10));
        }

        switch (n_randint(state, 4))
        {
            case 0:
                arb_mul_2exp_si(acb_imagref(x), acb_imagref(x), -(slong) n_randint(state, 100));
                break;
            case 1:
                arb_mul_ui(acb_imagref(x), acb_imagref(x), 1 + n_randint(state, 100), prec);
                break;
            case 2:
                arb_zero(acb_imagref(x));
                if (n_randint(state, 2))
                    mag_set_ui_2exp_si(arb_radref(acb_imagref(x)), 1, -prec - (slong) n_randint(state, 20));
                break;
            default:
                arb_mul_ui(acb_imagref(x), acb_imagref(x), 1 + n_randint(state, 4), prec);
        }

        if (n_randint(state, 2))
            arb_neg(acb_imagref(x), acb_imagref(x));

        if (n_randint(state, 2))
        {
            mag_set_ui_2exp_si(arb_radref(acb_realref(x)), 1, -prec - (slong) n_randint(state, 20));
            mag_set_ui_2exp_si(arb_radref(acb_imagref(x)), 1, -prec - (slong) n_randint(state, 20));
        }
        else if (n_randint(state, 4) == 0)
        {
            mag_set_ui_2exp_si(arb_radref(acb_realref(x)), 1, -(slong) n_randint(state, 20));
        }

        ok = _acb_hypgeom_gamma_bsgs(y, x, kind, prec);

        if (ok)
        {
            if (kind == 0)
                acb_hypgeom_gamma(z, x, prec);
            else if (kind == 1)
                acb_hypgeom_rgamma(z, x, prec);
            else
                acb_hypgeom_lgamma(z, x, prec);

            if (!acb_overlaps(y, z))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("kind = %d, prec = %wd\n\n", kind, prec);
                flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); acb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); acb_printn(z, 100, 0); flint_printf("\n\n");
                flint_abort();
            }

            /* the value at a corner of the ball (detects a wrong branch
               or a propagated error that crosses a branch cut) */
            if (kind == 2)
            {
                acb_t c;
                acb_init(c);
                acb_get_mid(c, x);
                _arf_addmul_mag(arb_midref(acb_realref(c)), arb_radref(acb_realref(x)), 1);
                _arf_addmul_mag(arb_midref(acb_imagref(c)), arb_radref(acb_imagref(x)),
                    n_randint(state, 2) ? 1 : -1);
                acb_hypgeom_lgamma(c, c, prec + 10);

                if (!acb_overlaps(y, c))
                {
                    flint_printf("FAIL: corner\n\n");
                    flint_printf("prec = %wd\n\n", prec);
                    flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                    flint_printf("y = "); acb_printn(y, 100, 0); flint_printf("\n\n");
                    flint_printf("c = "); acb_printn(c, 100, 0); flint_printf("\n\n");
                    flint_abort();
                }

                acb_clear(c);
            }

            acc1 = acb_rel_accuracy_bits(y);
            acc2 = FLINT_MIN(acb_rel_accuracy_bits(z), prec);

            /* only where the rising factorial is short (as in the
               dispatch from acb_hypgeom_gamma); long ones at low
               precision lose accuracy to the wrapping effect of complex
               multiplication in rectangular splitting */
            if (acc2 > 0 && acc1 < acc2 - 15 &&
                arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), 10) < 0)
            {
                flint_printf("FAIL: accuracy\n\n");
                flint_printf("kind = %d, prec = %wd, acc1 = %wd, acc2 = %wd\n\n", kind, prec, acc1, acc2);
                flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); acb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); acb_printn(z, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }
        else if (kind != 2 && acb_is_finite(x) &&
            arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), 20) < 0 &&
            arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), 20) < 0 &&
            mag_cmp_2exp_si(arb_radref(acb_realref(x)), -29) < 0 &&
            mag_cmp_2exp_si(arb_radref(acb_imagref(x)), -29) < 0 &&
            (acb_hypgeom_gamma(z, x, prec), acb_rel_accuracy_bits(z) > 10))
        {
            flint_printf("FAIL: not applicable\n\n");
            flint_printf("kind = %d, prec = %wd\n\n", kind, prec);
            flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* the public function, with fallback */
        if (kind == 0 && n_randint(state, 4) == 0)
        {
            acb_hypgeom_gamma_bsgs(y, x, prec);
            acb_hypgeom_gamma(z, x, prec);

            if (!acb_overlaps(y, z))
            {
                flint_printf("FAIL: overlap (acb_hypgeom_gamma_bsgs)\n\n");
                flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); acb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); acb_printn(z, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(x);
        acb_clear(y);
        acb_clear(z);
    }

    TEST_FUNCTION_END(state);
}
