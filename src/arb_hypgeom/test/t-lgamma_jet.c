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

/* [eps^j] log Gamma(x + eps) by an independent method: lgamma (j = 0),
   the complex digamma function (j = 1), Hurwitz zeta (j >= 2) */
static void
_lgamma_coeff_ref(arb_t res, const arb_t x, slong j, slong prec)
{
    if (j == 0)
    {
        arb_hypgeom_lgamma(res, x, prec);
    }
    else if (j == 1)
    {
        acb_t z;
        acb_init(z);
        acb_set_arb(z, x);
        /* not exactly real, so that acb_digamma uses its own algorithm */
        mag_set_ui_2exp_si(arb_radref(acb_imagref(z)), 1, -prec - 30);
        acb_digamma(z, z, prec);
        arb_set(res, acb_realref(z));
        acb_clear(z);
    }
    else
    {
        /* (-1)^j zeta(j, x) / j */
        acb_t s, z;
        acb_init(s);
        acb_init(z);
        acb_set_si(s, j);
        acb_set_arb(z, x);
        acb_hurwitz_zeta(z, s, z, prec);
        arb_div_ui(res, acb_realref(z), j, prec);
        if (j & 1)
            arb_neg(res, res);
        acb_clear(s);
        acb_clear(z);
    }
}

TEST_FUNCTION_START(arb_hypgeom_lgamma_jet, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t x, y, t;
        arb_ptr r1, r2;
        slong prec, j0, len, i, k;

        prec = 2 + n_randint(state, n_randint(state, 10) == 0 ? 2000 : 300);
        j0 = n_randint(state, 6);
        len = 1 + n_randint(state, 6);

        arb_init(x);
        arb_init(y);
        arb_init(t);
        r1 = _arb_vec_init(len);
        r2 = _arb_vec_init(len);

        switch (n_randint(state, 4))
        {
            case 0:
                arb_randtest(x, state, 1 + n_randint(state, 1000), 4);
                break;
            case 1:
                arb_randtest(x, state, 1 + n_randint(state, 1000), 12);
                arb_abs(x, x);
                break;
            case 2:
                arb_set_si(x, (slong) n_randint(state, 100) - 50);
                arb_set_d(t, (n_randint(state, 1000) + 1) / 1001.0);
                arb_add(x, x, t, prec);
                break;
            default:
                arb_randtest(x, state, 1 + n_randint(state, 1000), 60);
        }

        arb_hypgeom_lgamma_jet(r1, x, j0, len, prec);

        for (i = 0; i < len; i++)
        {
            if (j0 + i == 0 && !arb_is_positive(x))
                continue;

            _lgamma_coeff_ref(y, x, j0 + i, prec + 20);

            if (!arb_overlaps(r1 + i, y))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd\n\n", prec, j0, len, i);
                flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("r1 = "); arb_printn(r1 + i, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* individual coefficients agree with the jet */
        i = n_randint(state, len);
        arb_hypgeom_lgamma_jet(r2, x, j0 + i, 1, prec + n_randint(state, 30));

        if (!arb_overlaps(r1 + i, r2))
        {
            flint_printf("FAIL: single coefficient\n\n");
            flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd\n\n", prec, j0, len, i);
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("r1 = "); arb_printn(r1 + i, 100, 0); flint_printf("\n\n");
            flint_printf("r2 = "); arb_printn(r2, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* aliasing of x with an entry of the output */
        i = n_randint(state, len);
        for (k = 0; k < len; k++)
            arb_randtest(r2 + k, state, 1 + n_randint(state, 100), 10);
        arb_set(r2 + i, x);
        arb_hypgeom_lgamma_jet(r2, r2 + i, j0, len, prec);

        if (!_arb_vec_equal(r1, r2, len))
        {
            flint_printf("FAIL: aliasing\n\n");
            flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd\n\n", prec, j0, len, i);
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* accuracy for exact positive input */
        if (arb_is_exact(x) && arf_cmp_si(arb_midref(x), 1) > 0 && arf_cmpabs_2exp_si(arb_midref(x), 20) < 0 && prec >= 20)
        {
            for (i = 0; i < len; i++)
            {
                /* log Gamma and digamma have zeros at x = 2 and x = 1.46... */
                if (j0 + i <= 1 && arf_cmpabs_2exp_si(arb_midref(r1 + i), -6) < 0)
                    continue;

                if (arb_rel_accuracy_bits(r1 + i) < prec - 20 - 2 * (j0 + i) && !arb_contains_zero(r1 + i))
                {
                    flint_printf("FAIL: accuracy\n\n");
                    flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd, acc = %wd\n\n", prec, j0, len, i, arb_rel_accuracy_bits(r1 + i));
                    flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                    flint_printf("r1 = "); arb_printn(r1 + i, 100, 0); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        arb_clear(x);
        arb_clear(y);
        arb_clear(t);
        _arb_vec_clear(r1, len);
        _arb_vec_clear(r2, len);
    }

    TEST_FUNCTION_END(state);
}
