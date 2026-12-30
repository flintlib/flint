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

/* [eps^j] log Gamma(x + eps), j >= 1, by an independent method: for
   j >= 2, Hurwitz zeta; for j = 1, the recurrence
   psi(x) = psi(x + N) - sum_(k<N) 1/(x + k) with a shift N that changes
   the parameters of the Stirling series */
static void
_lgamma_coeff_ref(acb_t res, const acb_t x, slong j, slong N, slong prec)
{
    if (j == 1)
    {
        acb_t t, u;
        slong k;
        acb_init(t);
        acb_init(u);
        acb_add_ui(t, x, N, prec);
        acb_hypgeom_lgamma_jet(res, t, 1, 1, prec);
        for (k = 0; k < N; k++)
        {
            acb_add_ui(t, x, k, prec);
            acb_inv(t, t, prec);
            acb_sub(res, res, t, prec);
        }
        acb_clear(t);
        acb_clear(u);
    }
    else
    {
        /* (-1)^j zeta(j, x) / j */
        acb_t s;
        acb_init(s);
        acb_set_si(s, j);
        acb_hurwitz_zeta(res, s, x, prec);
        acb_div_ui(res, res, j, prec);
        if (j & 1)
            acb_neg(res, res);
        acb_clear(s);
    }
}

TEST_FUNCTION_START(acb_hypgeom_lgamma_jet, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t x, y, t;
        acb_ptr r1, r2;
        slong prec, j0, len, i, k;

        prec = 2 + n_randint(state, n_randint(state, 10) == 0 ? 2000 : 300);
        j0 = n_randint(state, 6);
        len = 1 + n_randint(state, 6);

        acb_init(x);
        acb_init(y);
        acb_init(t);
        r1 = _acb_vec_init(len);
        r2 = _acb_vec_init(len);

        switch (n_randint(state, 5))
        {
            case 0:
                acb_randtest(x, state, 1 + n_randint(state, 1000), 4);
                break;
            case 1:
                acb_randtest(x, state, 1 + n_randint(state, 1000), 12);
                break;
            case 2:
                /* near a negative integer */
                acb_set_si(x, (slong) n_randint(state, 100) - 50);
                arb_set_d(acb_imagref(t), (n_randint(state, 1000) + 1) / 1001.0);
                arb_set_d(acb_realref(t), (n_randint(state, 1000) + 1) / 1001.0 - 0.5);
                arb_mul_2exp_si(acb_imagref(t), acb_imagref(t), -(slong) n_randint(state, 20));
                acb_add(x, x, t, prec);
                break;
            case 3:
                /* large imaginary part */
                acb_randtest(x, state, 1 + n_randint(state, 1000), 4);
                arb_mul_2exp_si(acb_imagref(x), acb_imagref(x), n_randint(state, 60));
                break;
            default:
                acb_randtest(x, state, 1 + n_randint(state, 1000), 60);
        }

        acb_hypgeom_lgamma_jet(r1, x, j0, len, prec);

        for (i = 0; i < len; i++)
        {
            if (j0 + i == 0)
            {
                acb_hypgeom_lgamma(y, x, prec + 20);
            }
            else
            {
                /* Hurwitz zeta is slow for huge x */
                if (arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), 40) > 0 ||
                    arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), 40) > 0)
                    continue;

                _lgamma_coeff_ref(y, x, j0 + i, 1 + n_randint(state, 30), prec + 20);
            }

            if (!acb_overlaps(r1 + i, y))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd\n\n", prec, j0, len, i);
                flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printn(r1 + i, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); acb_printn(y, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* individual coefficients agree with the jet */
        i = n_randint(state, len);
        acb_hypgeom_lgamma_jet(r2, x, j0 + i, 1, prec + n_randint(state, 30));

        if (!acb_overlaps(r1 + i, r2))
        {
            flint_printf("FAIL: single coefficient\n\n");
            flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd\n\n", prec, j0, len, i);
            flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("r1 = "); acb_printn(r1 + i, 100, 0); flint_printf("\n\n");
            flint_printf("r2 = "); acb_printn(r2, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* aliasing of x with an entry of the output */
        i = n_randint(state, len);
        for (k = 0; k < len; k++)
            acb_randtest(r2 + k, state, 1 + n_randint(state, 100), 10);
        acb_set(r2 + i, x);
        acb_hypgeom_lgamma_jet(r2, r2 + i, j0, len, prec);

        if (!_acb_vec_equal(r1, r2, len))
        {
            flint_printf("FAIL: aliasing\n\n");
            flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd\n\n", prec, j0, len, i);
            flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* polygamma */
        if (j0 + i >= 1)
        {
            acb_t s;
            acb_init(s);
            acb_set_ui(s, j0 + i - 1);
            acb_hypgeom_polygamma_ui(y, j0 + i - 1, x, prec);
            acb_polygamma(t, s, x, prec + 20);
            if (!acb_overlaps(y, t))
            {
                flint_printf("FAIL: polygamma\n\n");
                flint_printf("prec = %wd, m = %wd\n\n", prec, j0 + i - 1);
                flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                flint_printf("y = "); acb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("t = "); acb_printn(t, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
            acb_clear(s);
        }

        /* accuracy for exact input of moderate size */
        if (acb_is_exact(x) && arf_cmp_si(arb_midref(acb_realref(x)), 1) > 0 &&
            arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), 20) < 0 &&
            arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), 20) < 0 && prec >= 20)
        {
            for (i = 0; i < len; i++)
            {
                if (j0 + i <= 1)
                    continue;

                if (acb_rel_accuracy_bits(r1 + i) < prec - 20 - 2 * (j0 + i) && !acb_contains_zero(r1 + i))
                {
                    flint_printf("FAIL: accuracy\n\n");
                    flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd, acc = %wd\n\n", prec, j0, len, i, acb_rel_accuracy_bits(r1 + i));
                    flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                    flint_printf("r1 = "); acb_printn(r1 + i, 100, 0); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        acb_clear(x);
        acb_clear(y);
        acb_clear(t);
        _acb_vec_clear(r1, len);
        _acb_vec_clear(r2, len);
    }

    TEST_FUNCTION_END(state);
}
