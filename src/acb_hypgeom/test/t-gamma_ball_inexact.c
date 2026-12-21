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

/* Inexact complex input to the gamma function and its relatives: the
   output must contain the function values at points of the input ball
   (corners and random interior points of the rectangle). */

static void
_eval(acb_ptr res, int which, ulong n, const acb_t x, slong len, slong prec)
{
    switch (which)
    {
        case 0:
            acb_hypgeom_gamma(res, x, prec);
            break;
        case 1:
            acb_hypgeom_rgamma(res, x, prec);
            break;
        case 2:
            acb_hypgeom_lgamma(res, x, prec);
            break;
        case 3:
            acb_digamma(res, x, prec);
            break;
        case 4:
            acb_hypgeom_polygamma_ui(res, n, x, prec);
            break;
        default:
            acb_hypgeom_lgamma_jet(res, x, n, len, prec);
    }
}

static void
_sample_arb(arb_t y, const arb_t x, flint_rand_t state, slong i)
{
    arf_t t;
    arf_init(t);
    arf_set_mag(t, arb_radref(x));

    if (i == 0)
        arf_add(arb_midref(y), arb_midref(x), t, ARF_PREC_EXACT, ARF_RND_DOWN);
    else if (i == 1)
        arf_sub(arb_midref(y), arb_midref(x), t, ARF_PREC_EXACT, ARF_RND_DOWN);
    else
    {
        slong k = (slong) n_randint(state, 2049) - 1024;
        arf_mul_si(t, t, k, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_mul_2exp_si(t, t, -10);
        arf_add(arb_midref(y), arb_midref(x), t, ARF_PREC_EXACT, ARF_RND_DOWN);
    }

    mag_zero(arb_radref(y));
    arf_clear(t);
}

TEST_FUNCTION_START(acb_hypgeom_gamma_ball_inexact, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t x, y;
        arb_t t;
        acb_ptr r1, r2;
        slong prec, len, i, j, rexp;
        ulong n;
        int which;

        prec = 2 + n_randint(state, n_randint(state, 10) == 0 ? 1000 : 200);
        which = n_randint(state, 6);
        n = (which == 4) ? 1 + n_randint(state, 5) : (which == 5) ? n_randint(state, 4) : 0;
        len = (which == 5) ? 1 + n_randint(state, 4) : 1;

        acb_init(x);
        acb_init(y);
        arb_init(t);
        r1 = _acb_vec_init(len);
        r2 = _acb_vec_init(len);

        /* midpoint */
        switch (n_randint(state, 5))
        {
            case 0:
                /* near the real line, including the branch cut of
                   log Gamma and the poles */
                arf_set_si(arb_midref(acb_realref(x)), (slong) n_randint(state, 80) - 60);
                arf_set_ui_2exp_si(arb_midref(t), n_randint(state, 1024), -10);
                arf_add(arb_midref(acb_realref(x)), arb_midref(acb_realref(x)), arb_midref(t), ARF_PREC_EXACT, ARF_RND_DOWN);
                arf_set_si_2exp_si(arb_midref(acb_imagref(x)), (slong) n_randint(state, 64) - 32, -(slong) n_randint(state, 20));
                break;
            case 1:
                /* moderate */
                arf_set_si_2exp_si(arb_midref(acb_realref(x)), (slong) n_randint(state, 2000) - 1000, -6);
                arf_set_si_2exp_si(arb_midref(acb_imagref(x)), (slong) n_randint(state, 2000) - 1000, -6);
                break;
            case 2:
                /* large imaginary part */
                arf_set_si_2exp_si(arb_midref(acb_realref(x)), (slong) n_randint(state, 200) - 100, -2);
                arf_set_si_2exp_si(arb_midref(acb_imagref(x)), 1 + n_randint(state, 1000), n_randint(state, 12));
                break;
            default:
                acb_randtest(y, state, 1 + n_randint(state, 300), 6);
                arf_set(arb_midref(acb_realref(x)), arb_midref(acb_realref(y)));
                arf_set(arb_midref(acb_imagref(x)), arb_midref(acb_imagref(y)));
        }

        /* radius */
        switch (n_randint(state, 5))
        {
            case 0:
                rexp = -prec - (slong) n_randint(state, 10);
                break;
            case 1:
                rexp = -prec / 2;
                break;
            case 2:
                rexp = -(slong) n_randint(state, 40);
                break;
            case 3:
                rexp = 2 - (slong) n_randint(state, 8);
                break;
            default:
                rexp = -(slong) n_randint(state, prec + 20);
        }

        mag_set_ui_2exp_si(arb_radref(acb_realref(x)), 1 + n_randint(state, 1000), rexp - 10);
        if (n_randint(state, 4) == 0)
            mag_zero(arb_radref(acb_imagref(x)));
        else
            mag_set_ui_2exp_si(arb_radref(acb_imagref(x)), 1 + n_randint(state, 1000), rexp - 10);

        _eval(r1, which, n, x, len, prec);

        for (i = 0; i < 9; i++)
        {
            _sample_arb(acb_realref(y), acb_realref(x), state, i % 3);
            _sample_arb(acb_imagref(y), acb_imagref(x), state, i / 3);

            if (arb_is_zero(acb_imagref(y)) && arf_is_int(arb_midref(acb_realref(y))) &&
                arf_sgn(arb_midref(acb_realref(y))) <= 0)
                continue;

            _eval(r2, which, n, y, len, prec + 30);

            for (j = 0; j < len; j++)
            {
                if (!acb_overlaps(r1 + j, r2 + j))
                {
                    flint_printf("FAIL: containment\n\n");
                    flint_printf("which = %d, n = %wu, prec = %wd, j = %wd\n\n", which, n, prec, j);
                    flint_printf("x = "); acb_printn(x, 100, 0); flint_printf("\n\n");
                    flint_printf("y = "); acb_printn(y, 100, 0); flint_printf("\n\n");
                    flint_printf("r1 = "); acb_printn(r1 + j, 100, 0); flint_printf("\n\n");
                    flint_printf("r2 = "); acb_printn(r2 + j, 100, 0); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        acb_clear(x);
        acb_clear(y);
        arb_clear(t);
        _acb_vec_clear(r1, len);
        _acb_vec_clear(r2, len);
    }

    TEST_FUNCTION_END(state);
}
