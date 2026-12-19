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

/* Inexact input to the gamma function and its relatives: the output
   must contain the function values at points of the input ball (the
   endpoints and random interior points), and for moderately narrow balls
   on the positive real line the propagated error must be close to
   optimal. */

static void
_eval(arb_ptr res, int which, ulong n, const arb_t x, slong len, slong prec)
{
    switch (which)
    {
        case 0:
            arb_hypgeom_gamma(res, x, prec);
            break;
        case 1:
            arb_hypgeom_rgamma(res, x, prec);
            break;
        case 2:
            arb_hypgeom_lgamma(res, x, prec);
            break;
        case 3:
            arb_digamma(res, x, prec);
            break;
        case 4:
            arb_hypgeom_polygamma_ui(res, n, x, prec);
            break;
        default:
            arb_hypgeom_lgamma_jet(res, x, n, len, prec);
    }
}

/* a point of the ball x: an endpoint or a random interior point */
static void
_sample(arb_t y, const arb_t x, flint_rand_t state, slong i)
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
        /* t * u with u = k / 2^10, |k| <= 2^10 */
        slong k = (slong) n_randint(state, 2049) - 1024;
        arf_mul_si(t, t, k, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_mul_2exp_si(t, t, -10);
        arf_add(arb_midref(y), arb_midref(x), t, ARF_PREC_EXACT, ARF_RND_DOWN);
    }

    mag_zero(arb_radref(y));
    arf_clear(t);
}

TEST_FUNCTION_START(arb_hypgeom_gamma_ball_inexact, state)
{
    slong iter;

    for (iter = 0; iter < 3000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t x, y, t;
        arb_ptr r1, r2;
        slong prec, len, i, j, rexp;
        ulong n;
        int which;

        prec = 2 + n_randint(state, n_randint(state, 10) == 0 ? 2000 : 300);
        which = n_randint(state, 6);
        n = (which == 4) ? 1 + n_randint(state, 5) : (which == 5) ? n_randint(state, 4) : 0;
        len = (which == 5) ? 1 + n_randint(state, 4) : 1;

        arb_init(x);
        arb_init(y);
        arb_init(t);
        r1 = _arb_vec_init(len);
        r2 = _arb_vec_init(len);

        /* midpoint */
        switch (n_randint(state, 6))
        {
            case 0:
                /* small positive, around the minimum 1.4616... and the
                   zeros of log Gamma at 1 and 2 */
                arf_set_ui(arb_midref(x), 1 + n_randint(state, 1 << 12));
                arf_mul_2exp_si(arb_midref(x), arb_midref(x), -10);
                break;
            case 1:
                arf_set_d(arb_midref(x), 1.4616321449683623);
                arf_set_ui_2exp_si(arb_midref(t), n_randint(state, 1000), -(slong) n_randint(state, 60));
                arf_add(arb_midref(x), arb_midref(x), arb_midref(t), prec + 64, ARF_RND_DOWN);
                break;
            case 2:
                /* negative, between poles */
                arf_set_si(arb_midref(x), -(slong) n_randint(state, 60));
                arf_set_ui_2exp_si(arb_midref(t), 1 + n_randint(state, 1023), -10);
                arf_add(arb_midref(x), arb_midref(x), arb_midref(t), ARF_PREC_EXACT, ARF_RND_DOWN);
                break;
            case 3:
                /* large positive */
                arf_set_ui(arb_midref(x), 1 + n_randint(state, 1000000));
                arf_mul_2exp_si(arb_midref(x), arb_midref(x), -(slong) n_randint(state, 10));
                break;
            default:
                arb_randtest(t, state, 1 + n_randint(state, 300), 8);
                arf_set(arb_midref(x), arb_midref(t));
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

        mag_set_ui_2exp_si(arb_radref(x), 1 + n_randint(state, 1000), rexp - 10);

        _eval(r1, which, n, x, len, prec);

        for (i = 0; i < 6; i++)
        {
            _sample(y, x, state, i);

            /* not defined at poles (and log Gamma is not real) */
            if (arf_is_int(arb_midref(y)) && arf_sgn(arb_midref(y)) <= 0)
                continue;
            if ((which == 2 || (which == 5 && n == 0)) && arf_sgn(arb_midref(y)) <= 0)
                continue;

            _eval(r2, which, n, y, len, prec + 30);

            for (j = 0; j < len; j++)
            {
                if (!arb_overlaps(r1 + j, r2 + j))
                {
                    flint_printf("FAIL: containment\n\n");
                    flint_printf("which = %d, n = %wu, prec = %wd, j = %wd\n\n", which, n, prec, j);
                    flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                    flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
                    flint_printf("r1 = "); arb_printn(r1 + j, 100, 0); flint_printf("\n\n");
                    flint_printf("r2 = "); arb_printn(r2 + j, 100, 0); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        /* tightness: for x in [1/2, 2^20] with radius r between
           2^(-prec+8) x and 2^-20 x, the output radius should be close
           to r |f'(m)|, here checked within a factor 8 plus the
           rounding error (the derivative is that of the next function) */
        if (which >= 3 && which <= 4 && prec >= 40 &&
            arf_cmp_2exp_si(arb_midref(x), -1) >= 0 &&
            arf_cmp_2exp_si(arb_midref(x), 20) <= 0)
        {
            mag_t r, d, e;
            mag_init(r);
            mag_init(d);
            mag_init(e);

            arb_get_mag_lower(r, x);
            mag_mul_2exp_si(d, r, -20);
            mag_mul_2exp_si(e, r, -prec + 8);

            if (mag_cmp(arb_radref(x), d) <= 0 && mag_cmp(arb_radref(x), e) >= 0)
            {
                arb_set_arf(y, arb_midref(x));
                arb_hypgeom_polygamma_ui(t, n + 1, y, 53);
                arb_get_mag(d, t);
                mag_mul(d, d, arb_radref(x));
                mag_mul_2exp_si(d, d, 3);
                arb_get_mag(e, r1);
                mag_mul_2exp_si(e, e, -prec + 8);
                mag_add(d, d, e);

                if (mag_cmp(arb_radref(r1), d) > 0)
                {
                    flint_printf("FAIL: tightness\n\n");
                    flint_printf("which = %d, n = %wu, prec = %wd\n\n", which, n, prec);
                    flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
                    flint_printf("r1 = "); arb_printn(r1, 100, 0); flint_printf("\n\n");
                    flint_abort();
                }
            }

            mag_clear(r);
            mag_clear(d);
            mag_clear(e);
        }

        arb_clear(x);
        arb_clear(y);
        arb_clear(t);
        _arb_vec_clear(r1, len);
        _arb_vec_clear(r2, len);
    }

    TEST_FUNCTION_END(state);
}
