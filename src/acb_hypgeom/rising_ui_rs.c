/*
    Copyright (C) 2021 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5 (cancellation and wrapping)

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "ulong_extras.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom/impl.h"

void
acb_hypgeom_rising_ui_rs(acb_t res, const acb_t x, ulong n, ulong m, slong prec)
{
    slong i, k, l, m0, climbs, climbs_max, wp;
    acb_ptr xpow;
    acb_t t, u;
    mag_t et, eu, e, f;
    nn_ptr c;
    TMP_INIT;

    if (n <= 1)
    {
        if (n == 0)
            acb_one(res);
        else
            acb_set_round(res, x, prec);
        return;
    }

    TMP_START;

    if (m == 0 || m == -1)
    {
        if (n <= 6)
            m = 2;
        else if (n <= 16)
            m = 4;
        else if (n <= 40)
            m = 6;
        else
        {
            m0 = n_sqrt(n);
            m = 8 + 0.27 * pow(1.5 * FLINT_MAX(0, prec - 1024), 0.4);
            m = FLINT_MIN(m, m0);
            m = FLINT_MIN(m, 64);
        }
    }

    wp = ARF_PREC_ADD(prec, FLINT_BIT_COUNT(n));

    /* cancellation in the block polynomials (negative real part or large
       imaginary part) */
    if (n > 2)
        wp += FLINT_MIN(prec, _arb_hypgeom_rising_rs_loss(
            arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR),
            arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR), n, m));

    climbs_max = FLINT_BIT_COUNT(n - 1) * m;
    c = TMP_ALLOC(sizeof(ulong) * climbs_max * m);

    xpow = _acb_vec_init(m + 1);
    _acb_vec_set_powers(xpow, x, m + 1, wp);
    acb_init(t);
    acb_init(u);
    mag_init(et);
    mag_init(eu);
    mag_init(e);
    mag_init(f);

    for (k = 0; k < n; k += m)
    {
        l = FLINT_MIN(m, n - k);
        climbs = FLINT_BIT_COUNT(k + l - 1) * l;
        climbs = (climbs + FLINT_BITS - 1) / FLINT_BITS;

        /* assumes l >= 2 */
        if (l == 1)
        {
            acb_add_ui(u, x, k, wp);
        }
        else
        {
            if (climbs == 1)
            {
                _arb_hypgeom_rising_coeffs_1(c, k, l);
                acb_dot_ui(u, xpow + l, 0, xpow, 1, c, 1, l, wp);
            }
            else if (climbs == 2)
            {
                _arb_hypgeom_rising_coeffs_2(c, k, l);
                acb_dot_uiui(u, xpow + l, 0, xpow, 1, c, 1, l, wp);
            }
            else
            {
                fmpz * f = (fmpz *) c;

                for (i = 0; i < l; i++)
                    fmpz_init(f + i);

                _arb_hypgeom_rising_coeffs_fmpz(f, k, l);

                acb_dot_fmpz(u, xpow + l, 0, xpow, 1, f, 1, l, wp);

                for (i = 0; i < l; i++)
                    fmpz_clear(f + i);
            }
        }

        /* The product of the blocks with a single error bound for the
           complex absolute error (a disk), instead of the rectangular
           radii of ball arithmetic, which grow by up to sqrt(2) with each
           complex multiplication (the wrapping effect):
           |t u - t' u'| <= |t'| eu + |u'| et + et eu. */
        mag_hypot(eu, arb_radref(acb_realref(u)), arb_radref(acb_imagref(u)));
        mag_zero(arb_radref(acb_realref(u)));
        mag_zero(arb_radref(acb_imagref(u)));

        if (k == 0)
        {
            acb_swap(t, u);
            mag_swap(et, eu);
        }
        else
        {
            acb_get_mag(e, t);
            mag_mul(e, e, eu);
            acb_get_mag(f, u);
            mag_addmul(e, f, et);
            mag_addmul(e, et, eu);

            acb_mul(t, t, u, wp);
            mag_hypot(f, arb_radref(acb_realref(t)), arb_radref(acb_imagref(t)));
            mag_add(et, e, f);
            mag_zero(arb_radref(acb_realref(t)));
            mag_zero(arb_radref(acb_imagref(t)));
        }
    }

    acb_add_error_mag(t, et);
    acb_set_round(res, t, prec);

    acb_clear(t);
    acb_clear(u);
    mag_clear(et);
    mag_clear(eu);
    mag_clear(e);
    mag_clear(f);
    _acb_vec_clear(xpow, m + 1);
    TMP_END;
}
