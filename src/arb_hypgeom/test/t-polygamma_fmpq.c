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
#include "acb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

TEST_FUNCTION_START(arb_hypgeom_polygamma_fmpq, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq_t q;
        arb_t x, y, y2, f;
        arb_ptr J1, J2;
        acb_t s, z;
        ulong m;
        slong prec, j0, len, i;

        /* include precisions where the factorial series is used (from
           about 10^4 bits for m = 1 or 2, more for larger m; see
           _arb_hypgeom_factorial_series_fmpq_use) */
        if (n_randint(state, 6) == 0)
        {
            prec = 2 + n_randint(state, 20000);
            m = 1 + n_randint(state, n_randint(state, 4) ? 2 : 6);
        }
        else
        {
            prec = 2 + n_randint(state, 500);
            m = 1 + n_randint(state, 6);
        }

        fmpq_init(q);
        arb_init(x);
        arb_init(y);
        arb_init(y2);
        arb_init(f);
        acb_init(s);
        acb_init(z);

        fmpz_set_si(fmpq_numref(q), (slong) n_randint(state, 4000) - 2000);
        fmpz_set_ui(fmpq_denref(q), 1 + n_randint(state, 200));
        fmpq_canonicalise(q);

        if (fmpz_is_one(fmpq_denref(q)) && fmpz_sgn(fmpq_numref(q)) <= 0)
            fmpz_set_ui(fmpq_numref(q), 1 + n_randint(state, 100));

        /* polygamma: compare with Hurwitz zeta */
        arb_hypgeom_polygamma_fmpq_ui(y, m, q, prec);

        acb_set_ui(s, m + 1);
        arb_set_fmpq(acb_realref(z), q, prec + 60);
        arb_zero(acb_imagref(z));
        acb_hurwitz_zeta(z, s, z, prec + 30);
        arb_fac_ui(f, m, prec + 30);
        arb_mul(y2, acb_realref(z), f, prec + 30);
        if (m % 2 == 0)
            arb_neg(y2, y2);

        if (!arb_overlaps(y, y2))
        {
            flint_printf("FAIL: polygamma\n\n");
            flint_printf("prec = %wd, m = %wu, q = ", prec, m); fmpq_print(q); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_printf("y2 = "); arb_printn(y2, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        if (fmpq_sgn(q) > 0 && prec >= 30 && arb_rel_accuracy_bits(y) < prec - 12)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("prec = %wd, m = %wu, acc = %wd, q = ", prec, m, arb_rel_accuracy_bits(y)); fmpq_print(q); flint_printf("\n\n");
            flint_abort();
        }

        /* digamma by the factorial series */
        if (fmpq_sgn(q) > 0 && !fmpz_is_one(fmpq_denref(q)) && prec >= 64 && fmpq_get_d(q) < 2 * prec)
        {
            _arb_hypgeom_digamma_fmpq_factorial(y, q, prec);
            arb_set_fmpq(acb_realref(z), q, prec + 60);
            arb_zero(acb_imagref(z));
            mag_set_ui_2exp_si(arb_radref(acb_imagref(z)), 1, -prec - 80);
            acb_digamma(z, z, prec + 30);

            if (!arb_overlaps(y, acb_realref(z)))
            {
                flint_printf("FAIL: digamma\n\n");
                flint_printf("prec = %wd, q = ", prec); fmpq_print(q); flint_printf("\n\n");
                flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
                flint_printf("z = "); arb_printn(acb_realref(z), 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* rational jets agree with the jets at the ball */
        j0 = n_randint(state, 4);
        len = 1 + n_randint(state, 5);
        J1 = _arb_vec_init(len);
        J2 = _arb_vec_init(len);

        arb_hypgeom_lgamma_fmpq_jet(J1, q, j0, len, prec);
        arb_set_fmpq(x, q, prec + 60);
        mag_set_ui_2exp_si(arb_radref(x), 1, -prec - 60);   /* force the generic path */
        arb_hypgeom_lgamma_jet(J2, x, j0, len, prec + 20);

        for (i = 0; i < len; i++)
        {
            if (!arb_overlaps(J1 + i, J2 + i))
            {
                flint_printf("FAIL: jet\n\n");
                flint_printf("prec = %wd, j0 = %wd, len = %wd, i = %wd, q = ", prec, j0, len, i); fmpq_print(q); flint_printf("\n\n");
                flint_printf("J1 = "); arb_printn(J1 + i, 100, 0); flint_printf("\n\n");
                flint_printf("J2 = "); arb_printn(J2 + i, 100, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        _arb_vec_clear(J1, len);
        _arb_vec_clear(J2, len);

        fmpq_clear(q);
        arb_clear(x);
        arb_clear(y);
        arb_clear(y2);
        arb_clear(f);
        acb_clear(s);
        acb_clear(z);
    }

    TEST_FUNCTION_END(state);
}
