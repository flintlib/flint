/*
    Copyright (C) 2026 David Gary

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "arb_hypgeom.h"

/* A random probability: tiny, moderate or close to 1, exact or not. */
static void
_gamma_inv_randtest_prob(arb_t t, flint_rand_t state, slong prec)
{
    arb_randtest_exact(t, state, prec, 4);
    arb_abs(t, t);

    if (!arb_is_zero(t))
        arb_mul_2exp_si(t, t, -arf_abs_bound_lt_2exp_si(arb_midref(t))
            - (slong) n_randint(state, n_randint(state, 2) ? 10 : 1000));

    if (n_randint(state, 4) == 0)
    {
        arb_sub_ui(t, t, 1, prec);
        arb_neg(t, t);
    }

    if (n_randint(state, 2) && !arb_is_zero(t))
    {
        mag_t r;
        mag_init(r);
        arf_get_mag(r, arb_midref(t));
        mag_mul_2exp_si(r, r, -(slong) n_randint(state, prec + 10));
        arb_add_error_mag(t, r);
        mag_clear(r);
    }
}

/* A random positive shape: a small integer or half-integer, or any size
   from 2^-16 to 2^15, exact or not. */
static void
_gamma_inv_randtest_shape(arb_t s, flint_rand_t state, slong prec)
{
    if (n_randint(state, 4) == 0)
    {
        arb_set_ui(s, 1 + n_randint(state, 64));
        if (n_randint(state, 2))
            arb_mul_2exp_si(s, s, -1);
    }
    else
    {
        arb_randtest_positive(s, state, prec, 4);
        if (n_randint(state, 2))
            mag_zero(arb_radref(s));
    }
}

/* The lower endpoint (which = -1) or upper endpoint (1) of x. */
static void
_gamma_inv_point(arb_t y, const arb_t x, int which)
{
    arb_t w;

    arb_init(w);
    arf_set_mag(arb_midref(w), arb_radref(x));
    arb_mul_si(w, w, which, ARF_PREC_EXACT);
    arb_set(y, x);
    mag_zero(arb_radref(y));
    arb_add(y, y, w, ARF_PREC_EXACT);
    arb_clear(w);
}

static void
_gamma_inv_solve(arb_t res, const arb_t s, const arb_t t, int upper,
    slong prec)
{
    if (upper)
        arb_hypgeom_gamma_upper_inv(res, s, t, prec);
    else
        arb_hypgeom_gamma_lower_inv(res, s, t, prec);
}

static void
_gamma_inv_func(arb_t res, const arb_t s, const arb_t x, int upper, slong prec)
{
    if (upper)
        arb_hypgeom_gamma_upper(res, s, x, 1, prec);
    else
        arb_hypgeom_gamma_lower(res, s, x, 1, prec);
}

/* Checks the results at 64 and 333 bits for an exact s: the inverses of P at
   t and Q at 1 - t, or for upper = 1 the other way round, are finite,
   accurate, and consistent with P or Q and with each other. */
static void
_gamma_inv_check(const arb_t s, const arb_t t, int upper)
{
    arb_t u, x, y, z;
    slong prec;

    arb_init(u);
    arb_init(x);
    arb_init(y);
    arb_init(z);

    for (prec = 64; prec <= 333; prec += 269)
    {
        _gamma_inv_solve(y, s, t, upper, prec);
        _gamma_inv_func(z, s, y, upper, prec + 10);

        if (!arb_is_finite(y) || arb_rel_accuracy_bits(y) < prec - 5
            || !arb_overlaps(t, z) || (prec > 64 && !arb_overlaps(x, y)))
        {
            flint_printf("FAIL: fixed case\n\n");
            flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
            flint_printf("s = "); arb_printn(s, 100, 0); flint_printf("\n\n");
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_set(x, y);

        /* This is only inexact if t is inexact or extremely small. */
        arb_sub_ui(u, t, 1, 1000);
        arb_neg(u, u);
        _gamma_inv_solve(y, s, u, !upper, prec);

        if ((arb_is_finite(y) && !arb_overlaps(x, y)) || (arb_is_exact(u)
            && (!arb_is_finite(y) || arb_rel_accuracy_bits(y) < prec - 5)))
        {
            flint_printf("FAIL: fixed case, P + Q = 1\n\n");
            flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
            flint_printf("s = "); arb_printn(s, 100, 0); flint_printf("\n\n");
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }
    }

    arb_clear(u);
    arb_clear(x);
    arb_clear(y);
    arb_clear(z);
}

/* s 2^se, and P or Q = t 2^te */
static const struct
{
    double s;
    int se;
    double t;
    int te;
    int upper;
}
_gamma_inv_cases[] =
{
    /* tiny s */
    { 1, -100, 0.25, 0, 0 },
    { 1, -100, 0.25, 0, 1 },
    /* large s */
    { 1, 32, 0.25, 0, 1 },
    { 1, 64, 0.25, 0, 0 },
    { 1, 128, 0.25, 0, 1 },
    { 1, 256, 0.25, 0, 0 },
    /* tails */
    { 1000, 0, 1, -5000, 0 },
    { 1000, 0, 1, -5000, 1 },
};

TEST_FUNCTION_START(arb_hypgeom_gamma_inv, state)
{
    slong iter;

    /* Round trips, accuracy, P + Q = 1, and consistency with the endpoints of
       the input balls. */
    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t s, t, x, y, z, s2, t2;
        slong prec, prec2;
        int upper, which;

        arb_init(s);
        arb_init(t);
        arb_init(x);
        arb_init(y);
        arb_init(z);
        arb_init(s2);
        arb_init(t2);

        prec = 2 + n_randint(state, 300);
        prec2 = 2 + n_randint(state, 300);
        upper = n_randint(state, 2);

        _gamma_inv_randtest_shape(s, state, prec);
        _gamma_inv_randtest_prob(t, state, prec);
        arb_randtest(x, state, prec, 10);

        _gamma_inv_solve(x, s, t, upper, prec);
        _gamma_inv_func(y, s, x, upper, prec + 10);

        if (arb_is_finite(x) && !arb_overlaps(t, y))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
            flint_printf("s = "); arb_printn(s, 100, 0); flint_printf("\n\n");
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        if (arb_is_exact(s) && arb_is_exact(t) && arb_is_positive(t) &&
            arf_cmp_si(arb_midref(t), 1) < 0 &&
            arb_rel_accuracy_bits(x) < prec - 2)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
            flint_printf("s = "); arb_printn(s, 100, 0); flint_printf("\n\n");
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* The smallest and the largest root for points of the input balls, as
           the root increases with s and P and decreases with Q. */
        _gamma_inv_point(s2, s, -1);
        _gamma_inv_point(t2, t, upper ? 1 : -1);
        _gamma_inv_solve(y, s2, t2, upper, prec2);
        _gamma_inv_point(s2, s, 1);
        _gamma_inv_point(t2, t, upper ? -1 : 1);
        _gamma_inv_solve(z, s2, t2, upper, prec2);

        if (!arb_overlaps(x, y) || !arb_overlaps(x, z))
        {
            flint_printf("FAIL: overlap 2\n\n");
            flint_printf("upper = %d, prec = %wd, prec2 = %wd\n\n",
                upper, prec, prec2);
            flint_printf("s = "); arb_printn(s, 100, 0); flint_printf("\n\n");
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* The result is not much wider than that range. */
        arb_union(z, y, z, prec2);

        if (arb_is_finite(z) && arb_rel_accuracy_bits(x) <
                FLINT_MIN(prec, arb_rel_accuracy_bits(z)) - 10)
        {
            flint_printf("FAIL: accuracy 2\n\n");
            flint_printf("upper = %d, prec = %wd, prec2 = %wd\n\n",
                upper, prec, prec2);
            flint_printf("s = "); arb_printn(s, 100, 0); flint_printf("\n\n");
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* P + Q = 1 */
        arb_sub_ui(t2, t, 1, ARF_PREC_EXACT);
        arb_neg(t2, t2);
        _gamma_inv_solve(y, s, t2, !upper, prec2);

        if (!arb_overlaps(x, y))
        {
            flint_printf("FAIL: P + Q = 1\n\n");
            flint_printf("upper = %d, prec = %wd, prec2 = %wd\n\n",
                upper, prec, prec2);
            flint_printf("s = "); arb_printn(s, 100, 0); flint_printf("\n\n");
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* The output may alias either input. */
        which = n_randint(state, 2);
        if (which == 0)
        {
            arb_set(z, s);
            _gamma_inv_solve(z, z, t, upper, prec);
        }
        else
        {
            arb_set(z, t);
            _gamma_inv_solve(z, s, z, upper, prec);
        }

        if (!arb_equal(x, z))
        {
            flint_printf("FAIL: aliasing\n\n");
            flint_printf("which = %d, upper = %d, prec = %wd\n\n",
                which, upper, prec);
            flint_printf("s = "); arb_printn(s, 100, 0); flint_printf("\n\n");
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(s);
        arb_clear(t);
        arb_clear(x);
        arb_clear(y);
        arb_clear(z);
        arb_clear(s2);
        arb_clear(t2);
    }

    /* Closed forms: P(1, x) = 1 - e^(-x), Q(1, x) = e^(-x),
       P(1/2, x) = erf(sqrt(x)), Q(1/2, x) = erfc(sqrt(x)). */
    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t s, t, x, y;
        slong prec;
        int upper, half;

        arb_init(s);
        arb_init(t);
        arb_init(x);
        arb_init(y);

        prec = 2 + n_randint(state, 300);
        upper = n_randint(state, 2);
        half = n_randint(state, 2);

        arb_one(s);
        if (half)
            arb_mul_2exp_si(s, s, -1);

        _gamma_inv_randtest_prob(t, state, prec);
        _gamma_inv_solve(x, s, t, upper, prec);

        if (half)
        {
            if (upper)
                arb_hypgeom_erfcinv(y, t, prec + 10);
            else
                arb_hypgeom_erfinv(y, t, prec + 10);
            arb_sqr(y, y, prec + 10);
        }
        else
        {
            if (upper)
            {
                arb_log(y, t, prec + 10);
            }
            else
            {
                arb_neg(y, t);
                arb_log1p(y, y, prec + 10);
            }
            arb_neg(y, y);
        }

        if (!arb_overlaps(x, y))
        {
            flint_printf("FAIL: closed form\n\n");
            flint_printf("upper = %d, half = %d, prec = %wd\n\n",
                upper, half, prec);
            flint_printf("t = "); arb_printn(t, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(s);
        arb_clear(t);
        arb_clear(x);
        arb_clear(y);
    }

    /* Fixed cases with parameters of extreme sizes. */
    {
        arb_t s, t;
        fmpz_t e;
        ulong i;

        arb_init(s);
        arb_init(t);
        fmpz_init(e);

        for (i = 0; i < sizeof(_gamma_inv_cases) /
                        sizeof(_gamma_inv_cases[0]); i++)
        {
            arb_set_d(s, _gamma_inv_cases[i].s);
            arb_mul_2exp_si(s, s, _gamma_inv_cases[i].se);
            arb_set_d(t, _gamma_inv_cases[i].t);
            arb_mul_2exp_si(t, t, _gamma_inv_cases[i].te);
            _gamma_inv_check(s, t, _gamma_inv_cases[i].upper);
        }

        /* s = 3, and P = 2^e, Q = 2^e or P = 0.3 +/- 2^e with e = -2^10000 */
        arb_set_ui(s, 3);
        fmpz_one(e);
        fmpz_mul_2exp(e, e, 10000);
        fmpz_neg(e, e);

        arb_one(t);
        arb_mul_2exp_fmpz(t, t, e);
        _gamma_inv_check(s, t, 0);
        _gamma_inv_check(s, t, 1);

        arb_set_d(t, 0.3);
        arb_add_error_2exp_fmpz(t, e);
        _gamma_inv_check(s, t, 0);

        arb_clear(s);
        arb_clear(t);
        fmpz_clear(e);
    }

    /* Extreme cases, for which the result may be indeterminate or less
       accurate: a tiny s with more than 10 prec + 10000 exponent bits,
       and a large s at high precision, where the result must still have
       500 bits. A finite result must be consistent with P. */
    {
        arb_t s, t, x, y;
        int i;

        arb_init(s);
        arb_init(t);
        arb_init(x);
        arb_init(y);

        for (i = 0; i < 2; i++)
        {
            slong prec = i ? 1200 : 64;

            /* s = 2^-100000 or s = 2^44, P = 1/4 */
            arb_one(s);
            arb_mul_2exp_si(s, s, i ? 44 : -100000);
            arb_set_d(t, 0.25);

            arb_hypgeom_gamma_lower_inv(x, s, t, prec);

            if (i == 1 && arb_rel_accuracy_bits(x) < 500)
                TEST_FUNCTION_FAIL("s = 2^44 at 1200 bits\n");

            arb_hypgeom_gamma_lower(y, s, x, 1, prec + 10);

            if (arb_is_finite(x) && !arb_overlaps(t, y))
            {
                flint_printf("FAIL: extreme case %d\n\n", i);
                flint_printf("x = "); arb_printn(x, 100, 0);
                flint_printf("\n\ny = "); arb_printn(y, 100, 0);
                flint_printf("\n\n");
                flint_abort();
            }
        }

        arb_clear(s);
        arb_clear(t);
        arb_clear(x);
        arb_clear(y);
    }

    /* Special values and domain. */
    {
        arb_t s, t, x;

        arb_init(s);
        arb_init(t);
        arb_init(x);

        arb_set_ui(s, 3);

        arb_zero(t);
        arb_hypgeom_gamma_lower_inv(x, s, t, 64);
        if (!arb_is_zero(x))
            TEST_FUNCTION_FAIL("P = 0\n");
        arb_hypgeom_gamma_upper_inv(x, s, t, 64);
        if (!(arf_is_pos_inf(arb_midref(x)) && mag_is_zero(arb_radref(x))))
            TEST_FUNCTION_FAIL("Q = 0\n");

        arb_one(t);
        arb_hypgeom_gamma_lower_inv(x, s, t, 64);
        if (!(arf_is_pos_inf(arb_midref(x)) && mag_is_zero(arb_radref(x))))
            TEST_FUNCTION_FAIL("P = 1\n");
        arb_hypgeom_gamma_upper_inv(x, s, t, 64);
        if (!arb_is_zero(x))
            TEST_FUNCTION_FAIL("Q = 1\n");

        /* The same values for an inexact s. */
        mag_set_ui_2exp_si(arb_radref(s), 1, -30);

        arb_zero(t);
        arb_hypgeom_gamma_lower_inv(x, s, t, 64);
        if (!arb_is_zero(x))
            TEST_FUNCTION_FAIL("P = 0, inexact s\n");
        arb_hypgeom_gamma_upper_inv(x, s, t, 64);
        if (!(arf_is_pos_inf(arb_midref(x)) && mag_is_zero(arb_radref(x))))
            TEST_FUNCTION_FAIL("Q = 0, inexact s\n");

        arb_one(t);
        arb_hypgeom_gamma_lower_inv(x, s, t, 64);
        if (!(arf_is_pos_inf(arb_midref(x)) && mag_is_zero(arb_radref(x))))
            TEST_FUNCTION_FAIL("P = 1, inexact s\n");
        arb_hypgeom_gamma_upper_inv(x, s, t, 64);
        if (!arb_is_zero(x))
            TEST_FUNCTION_FAIL("Q = 1, inexact s\n");

        mag_zero(arb_radref(s));

        arb_set_si(t, -1);
        arb_hypgeom_gamma_lower_inv(x, s, t, 64);
        if (arb_is_finite(x))
            TEST_FUNCTION_FAIL("P < 0\n");
        arb_set_ui(t, 2);
        arb_hypgeom_gamma_upper_inv(x, s, t, 64);
        if (arb_is_finite(x))
            TEST_FUNCTION_FAIL("Q > 1\n");

        arb_set_d(t, 0.25);
        arb_zero(s);
        arb_hypgeom_gamma_lower_inv(x, s, t, 64);
        if (arb_is_finite(x))
            TEST_FUNCTION_FAIL("s = 0\n");
        arb_set_si(s, -2);
        arb_hypgeom_gamma_upper_inv(x, s, t, 64);
        if (arb_is_finite(x))
            TEST_FUNCTION_FAIL("s < 0\n");

        arb_clear(s);
        arb_clear(t);
        arb_clear(x);
    }

    TEST_FUNCTION_END(state);
}
