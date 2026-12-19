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
_beta_inv_randtest_prob(arb_t t, flint_rand_t state, slong prec)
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

/* A random positive shape parameter: a small integer or half-integer, or
   any size from 2^-16 to 2^15, exact or not. */
static void
_beta_inv_randtest_shape(arb_t s, flint_rand_t state, slong prec)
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
_beta_inv_point(arb_t y, const arb_t x, int which)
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
_beta_inv_solve(arb_t res, const arb_t a, const arb_t b, const arb_t t,
    int upper, slong prec)
{
    if (upper)
        arb_hypgeom_beta_upper_inv(res, a, b, t, prec);
    else
        arb_hypgeom_beta_lower_inv(res, a, b, t, prec);
}

/* I(a, b; x), or 1 - I(a, b; x) = I(b, a; 1 - x) */
static void
_beta_inv_func(arb_t res, const arb_t a, const arb_t b, const arb_t x,
    int upper, slong prec)
{
    if (upper)
    {
        arb_t y;
        arb_init(y);
        arb_sub_ui(y, x, 1, prec);
        arb_neg(y, y);
        arb_hypgeom_beta_lower(res, b, a, y, 1, prec);
        arb_clear(y);
    }
    else
    {
        arb_hypgeom_beta_lower(res, a, b, x, 1, prec);
    }
}

/* Checks the results at 64 and 333 bits for exact a and b, and for a and b
   swapped, 1 - I(a, b; x) = I(b, a; 1 - x): they are finite, accurate, and
   consistent with I and with each other. */
static void
_beta_inv_check(const arb_t a, const arb_t b, const arb_t p)
{
    arb_t q, x, y, z;
    slong prec;

    arb_init(q);
    arb_init(x);
    arb_init(y);
    arb_init(z);

    for (prec = 64; prec <= 333; prec += 269)
    {
        arb_hypgeom_beta_lower_inv(y, a, b, p, prec);
        arb_hypgeom_beta_lower(z, a, b, y, 1, prec + 10);

        if (!arb_is_finite(y) || arb_rel_accuracy_bits(y) < prec - 5
            || !arb_overlaps(p, z) || (prec > 64 && !arb_overlaps(x, y)))
        {
            flint_printf("FAIL: fixed case\n\n");
            flint_printf("prec = %wd\n\n", prec);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_set(x, y);

        /* This is only inexact if p is inexact or extremely small. */
        arb_sub_ui(q, p, 1, 1000);
        arb_neg(q, q);
        arb_hypgeom_beta_lower_inv(y, b, a, q, prec);
        arb_sub_ui(z, y, 1, prec);
        arb_neg(z, z);

        if (!arb_overlaps(x, z) || (arb_is_exact(q)
            && (!arb_is_finite(y) || arb_rel_accuracy_bits(y) < prec - 5)))
        {
            flint_printf("FAIL: fixed case, symmetry\n\n");
            flint_printf("prec = %wd\n\n", prec);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* 1 - I(a, b; x) = 1 - p */
        arb_hypgeom_beta_upper_inv(y, a, b, q, prec);

        if (!arb_overlaps(x, y) || (arb_is_exact(q)
            && (!arb_is_finite(y) || arb_rel_accuracy_bits(y) < prec - 5)))
        {
            flint_printf("FAIL: fixed case, upper\n\n");
            flint_printf("prec = %wd\n\n", prec);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }
    }

    arb_clear(q);
    arb_clear(x);
    arb_clear(y);
    arb_clear(z);
}

/* a 2^ae, b 2^be, and p 2^pe or 1 - p 2^pe */
static const struct
{
    double a;
    int ae;
    double b;
    int be;
    double p;
    int pe;
    int upper;
}
_beta_inv_cases[] =
{
    /* tiny a */
    { 1, -100, 3, 0, 0.75, 0, 0 },
    /* large shapes, with the root near 1/2, near 0 and near 1 */
    { 1, 34, 1, 34, 0.5, 0, 0 },
    { 1, 500, 1, 500, 0.5, 0, 0 },
    { 1, 0, 1, 64, 0.5, 0, 0 },
    { 1e5, 0, 2e12, 0, 0.975, 0, 0 },
    { 1, 32, 1, 64, 0.5, 0, 0 },
    { 1, 40, 1, 16, 0.25, 0, 0 },
    { 1, 384, 2.5, 0, 0.75, 0, 0 },
    /* a large b, where 1 - I(a, b; x) may only be accurate as
       I(b, a; 1 - x) */
    { 3, 0, 1, 600, 0.75, 0, 0 },
    /* 1 - p is small, and the first steps lead or would lead to where
       1 - I(a, b; x) is too small to compute */
    { 350.5, 0, 1.1, 40, 1, -15, 1 },
    { 30, 0, 1, 20, 1, -500, 1 },
    /* 1 - p is too small to compute 1 - I(a, b; x) quickly */
    { 1, 17, 1, 22, 1, -9000, 1 },
    /* p is small, and 1 - I(b, a; 1 - x) is only accurate for an exact x */
    { 10000.5, 0, 3, 0, 1, -500, 0 },
    /* p is too small to compute 1 - I(b, a; 1 - x) */
    { 1, 20, 3, 0, 1, -100000, 0 },
};

TEST_FUNCTION_START(arb_hypgeom_beta_inv, state)
{
    slong iter;

    /* Round trips, accuracy, symmetry, I + (1 - I) = 1, and consistency with
       the endpoints of the input balls. */
    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t a, b, p, x, y, z, a2, b2, p2;
        slong prec, prec2;
        int upper, which;

        arb_init(a);
        arb_init(b);
        arb_init(p);
        arb_init(x);
        arb_init(y);
        arb_init(z);
        arb_init(a2);
        arb_init(b2);
        arb_init(p2);

        prec = 2 + n_randint(state, 300);
        prec2 = 2 + n_randint(state, 300);
        upper = n_randint(state, 2);

        _beta_inv_randtest_shape(a, state, prec);
        _beta_inv_randtest_shape(b, state, prec);
        _beta_inv_randtest_prob(p, state, prec);
        arb_randtest(x, state, prec, 10);

        _beta_inv_solve(x, a, b, p, upper, prec);
        _beta_inv_func(y, a, b, x, upper, prec + 10);

        if (arb_is_finite(x) && !arb_overlaps(p, y))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        if (arb_is_exact(a) && arb_is_exact(b) && arb_is_exact(p) &&
            arb_is_positive(p) && arf_cmp_si(arb_midref(p), 1) < 0 &&
            arb_rel_accuracy_bits(x) < prec - 2)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* The smallest and the largest root for points of the input balls, as
           the root increases with a, decreases with b, and increases with p
           for I and decreases with it for 1 - I. */
        _beta_inv_point(a2, a, -1);
        _beta_inv_point(b2, b, 1);
        _beta_inv_point(p2, p, upper ? 1 : -1);
        _beta_inv_solve(y, a2, b2, p2, upper, prec2);
        _beta_inv_point(a2, a, 1);
        _beta_inv_point(b2, b, -1);
        _beta_inv_point(p2, p, upper ? -1 : 1);
        _beta_inv_solve(z, a2, b2, p2, upper, prec2);

        if (!arb_overlaps(x, y) || !arb_overlaps(x, z))
        {
            flint_printf("FAIL: overlap 2\n\n");
            flint_printf("upper = %d, prec = %wd, prec2 = %wd\n\n",
                upper, prec, prec2);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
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
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* The output may alias any input. */
        which = n_randint(state, 3);
        if (which == 0)
        {
            arb_set(z, a);
            _beta_inv_solve(z, z, b, p, upper, prec);
        }
        else if (which == 1)
        {
            arb_set(z, b);
            _beta_inv_solve(z, a, z, p, upper, prec);
        }
        else
        {
            arb_set(z, p);
            _beta_inv_solve(z, a, b, z, upper, prec);
        }

        if (!arb_equal(x, z))
        {
            flint_printf("FAIL: aliasing\n\n");
            flint_printf("upper = %d, which = %d, prec = %wd\n\n",
                upper, which, prec);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("z = "); arb_printn(z, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* 1 - I(a, b; x) = I(b, a; 1 - x) */
        arb_sub_ui(p2, p, 1, ARF_PREC_EXACT);
        arb_neg(p2, p2);
        _beta_inv_solve(y, b, a, p2, upper, prec2);
        arb_sub_ui(y, y, 1, prec2);
        arb_neg(y, y);

        if (!arb_overlaps(x, y))
        {
            flint_printf("FAIL: symmetry\n\n");
            flint_printf("upper = %d, prec = %wd, prec2 = %wd\n\n",
                upper, prec, prec2);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        /* I + (1 - I) = 1 */
        _beta_inv_solve(y, a, b, p2, !upper, prec2);

        if (!arb_overlaps(x, y))
        {
            flint_printf("FAIL: I + (1 - I) = 1\n\n");
            flint_printf("upper = %d, prec = %wd, prec2 = %wd\n\n",
                upper, prec, prec2);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(p);
        arb_clear(x);
        arb_clear(y);
        arb_clear(z);
        arb_clear(a2);
        arb_clear(b2);
        arb_clear(p2);
    }

    /* Closed forms: I(a, 1; x) = x^a, I(1, b; x) = 1 - (1 - x)^b,
       I(1/2, 1/2; x) = 2 asin(sqrt(x)) / pi. */
    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t a, b, p, x, y;
        slong prec;
        int which;

        arb_init(a);
        arb_init(b);
        arb_init(p);
        arb_init(x);
        arb_init(y);

        prec = 2 + n_randint(state, 300);
        which = n_randint(state, 3);

        _beta_inv_randtest_prob(p, state, prec);

        if (which == 0)
        {
            _beta_inv_randtest_shape(a, state, prec);
            arb_one(b);
            arb_log(y, p, prec + 10);
            arb_div(y, y, a, prec + 10);
            arb_exp(y, y, prec + 10);
        }
        else if (which == 1)
        {
            arb_one(a);
            _beta_inv_randtest_shape(b, state, prec);
            arb_neg(y, p);
            arb_log1p(y, y, prec + 10);
            arb_div(y, y, b, prec + 10);
            arb_expm1(y, y, prec + 10);
            arb_neg(y, y);
        }
        else
        {
            arb_one(a);
            arb_mul_2exp_si(a, a, -1);
            arb_set(b, a);
            arb_const_pi(y, prec + 10);
            arb_mul(y, y, p, prec + 10);
            arb_mul_2exp_si(y, y, -1);
            arb_sin(y, y, prec + 10);
            arb_sqr(y, y, prec + 10);
        }

        arb_hypgeom_beta_lower_inv(x, a, b, p, prec);

        if (!arb_overlaps(x, y))
        {
            flint_printf("FAIL: closed form\n\n");
            flint_printf("which = %d, prec = %wd\n\n", which, prec);
            flint_printf("a = "); arb_printn(a, 100, 0); flint_printf("\n\n");
            flint_printf("b = "); arb_printn(b, 100, 0); flint_printf("\n\n");
            flint_printf("p = "); arb_printn(p, 100, 0); flint_printf("\n\n");
            flint_printf("x = "); arb_printn(x, 100, 0); flint_printf("\n\n");
            flint_printf("y = "); arb_printn(y, 100, 0); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(p);
        arb_clear(x);
        arb_clear(y);
    }

    /* Fixed cases with parameters of extreme sizes. */
    {
        arb_t a, b, p, x;
        fmpz_t e;
        ulong i;

        arb_init(a);
        arb_init(b);
        arb_init(p);
        arb_init(x);
        fmpz_init(e);

        for (i = 0; i < sizeof(_beta_inv_cases) /
                        sizeof(_beta_inv_cases[0]); i++)
        {
            arb_set_d(a, _beta_inv_cases[i].a);
            arb_mul_2exp_si(a, a, _beta_inv_cases[i].ae);
            arb_set_d(b, _beta_inv_cases[i].b);
            arb_mul_2exp_si(b, b, _beta_inv_cases[i].be);
            arb_set_d(p, _beta_inv_cases[i].p);
            arb_mul_2exp_si(p, p, _beta_inv_cases[i].pe);

            if (_beta_inv_cases[i].upper)
            {
                arb_sub_ui(p, p, 1, ARF_PREC_EXACT);
                arb_neg(p, p);
            }

            _beta_inv_check(a, b, p);

            /* The root is 1/2 if a = b and p = 1/2. */
            if (arb_equal(a, b))
            {
                arb_hypgeom_beta_lower_inv(x, a, b, p, 64);

                if (!arb_contains(x, p))
                    TEST_FUNCTION_FAIL("a = b, p = 1/2\n");
            }
        }

        /* a = 2, b = 3, and p = 2^e or 0.3 +/- 2^e with e = -2^10000 */
        arb_set_ui(a, 2);
        arb_set_ui(b, 3);
        fmpz_one(e);
        fmpz_mul_2exp(e, e, 10000);
        fmpz_neg(e, e);

        arb_one(p);
        arb_mul_2exp_fmpz(p, p, e);
        _beta_inv_check(a, b, p);

        arb_set_d(p, 0.3);
        arb_add_error_2exp_fmpz(p, e);
        _beta_inv_check(a, b, p);

        arb_clear(a);
        arb_clear(b);
        arb_clear(p);
        arb_clear(x);
        fmpz_clear(e);
    }

    /* Extreme parameters, for which the result may be indeterminate or
       inaccurate: a tiny shape with more than 10 prec + 10000 exponent
       bits, a huge shape with a tiny shape and probability, huge equal
       shapes, and a small shape with a huge one. A finite result must be
       consistent with I. */
    {
        arb_t a, b, p, x, y;
        int i;

        arb_init(a);
        arb_init(b);
        arb_init(p);
        arb_init(x);
        arb_init(y);

        for (i = 0; i < 4; i++)
        {
            if (i == 0)
            {
                /* a = 2^-20000, b = 3, p = 1/2 */
                arb_one(a);
                arb_mul_2exp_si(a, a, -20000);
                arb_set_ui(b, 3);
                arb_set_d(p, 0.5);
            }
            else if (i == 1)
            {
                /* a = 2^57, b = 2^-8, p = 2^-416 */
                arb_one(a);
                arb_mul_2exp_si(a, a, 57);
                arb_one(b);
                arb_mul_2exp_si(b, b, -8);
                arb_one(p);
                arb_mul_2exp_si(p, p, -416);
            }
            else if (i == 2)
            {
                /* a = b = 2^1000, p = 1/2 */
                arb_one(a);
                arb_mul_2exp_si(a, a, 1000);
                arb_set(b, a);
                arb_set_d(p, 0.5);
            }
            else
            {
                /* a = 2^-3, b = 2^800, p = 1/4 */
                arb_one(a);
                arb_mul_2exp_si(a, a, -3);
                arb_one(b);
                arb_mul_2exp_si(b, b, 800);
                arb_set_d(p, 0.25);
            }

            arb_hypgeom_beta_lower_inv(x, a, b, p, 64);

            arb_hypgeom_beta_lower(y, a, b, x, 1, 74);

            if (arb_is_finite(x) && !arb_overlaps(p, y))
            {
                flint_printf("FAIL: extreme case %d\n\n", i);
                flint_printf("x = "); arb_printn(x, 100, 0);
                flint_printf("\n\ny = "); arb_printn(y, 100, 0);
                flint_printf("\n\n");
                flint_abort();
            }
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(p);
        arb_clear(x);
        arb_clear(y);
    }

    /* Special values and domain. */
    {
        arb_t a, b, p, x;

        arb_init(a);
        arb_init(b);
        arb_init(p);
        arb_init(x);

        arb_set_ui(a, 2);
        arb_set_ui(b, 3);

        arb_zero(p);
        arb_hypgeom_beta_lower_inv(x, a, b, p, 64);
        if (!arb_is_zero(x))
            TEST_FUNCTION_FAIL("p = 0\n");

        arb_one(p);
        arb_hypgeom_beta_lower_inv(x, a, b, p, 64);
        if (!arb_is_one(x))
            TEST_FUNCTION_FAIL("p = 1\n");

        arb_zero(p);
        arb_hypgeom_beta_upper_inv(x, a, b, p, 64);
        if (!arb_is_one(x))
            TEST_FUNCTION_FAIL("q = 0\n");

        arb_one(p);
        arb_hypgeom_beta_upper_inv(x, a, b, p, 64);
        if (!arb_is_zero(x))
            TEST_FUNCTION_FAIL("q = 1\n");

        /* The same values for inexact a and b. */
        mag_set_ui_2exp_si(arb_radref(a), 1, -30);
        mag_set_ui_2exp_si(arb_radref(b), 1, -30);

        arb_zero(p);
        arb_hypgeom_beta_lower_inv(x, a, b, p, 64);
        if (!arb_is_zero(x))
            TEST_FUNCTION_FAIL("p = 0, inexact a and b\n");

        arb_one(p);
        arb_hypgeom_beta_lower_inv(x, a, b, p, 64);
        if (!arb_is_one(x))
            TEST_FUNCTION_FAIL("p = 1, inexact a and b\n");

        mag_zero(arb_radref(a));
        mag_zero(arb_radref(b));

        arb_set_si(p, -1);
        arb_hypgeom_beta_lower_inv(x, a, b, p, 64);
        if (arb_is_finite(x))
            TEST_FUNCTION_FAIL("p < 0\n");

        arb_set_ui(p, 2);
        arb_hypgeom_beta_lower_inv(x, a, b, p, 64);
        if (arb_is_finite(x))
            TEST_FUNCTION_FAIL("p > 1\n");

        arb_set_d(p, 0.25);
        arb_zero(a);
        arb_hypgeom_beta_lower_inv(x, a, b, p, 64);
        if (arb_is_finite(x))
            TEST_FUNCTION_FAIL("a = 0\n");

        arb_set_ui(a, 2);
        arb_set_si(b, -2);
        arb_hypgeom_beta_lower_inv(x, a, b, p, 64);
        if (arb_is_finite(x))
            TEST_FUNCTION_FAIL("b < 0\n");

        arb_clear(a);
        arb_clear(b);
        arb_clear(p);
        arb_clear(x);
    }

    TEST_FUNCTION_END(state);
}
