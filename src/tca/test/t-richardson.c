/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "test_helpers.h"
#include "fmpq.h"
#include "acb.h"
#include "gr_special.h"
#include "gr_tower.h"
#include "tca.h"

/*
    Random positive real numbers in the tca field, built from rationals,
    square roots, exp, log, sums and products, and identities between
    them which require the relation search.
*/

/* Numbers of moderate size are used as arguments of exp, so that
   enclosures remain representable (exp(exp(exp(3))) is not). */
static void
random_positive(gr_ptr res, flint_rand_t state, slong depth, int small, gr_ctx_t K)
{
    int which = n_randint(state, depth == 0 ? 2 : 6);

    if (small && which == 3)
        which = 4;

    switch (which)
    {
        case 0:
            GR_MUST_SUCCEED(gr_set_ui(res, 1 + n_randint(state, 5), K));
            break;
        case 1:
            {
                fmpq_t q;
                fmpq_init(q);
                fmpq_set_si(q, 1 + n_randint(state, 5), 1 + n_randint(state, 4));
                GR_MUST_SUCCEED(gr_set_fmpq(res, q, K));
                fmpq_clear(q);
            }
            break;
        case 2:
            random_positive(res, state, depth - 1, small, K);
            GR_MUST_SUCCEED(gr_sqrt(res, res, K));
            break;
        case 3:
            random_positive(res, state, depth - 1, 1, K);
            GR_MUST_SUCCEED(gr_exp(res, res, K));
            break;
        case 4:
            {
                /* log of something > 1 */
                gr_ptr t;
                GR_TMP_INIT(t, K);
                random_positive(t, state, depth - 1, small, K);
                GR_MUST_SUCCEED(gr_add_ui(t, t, 1, K));
                GR_MUST_SUCCEED(gr_log(res, t, K));
                GR_TMP_CLEAR(t, K);
            }
            break;
        default:
            {
                gr_ptr t;
                GR_TMP_INIT(t, K);
                random_positive(res, state, depth - 1, small, K);
                random_positive(t, state, depth - 1, small, K);
                if (n_randint(state, 2))
                    GR_MUST_SUCCEED(gr_add(res, res, t, K));
                else
                    GR_MUST_SUCCEED(gr_mul(res, res, t, K));
                GR_TMP_CLEAR(t, K);
            }
            break;
    }
}

/*
    A zero test whose relation search changes the layout of the tower (a
    basis generator inserted below the generators involved) must not
    evaluate the element in the old layout afterwards: with exp(i) in
    the element, (atan(tan(260515)) - 260515 + 82924 pi) (exp(i) + 1),
    which is zero, was claimed nonzero.
*/
static void
check_layout_change(gr_ctx_t QQ)
{
    gr_ctx_t K;
    gr_ptr e, x, t;
    truth_t r;
    int unlimited;

    for (unlimited = 0; unlimited <= 1; unlimited++)
    {
        gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS | (unlimited ? TCA_UNLIMITED : 0));
        GR_TMP_INIT3(e, x, t, K);

        GR_MUST_SUCCEED(gr_i(e, K));
        GR_MUST_SUCCEED(gr_exp(e, e, K));

        GR_MUST_SUCCEED(gr_set_ui(x, 260515, K));
        GR_MUST_SUCCEED(gr_tan(x, x, K));
        GR_MUST_SUCCEED(gr_atan(x, x, K));
        GR_MUST_SUCCEED(gr_sub_ui(x, x, 260515, K));
        GR_MUST_SUCCEED(gr_pi(t, K));
        GR_MUST_SUCCEED(gr_mul_ui(t, t, 82924, K));
        GR_MUST_SUCCEED(gr_add(x, x, t, K));
        GR_MUST_SUCCEED(gr_add_ui(t, e, 1, K));
        GR_MUST_SUCCEED(gr_mul(x, x, t, K));

        /* the operations do not write to their operands: the zero test
           changes the layout of the tower of x, after which x is read by
           an addition, a comparison and a printing in the reduced form,
           and x is the same bytes throughout (its data would have been
           converted to the new context in place) */
        {
            tca_struct before = *((tca_struct *) x);
            char * str;

            r = gr_is_zero(x, K);
            if (r == T_FALSE || (unlimited && r != T_TRUE))
            {
                flint_printf("FAIL: layout change in the zero test (unlimited = %d, result %d)\n", unlimited, (int) r);
                gr_println(x, K);
                flint_abort();
            }

            GR_MUST_SUCCEED(gr_add(t, x, x, K));
            GR_MUST_SUCCEED(gr_mul(t, t, x, K));
            (void) gr_equal(t, x, K);
            tca_ctx_set_print(K, GR_TOWER_PRINT_SYMBOLIC | GR_TOWER_PRINT_DEFS | GR_TOWER_PRINT_REDUCED, 0);
            GR_MUST_SUCCEED(gr_get_str(&str, x, K));
            flint_free(str);
            if (memcmp(&before, x, sizeof(tca_struct)) != 0)
            {
                flint_printf("FAIL: an operand was written to (unlimited = %d)\n", unlimited);
                flint_abort();
            }
        }

        GR_TMP_CLEAR3(e, x, t, K);
        gr_ctx_clear(K);
    }
}

/*
    Cases which did not finish: a small number next to a zero algebraic
    part in a field of large degree (numerical separation before the
    inversion), and atan of a quotient with transcendental generators
    over a cyclotomic field of degree 120 (no nested inversion of the
    denominator; log arguments separated from 0 and 1 numerically).
*/
static void
check_large_fields(gr_ctx_t QQ)
{
    gr_ctx_t K;
    gr_ptr a, b, x, y, t, pi;

    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT5(a, b, x, y, t, K);
    GR_TMP_INIT(pi, K);
    GR_MUST_SUCCEED(gr_pi(pi, K));

    /* a = 4 + sin(53 pi/21), b = 4 - sin(3 pi/38) */
    GR_MUST_SUCCEED(gr_mul_ui(a, pi, 53, K));
    GR_MUST_SUCCEED(gr_div_ui(a, a, 21, K));
    GR_MUST_SUCCEED(gr_sin(a, a, K));
    GR_MUST_SUCCEED(gr_add_ui(a, a, 4, K));
    GR_MUST_SUCCEED(gr_mul_ui(b, pi, 3, K));
    GR_MUST_SUCCEED(gr_div_ui(b, b, 38, K));
    GR_MUST_SUCCEED(gr_sin(b, b, K));
    GR_MUST_SUCCEED(gr_neg(b, b, K));
    GR_MUST_SUCCEED(gr_add_ui(b, b, 4, K));
    /* x = sqrt(a b) - sqrt(a) sqrt(b) + exp(-264) */
    GR_MUST_SUCCEED(gr_mul(x, a, b, K));
    GR_MUST_SUCCEED(gr_sqrt(x, x, K));
    GR_MUST_SUCCEED(gr_sqrt(y, a, K));
    GR_MUST_SUCCEED(gr_sqrt(t, b, K));
    GR_MUST_SUCCEED(gr_mul(y, y, t, K));
    GR_MUST_SUCCEED(gr_sub(x, x, y, K));
    GR_MUST_SUCCEED(gr_set_si(t, -264, K));
    GR_MUST_SUCCEED(gr_exp(t, t, K));
    GR_MUST_SUCCEED(gr_add(x, x, t, K));
    if (gr_is_zero(x, K) != T_FALSE)
    {
        flint_printf("FAIL: e^-264 next to a zero algebraic part\n");
        flint_abort();
    }

    /* atan((a + b) / (1 - a b)) with a = cos(2 pi/31) + sqrt(2)/2,
       b = log(14/3): ab > 1, so that atan(a) + atan(b) differs by pi */
    GR_MUST_SUCCEED(gr_mul_ui(a, pi, 2, K));
    GR_MUST_SUCCEED(gr_div_ui(a, a, 31, K));
    GR_MUST_SUCCEED(gr_cos(a, a, K));
    GR_MUST_SUCCEED(gr_set_ui(t, 2, K));
    GR_MUST_SUCCEED(gr_sqrt(t, t, K));
    GR_MUST_SUCCEED(gr_div_ui(t, t, 2, K));
    GR_MUST_SUCCEED(gr_add(a, a, t, K));
    GR_MUST_SUCCEED(gr_set_ui(b, 14, K));
    GR_MUST_SUCCEED(gr_div_ui(b, b, 3, K));
    GR_MUST_SUCCEED(gr_log(b, b, K));
    GR_MUST_SUCCEED(gr_add(x, a, b, K));
    GR_MUST_SUCCEED(gr_mul(y, a, b, K));
    GR_MUST_SUCCEED(gr_sub_ui(y, y, 1, K));
    GR_MUST_SUCCEED(gr_neg(y, y, K));
    GR_MUST_SUCCEED(gr_div(x, x, y, K));
    GR_MUST_SUCCEED(gr_atan(x, x, K));
    GR_MUST_SUCCEED(gr_atan(a, a, K));
    GR_MUST_SUCCEED(gr_atan(b, b, K));
    GR_MUST_SUCCEED(gr_add(a, a, b, K));
    GR_MUST_SUCCEED(gr_sub(x, a, x, K));
    GR_MUST_SUCCEED(gr_sub(x, x, pi, K));
    if (gr_is_zero(x, K) != T_TRUE)
    {
        flint_printf("FAIL: atan addition over a cyclotomic field of degree 120\n");
        gr_println(x, K);
        flint_abort();
    }

    GR_TMP_CLEAR5(a, b, x, y, t, K);
    GR_TMP_CLEAR(pi, K);
    gr_ctx_clear(K);
}

/*
    A live element of a tower which a later zero test simplifies prints
    in the simplified form: with sqrt(e) and e^(1/2) in one tower, the
    zero test of their difference makes sqrt(e) = e^(1/2), and
    sqrt(e) + e^(1/2), computed before, then prints as 2 e^(1/2).
*/
static void
check_print_after_simplification(gr_ctx_t QQ)
{
    gr_ctx_t K;
    gr_ptr r, h, s, d;
    char * str;

    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT4(r, h, s, d, K);

    GR_MUST_SUCCEED(gr_one(r, K));
    GR_MUST_SUCCEED(gr_exp(r, r, K));
    GR_MUST_SUCCEED(gr_sqrt(r, r, K));
    GR_MUST_SUCCEED(gr_set_ui(h, 1, K));
    GR_MUST_SUCCEED(gr_div_ui(h, h, 2, K));
    GR_MUST_SUCCEED(gr_exp(h, h, K));
    GR_MUST_SUCCEED(gr_add(s, r, h, K));
    GR_MUST_SUCCEED(gr_sub(d, r, h, K));

    if (gr_is_zero(d, K) != T_TRUE)
    {
        flint_printf("FAIL: sqrt(e) = e^(1/2)\n");
        flint_abort();
    }

    /* by default, s prints as stored (with sqrt(e), which reads back
       to an equal element); with GR_TOWER_PRINT_REDUCED, in the current
       form of the tower */
    GR_MUST_SUCCEED(gr_get_str(&str, s, K));
    if (strstr(str, "sqrt") == NULL)
    {
        flint_printf("FAIL: element reduced by printing: %s\n", str);
        flint_abort();
    }
    GR_MUST_SUCCEED(gr_set_str(d, str, K));
    if (gr_equal(d, s, K) != T_TRUE)
    {
        flint_printf("FAIL: printed form of a stale element read back: %s\n", str);
        flint_abort();
    }
    flint_free(str);

    tca_ctx_set_print(K, GR_TOWER_PRINT_SYMBOLIC | GR_TOWER_PRINT_DEFS | GR_TOWER_PRINT_REDUCED, 0);
    GR_MUST_SUCCEED(gr_get_str(&str, s, K));
    if (strstr(str, "sqrt") != NULL)
    {
        flint_printf("FAIL: element printed in the old form of its tower: %s\n", str);
        flint_abort();
    }
    flint_free(str);

    GR_TMP_CLEAR4(r, h, s, d, K);
    gr_ctx_clear(K);
}

/* relations flow between towers: sqrt(e) = e^(1/2), found in a tower
   which is then freed, holds at once when the two meet again in a new
   tower (the records of the context), and not with the option off */
static void
check_relation_flow(gr_ctx_t QQ)
{
    slong flow;

    for (flow = 1; flow >= 0; flow--)
    {
        gr_ctx_t K;
        gr_ptr r, h, s, d;
        char * str;

        gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
        GR_MUST_SUCCEED(tca_ctx_set_option(K, GR_TOWER_OPT_RELATION_FLOW, flow));
        GR_TMP_INIT4(r, h, s, d, K);

        GR_MUST_SUCCEED(gr_one(r, K));
        GR_MUST_SUCCEED(gr_exp(r, r, K));
        GR_MUST_SUCCEED(gr_sqrt(r, r, K));
        GR_MUST_SUCCEED(gr_set_ui(h, 1, K));
        GR_MUST_SUCCEED(gr_div_ui(h, h, 2, K));
        GR_MUST_SUCCEED(gr_exp(h, h, K));
        GR_MUST_SUCCEED(gr_sub(d, r, h, K));
        if (gr_is_zero(d, K) != T_TRUE)
        {
            flint_printf("FAIL: sqrt(e) = e^(1/2)\n");
            flint_abort();
        }
        /* the common tower is freed with its only element (the count of
           towers runs the collection) */
        GR_MUST_SUCCEED(gr_zero(d, K));
        (void) tca_ctx_num_towers(K);

        GR_MUST_SUCCEED(gr_add(s, r, h, K));
        GR_MUST_SUCCEED(gr_get_str(&str, s, K));
        if ((strstr(str, "sqrt") == NULL) != (flow == 1))
        {
            flint_printf("FAIL: relation flow %wd: sqrt(e) + e^(1/2) = %s\n", flow, str);
            flint_abort();
        }
        flint_free(str);
        GR_MUST_SUCCEED(gr_mul_ui(h, h, 2, K));
        if (gr_equal(s, h, K) != T_TRUE)
        {
            flint_printf("FAIL: sqrt(e) + e^(1/2) = 2 e^(1/2)\n");
            flint_abort();
        }

        GR_TMP_CLEAR4(r, h, s, d, K);
        gr_ctx_clear(K);
    }
}

/* A binary operation uses a third tower only when it is exactly the
   tower a merge would build: sqrt(2) sqrt(3) lives in Q(sqrt 2, sqrt 3)
   whether or not Q(sqrt 2, sqrt 3, sqrt 5) exists, and a second product
   of the same kind reuses the tower of the first. */
static void
check_tower_reuse(gr_ctx_t QQ)
{
    gr_ctx_t K;
    gr_ptr a, b, c, big, p, q;
    slong lp, lq;
    gr_tower_struct * Tp, * Tq, * Tbig;

    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT5(a, b, c, big, p, K);
    GR_TMP_INIT(q, K);

    GR_MUST_SUCCEED(gr_set_ui(a, 2, K)); GR_MUST_SUCCEED(gr_sqrt(a, a, K));
    GR_MUST_SUCCEED(gr_set_ui(b, 3, K)); GR_MUST_SUCCEED(gr_sqrt(b, b, K));
    GR_MUST_SUCCEED(gr_set_ui(c, 5, K)); GR_MUST_SUCCEED(gr_sqrt(c, c, K));
    GR_MUST_SUCCEED(gr_add(big, a, c, K));
    GR_MUST_SUCCEED(gr_add(big, big, b, K));
    GR_MUST_SUCCEED(gr_mul(p, a, b, K));
    GR_MUST_SUCCEED(gr_add(q, b, a, K));

    Tbig = tca_get_tower(&lp, big, K);
    Tp = tca_get_tower(&lp, p, K);
    Tq = tca_get_tower(&lq, q, K);

    if (gr_tower_length(Tbig) != 3 || gr_tower_length(Tp) != 2 || Tp != Tq || lp != 2 || lq != 2)
    {
        flint_printf("FAIL: tower reuse: lengths %wd, %wd, same tower %d, levels %wd, %wd\n",
            gr_tower_length(Tbig), gr_tower_length(Tp), Tp == Tq, lp, lq);
        flint_abort();
    }

    /* an operand whose tower contains the other is not moved */
    GR_MUST_SUCCEED(gr_mul(q, big, a, K));
    if (tca_get_tower(&lq, q, K) != Tbig)
    {
        flint_printf("FAIL: tower reuse: product with an element of a subfield\n");
        flint_abort();
    }

    GR_TMP_CLEAR5(a, b, c, big, p, K);
    GR_TMP_CLEAR(q, K);
    gr_ctx_clear(K);
}

/* A fraction converted between polynomial contexts with different
   variable orders must keep a denominator with a positive leading
   coefficient: the cube root of a^3, found as a root of X^3 - a^3 over
   the base field and converted back, was pi/(-t + pi) where a is
   -pi/(t - pi), and their difference 0/(-1) was claimed to be nonzero. */
static void
check_renamed_fraction_sign(gr_ctx_t QQ)
{
    int real;
    slong i;
    const char * a[3] = { "pi/(pi - atan(2))", "pi/(pi - exp(1))", "(log(2) + 1)/(pi - log(2))" };

    for (real = 0; real < 2; real++)
    {
        for (i = 0; i < 3; i++)
        {
            gr_ctx_t K;
            gr_ptr x, y, d;
            fmpq_t third;

            /* (GR_TOWER_MERGE_EXPRESS: roots are searched for in the field) */
            gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS | (real ? TCA_REAL : 0));
            GR_TMP_INIT3(x, y, d, K);
            fmpq_init(third);
            fmpq_set_si(third, 1, 3);

            GR_MUST_SUCCEED(gr_set_str(x, a[i], K));
            GR_MUST_SUCCEED(gr_pow_ui(y, x, 3, K));
            GR_MUST_SUCCEED(gr_set_fmpq(d, third, K));
            GR_MUST_SUCCEED(gr_pow(y, y, d, K));
            GR_MUST_SUCCEED(gr_sub(d, y, x, K));

            /* (the wrong answer was that of gr_equal(d, 0)) */
            GR_MUST_SUCCEED(gr_zero(y, K));
            if (gr_is_zero(d, K) != T_TRUE || gr_equal(d, y, K) != T_TRUE || gr_is_one(d, K) != T_FALSE)
            {
                flint_printf("FAIL: (a^3)^(1/3) - a for a = %s (real = %d)\n", a[i], real);
                flint_printf("difference = "); gr_println(d, K);
                flint_abort();
            }

            fmpq_clear(third);
            GR_TMP_CLEAR3(x, y, d, K);
            gr_ctx_clear(K);
        }
    }
}

TEST_FUNCTION_START(tca_richardson, state)
{
    gr_ctx_t QQ, K;
    slong iter;

    gr_ctx_init_fmpq(QQ);

    check_layout_change(QQ);
    check_large_fields(QQ);
    check_print_after_simplification(QQ);
    check_relation_flow(QQ);
    check_tower_reuse(QQ);
    check_renamed_fraction_sign(QQ);

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ptr a, b, x, y, z;
        int which;
        truth_t t;

        gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
        GR_TMP_INIT5(a, b, x, y, z, K);

        random_positive(a, state, 1 + n_randint(state, 3), 1, K);
        random_positive(b, state, 1 + n_randint(state, 3), 1, K);

        which = n_randint(state, 5);

        switch (which)
        {
            case 0:
                /* exp(a) exp(b) = exp(a + b) */
                GR_MUST_SUCCEED(gr_exp(x, a, K));
                GR_MUST_SUCCEED(gr_exp(y, b, K));
                GR_MUST_SUCCEED(gr_mul(x, x, y, K));
                GR_MUST_SUCCEED(gr_add(y, a, b, K));
                GR_MUST_SUCCEED(gr_exp(y, y, K));
                break;
            case 1:
                /* log(a) + log(b) = log(a b) (positive reals) */
                GR_MUST_SUCCEED(gr_log(x, a, K));
                GR_MUST_SUCCEED(gr_log(y, b, K));
                GR_MUST_SUCCEED(gr_add(x, x, y, K));
                GR_MUST_SUCCEED(gr_mul(y, a, b, K));
                GR_MUST_SUCCEED(gr_log(y, y, K));
                break;
            case 2:
                /* exp(log(a)) = a */
                GR_MUST_SUCCEED(gr_log(x, a, K));
                GR_MUST_SUCCEED(gr_exp(x, x, K));
                GR_MUST_SUCCEED(gr_set(y, a, K));
                break;
            case 3:
                /* log(exp(a)) = a (real a) */
                GR_MUST_SUCCEED(gr_exp(x, a, K));
                GR_MUST_SUCCEED(gr_log(x, x, K));
                GR_MUST_SUCCEED(gr_set(y, a, K));
                break;
            default:
                /* exp(a)^n = exp(n a), sqrt(exp(a)) = exp(a/2) */
                {
                    ulong n = 2 + n_randint(state, 3);
                    GR_MUST_SUCCEED(gr_exp(x, a, K));
                    GR_MUST_SUCCEED(gr_pow_ui(x, x, n, K));
                    GR_MUST_SUCCEED(gr_mul_ui(y, a, n, K));
                    GR_MUST_SUCCEED(gr_exp(y, y, K));
                    if (n_randint(state, 2))
                    {
                        GR_MUST_SUCCEED(gr_sqrt(x, x, K));
                        GR_MUST_SUCCEED(gr_div_ui(y, a, 2, K));
                        GR_MUST_SUCCEED(gr_mul_ui(y, y, n, K));
                        GR_MUST_SUCCEED(gr_exp(y, y, K));
                    }
                }
                break;
        }

        t = gr_equal(x, y, K);
        if (t != T_TRUE)
        {
            flint_printf("FAIL: identity %d not proved (%s)\n", which, t == T_FALSE ? "claimed false" : "unknown");
            gr_println(a, K);
            gr_println(b, K);
            gr_println(x, K);
            gr_println(y, K);
            tca_ctx_stats(K);
            {
                slong level;
                gr_tower_print(tca_get_tower(&level, x, K));
                gr_tower_print(tca_get_tower(&level, y, K));
            }
            flint_abort();
        }

        /* a perturbed version is not an identity */
        GR_MUST_SUCCEED(gr_sub(z, x, y, K));
        {
            fmpq_t q;
            fmpq_init(q);
            fmpq_set_si(q, 1 + n_randint(state, 10), 1 + n_randint(state, 10));
            if (n_randint(state, 2))
                fmpq_neg(q, q);
            GR_MUST_SUCCEED(gr_add_fmpq(z, z, q, K));
            fmpq_clear(q);
        }
        if (n_randint(state, 2))
            GR_MUST_SUCCEED(gr_mul(z, z, a, K));

        t = gr_is_zero(z, K);
        if (t != T_FALSE)
        {
            flint_printf("FAIL: perturbed identity %d (%s)\n", which, t == T_TRUE ? "claimed zero" : "unknown");
            gr_println(z, K);
            flint_abort();
        }

        GR_TMP_CLEAR5(a, b, x, y, z, K);
        gr_ctx_clear(K);
    }

    gr_ctx_clear(QQ);

    TEST_FUNCTION_END(state);
}
