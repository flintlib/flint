/*
    Copyright (C) 2026 Joel Dahne

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "gr_vec.h"
#include "gr_special.h"
#include "gr_poly.h"
#include "long_extras.h"
#include "arb.h"
#include "acb.h"

typedef int (*bessel_func)(gr_ptr, gr_srcptr, gr_srcptr, gr_ctx_t);
typedef int (*bessel_jet_func)(gr_ptr, gr_srcptr, gr_srcptr, slong, gr_ctx_t);

/* The functions to test, indexed by kind (0 for J and 1 for Y) and
   for the jets by version */
#define NUM_VERSIONS 4
#define DEFAULT 0
#define DIRECT 1
#define COUPLED 2
#define ORDER_RECURRENCE 3

static const char * bessel_name[2] = { "J", "Y" };

static const bessel_func bessel[2] = { gr_bessel_j, gr_bessel_y };

static const bessel_jet_func bessel_jet[2][NUM_VERSIONS] = {
    { gr_bessel_j_jet, gr_bessel_j_jet_direct,
      gr_bessel_j_jet_coupled, gr_bessel_j_jet_order_recurrence },
    { gr_bessel_y_jet, gr_bessel_y_jet_direct,
      gr_bessel_y_jet_coupled, gr_bessel_y_jet_order_recurrence }
};

/*
    Check that the Taylor coefficients satisfy the recurrence from
    https://fungrim.org/entry/9b2f38/ which holds for both J and Y.
*/
int
test_recurrence(flint_rand_t state)
{
    gr_ctx_t ctx;
    gr_ptr res, nu, z, x, tmp;
    slong sz;
    int status = GR_SUCCESS;
    int len;
    int kind = n_randint(state, 2);

    if (n_randint(state, 4) == 0)
        gr_ctx_init_real_arb(ctx, 128);
    else if (n_randint(state, 4) == 0)
        gr_ctx_init_complex_acb(ctx, 128);
    else
        gr_ctx_init_random_commutative_ring(ctx, state);

    sz = ctx->sizeof_elem;

    GR_TMP_INIT4(nu, z, x, tmp, ctx);

    len = n_randint(state, 10);
    res = gr_heap_init_vec(len, ctx);

    if (n_randint(state, 4) == 0)
        status |= gr_set_si(nu, z_randint(state, len + 1), ctx);
    else
        GR_MUST_SUCCEED(gr_randtest(nu, state, ctx));

    if (n_randint(state, 4) == 0)
        GR_MUST_SUCCEED(gr_zero(z, ctx));
    else
        GR_MUST_SUCCEED(gr_randtest(z, state, ctx));

    status |= bessel_jet[kind][DEFAULT](res, nu, z, len, ctx);

    if (status == GR_SUCCESS)
    {
        slong r;

        if (len > 0)
        {
            status |= bessel[kind](tmp, nu, z, ctx);

            if (status == GR_SUCCESS && gr_equal(GR_ENTRY(res, 0, sz), tmp, ctx) == T_FALSE)
            {
                flint_printf("FAIL\n");
                printf("ctx = "); gr_ctx_println(ctx); printf("\n");
                flint_printf("function = %s\n", bessel_name[kind]);
                printf("nu = "); gr_println(nu, ctx); printf("\n");
                printf("z = "); gr_println(z, ctx); printf("\n");
                flint_printf("len = %{slong}\n", len);
                flint_abort();
            }
        }

        for (r = 0; r < len - 4; r++)
        {
            status |= gr_set(x, GR_ENTRY(res, r, sz), ctx);

            status |= gr_mul(tmp, GR_ENTRY(res, r + 1, sz), z, ctx);
            status |= gr_mul_si(tmp, tmp, 2, ctx);
            status |= gr_add(x, x, tmp, ctx);

            status |= gr_sqr(tmp, z, ctx);
            status |= gr_submul(tmp, nu, nu, ctx);
            status |= gr_add_si(tmp, tmp, r * (r + 4) + 4, ctx);
            status |= gr_mul(tmp, tmp, GR_ENTRY(res, r + 2, sz), ctx);
            status |= gr_add(x, x, tmp, ctx);

            status |= gr_mul(tmp, GR_ENTRY(res, r + 3, sz), z, ctx);
            status |= gr_mul_si(tmp, tmp, 2 * r * r + 11 * r + 15, ctx);
            status |= gr_add(x, x, tmp, ctx);

            status |= gr_sqr(tmp, z, ctx);
            status |= gr_mul(tmp, tmp, GR_ENTRY(res, r + 4, sz), ctx);
            status |= gr_mul_si(tmp, tmp, r * r + 7 * r + 12, ctx);
            status |= gr_add(x, x, tmp, ctx);

            if (gr_is_zero(x, ctx) == T_FALSE)
            {
                flint_printf("FAIL\n");
                printf("ctx = "); gr_ctx_println(ctx); printf("\n");
                flint_printf("function = %s\n", bessel_name[kind]);
                printf("nu = "); gr_println(nu, ctx); printf("\n");
                printf("z = "); gr_println(z, ctx); printf("\n");
                flint_printf("len = %{slong}\n", len);
                flint_printf("r = %{slong}\n", r);
                printf("x = "); gr_println(x, ctx); printf("\n");
                flint_abort();
            }
        }
    }

    GR_TMP_CLEAR4(nu, z, x, tmp, ctx);
    gr_heap_clear_vec(res, len, ctx);
    gr_ctx_clear(ctx);

    return status;
}

/*
    Check consistency with
    C(nu, z) = z / 2nu * (C(nu - 1, z) + C(nu + 1, z))
    for C = besselj and C = bessely.
*/
int
test_consistency(flint_rand_t state)
{
    gr_ctx_t ctx;
    gr_ptr res1, res2, res3, nu, z, tmp;
    slong sz;
    int status = GR_SUCCESS;
    int len;
    int kind = n_randint(state, 2);

    if (n_randint(state, 4) == 0)
        gr_ctx_init_real_arb(ctx, 128);
    else if (n_randint(state, 4) == 0)
        gr_ctx_init_complex_acb(ctx, 128);
    else
        gr_ctx_init_random_commutative_ring(ctx, state);

    sz = ctx->sizeof_elem;

    GR_TMP_INIT2(nu, z, ctx);

    len = 1 + n_randint(state, 10);
    res1 = gr_heap_init_vec(len, ctx);
    res2 = gr_heap_init_vec(len, ctx);
    res3 = gr_heap_init_vec(len, ctx);
    tmp = gr_heap_init_vec(len, ctx);

    if (n_randint(state, 4) == 0)
        status |= gr_set_si(nu, z_randint(state, len + 1), ctx);
    else
        GR_MUST_SUCCEED(gr_randtest(nu, state, ctx));

    if (n_randint(state, 4) == 0)
        GR_MUST_SUCCEED(gr_zero(z, ctx));
    else
        GR_MUST_SUCCEED(gr_randtest(z, state, ctx));

    status |= bessel_jet[kind][DEFAULT](res1, nu, z, len, ctx);

    status |= gr_sub_si(tmp, nu, 1, ctx);
    status |= bessel_jet[kind][DEFAULT](res2, tmp, z, len, ctx);

    status |= gr_add_si(tmp, nu, 1, ctx);
    status |= bessel_jet[kind][DEFAULT](res3, tmp, z, len, ctx);

    if (status == GR_SUCCESS)
    {
        status |= _gr_vec_add(res2, res2, res3, len, ctx);

        status |= gr_set(GR_ENTRY(tmp, 0, sz), z, ctx);
        if (len > 1)
            status |= gr_one(GR_ENTRY(tmp, 1, sz), ctx);
        status |= _gr_vec_div_scalar(tmp, tmp, len, nu, ctx);
        status |= _gr_vec_mul_scalar_2exp_si(tmp, tmp, len, -1, ctx);

        status |= _gr_poly_mullow(res3, res2, len, tmp, len, len, ctx);

        if (status == GR_SUCCESS && _gr_vec_equal(res1, res3, len, ctx) == T_FALSE)
        {
            flint_printf("FAIL\n");
            printf("ctx = "); gr_ctx_println(ctx); printf("\n");
            flint_printf("function = %s\n", bessel_name[kind]);
            printf("nu = "); gr_println(nu, ctx); printf("\n");
            printf("z = "); gr_println(z, ctx); printf("\n");
            flint_printf("len = %{slong}\n", len);
            flint_abort();
        }
    }

    GR_TMP_CLEAR2(nu, z, ctx);
    gr_heap_clear_vec(res1, len, ctx);
    gr_heap_clear_vec(res2, len, ctx);
    gr_heap_clear_vec(res3, len, ctx);
    gr_heap_clear_vec(tmp, len, ctx);
    gr_ctx_clear(ctx);

    return status;
}

/*
    Check that the default, direct, coupled and order_recurrence
    versions agree, that the coupled and order_recurrence versions
    fail unless z is known to be nonzero, and that all of them allow
    nu and z to be aliased with entries of res.
*/
int
test_methods(flint_rand_t state)
{
    gr_ctx_t ctx;
    gr_ptr res[NUM_VERSIONS], nu, z;
    int status[NUM_VERSIONS];
    slong len, i, j;
    int kind = n_randint(state, 2);

    if (n_randint(state, 4) == 0)
        gr_ctx_init_real_arb(ctx, 128);
    else if (n_randint(state, 4) == 0)
        gr_ctx_init_complex_acb(ctx, 128);
    else
        gr_ctx_init_random_commutative_ring(ctx, state);

    GR_TMP_INIT2(nu, z, ctx);

    len = n_randint(state, 10);
    for (i = 0; i < NUM_VERSIONS; i++)
        res[i] = gr_heap_init_vec(len, ctx);

    if (n_randint(state, 4) == 0)
        GR_IGNORE(gr_set_si(nu, z_randint(state, len + 1), ctx));
    else
        GR_MUST_SUCCEED(gr_randtest(nu, state, ctx));

    if (n_randint(state, 4) == 0)
        GR_MUST_SUCCEED(gr_zero(z, ctx));
    else
        GR_MUST_SUCCEED(gr_randtest(z, state, ctx));

    for (i = 0; i < NUM_VERSIONS; i++)
        status[i] = bessel_jet[kind][i](res[i], nu, z, len, ctx);

    if (len > 0 && gr_is_zero(z, ctx) != T_FALSE
        && (status[COUPLED] == GR_SUCCESS || status[ORDER_RECURRENCE] == GR_SUCCESS))
    {
        flint_printf("FAIL (recurrence with z not known to be nonzero)\n");
        printf("ctx = "); gr_ctx_println(ctx); printf("\n");
        flint_printf("function = %s\n", bessel_name[kind]);
        printf("nu = "); gr_println(nu, ctx); printf("\n");
        printf("z = "); gr_println(z, ctx); printf("\n");
        flint_printf("len = %{slong}\n", len);
        flint_abort();
    }

    for (i = 0; i < NUM_VERSIONS; i++)
    {
        for (j = i + 1; j < NUM_VERSIONS; j++)
        {
            if (status[i] == GR_SUCCESS && status[j] == GR_SUCCESS &&
                _gr_vec_equal(res[i], res[j], len, ctx) == T_FALSE)
            {
                flint_printf("FAIL (versions %{slong} and %{slong} disagree)\n", i, j);
                printf("ctx = "); gr_ctx_println(ctx); printf("\n");
                flint_printf("function = %s\n", bessel_name[kind]);
                printf("nu = "); gr_println(nu, ctx); printf("\n");
                printf("z = "); gr_println(z, ctx); printf("\n");
                flint_printf("len = %{slong}\n", len);
                printf("res[i] = "); _gr_vec_print(res[i], len, ctx); printf("\n");
                printf("res[j] = "); _gr_vec_print(res[j], len, ctx); printf("\n");
                flint_abort();
            }
        }
    }

    /* Check aliasing of nu and z with entries of res, for one of the
       versions */
    if (len > 0)
    {
        slong sz = ctx->sizeof_elem;
        slong i1 = n_randint(state, len);
        slong i2 = n_randint(state, len);
        gr_ptr res2 = gr_heap_init_vec(len, ctx);
        gr_srcptr nu2 = nu, z2 = z;
        int status2;

        switch (n_randint(state, 3))
        {
            case 0:
                GR_MUST_SUCCEED(gr_set(GR_ENTRY(res2, i1, sz), nu, ctx));
                nu2 = GR_ENTRY(res2, i1, sz);
                break;
            case 1:
                GR_MUST_SUCCEED(gr_set(GR_ENTRY(res2, i2, sz), z, ctx));
                z2 = GR_ENTRY(res2, i2, sz);
                break;
            default:
                GR_MUST_SUCCEED(gr_set(GR_ENTRY(res2, i1, sz), nu, ctx));
                nu2 = GR_ENTRY(res2, i1, sz);
                if (i2 != i1)
                {
                    GR_MUST_SUCCEED(gr_set(GR_ENTRY(res2, i2, sz), z, ctx));
                    z2 = GR_ENTRY(res2, i2, sz);
                }
        }

        i = n_randint(state, NUM_VERSIONS);
        status2 = bessel_jet[kind][i](res2, nu2, z2, len, ctx);

        if (status[i] == GR_SUCCESS && status2 == GR_SUCCESS &&
            _gr_vec_equal(res[i], res2, len, ctx) == T_FALSE)
        {
            flint_printf("FAIL (aliasing, version %{slong})\n", i);
            printf("ctx = "); gr_ctx_println(ctx); printf("\n");
            flint_printf("function = %s\n", bessel_name[kind]);
            printf("nu = "); gr_println(nu, ctx); printf("\n");
            printf("z = "); gr_println(z, ctx); printf("\n");
            flint_printf("len = %{slong}\n", len);
            printf("res = "); _gr_vec_print(res[i], len, ctx); printf("\n");
            printf("res2 = "); _gr_vec_print(res2, len, ctx); printf("\n");
            flint_abort();
        }

        gr_heap_clear_vec(res2, len, ctx);
    }

    GR_TMP_CLEAR2(nu, z, ctx);
    for (i = 0; i < NUM_VERSIONS; i++)
        gr_heap_clear_vec(res[i], len, ctx);
    gr_ctx_clear(ctx);

    return status[0] | status[1] | status[2] | status[3];
}

/*
    For integer nu and z a ball containing zero, check that the jet of
    J is finite, contains the jet at zero and overlaps the jet at the
    midpoint of z. There is no corresponding test for Y, which is
    singular at zero.
*/
int
test_overlapping_zero(flint_rand_t state)
{
    gr_ctx_t ctx, ctx2;
    gr_ptr res1, res2, nu, z, z0;
    slong sz, len, i, prec;
    int status = GR_SUCCESS;
    int real = n_randint(state, 2);

    /* Large enough for nu + j to be exact for |j| < len */
    prec = 8 + n_randint(state, 200);

    /* ctx2 is used for computing reference values with higher precision */
    if (real)
    {
        gr_ctx_init_real_arb(ctx, prec);
        gr_ctx_init_real_arb(ctx2, prec + 100);
    }
    else
    {
        gr_ctx_init_complex_acb(ctx, prec);
        gr_ctx_init_complex_acb(ctx2, prec + 100);
    }

    sz = ctx->sizeof_elem;

    GR_TMP_INIT3(nu, z, z0, ctx);

    len = n_randint(state, 12);
    res1 = gr_heap_init_vec(len, ctx);
    res2 = gr_heap_init_vec(len, ctx);

    status |= gr_set_si(nu, z_randint(state, 10), ctx);

    /* z = [m +/- r] with |m| <= r, for real and imaginary parts */
    for (i = 0; i < (real ? 1 : 2); i++)
    {
        arb_ptr x = real ? (arb_ptr) z : ((i == 0) ? acb_realref((acb_ptr) z) : acb_imagref((acb_ptr) z));

        arb_set_si(x, z_randint(state, 1000));
        arb_mul_2exp_si(x, x, -10 - (slong) n_randint(state, 100));
        arb_add_error_arf(x, arb_midref(x));
        arb_add_error_2exp_si(x, -1 - (slong) n_randint(state, 100));
    }

    if (len > 0 && (gr_bessel_j_jet_coupled(res1, nu, z, len, ctx) == GR_SUCCESS
        || gr_bessel_j_jet_order_recurrence(res1, nu, z, len, ctx) == GR_SUCCESS))
    {
        flint_printf("FAIL (overlapping zero, recurrence succeeded)\n");
        printf("ctx = "); gr_ctx_println(ctx); printf("\n");
        printf("z = "); gr_println(z, ctx); printf("\n");
        flint_abort();
    }

    status |= gr_bessel_j_jet(res1, nu, z, len, ctx);

    if (status != GR_SUCCESS)
    {
        flint_printf("FAIL (overlapping zero, status)\n");
        printf("ctx = "); gr_ctx_println(ctx); printf("\n");
        printf("nu = "); gr_println(nu, ctx); printf("\n");
        printf("z = "); gr_println(z, ctx); printf("\n");
        flint_printf("len = %{slong}\n", len);
        flint_abort();
    }

    for (i = 0; i < len; i++)
    {
        int finite = real ? arb_is_finite(GR_ENTRY(res1, i, sz))
                          : acb_is_finite(GR_ENTRY(res1, i, sz));

        if (!finite)
        {
            flint_printf("FAIL (overlapping zero, not finite)\n");
            printf("ctx = "); gr_ctx_println(ctx); printf("\n");
            printf("nu = "); gr_println(nu, ctx); printf("\n");
            printf("z = "); gr_println(z, ctx); printf("\n");
            flint_printf("len = %{slong}\n", len);
            printf("res1 = "); _gr_vec_print(res1, len, ctx); printf("\n");
            flint_abort();
        }
    }

    for (i = 0; i < 2; i++)
    {
        slong j;
        int contained = 1;

        /* Exact zero and midpoint of z */
        if (i == 0)
            status |= gr_zero(z0, ctx);
        else if (real)
            arb_get_mid_arb(z0, z);
        else
            acb_get_mid(z0, z);

        status |= gr_bessel_j_jet(res2, nu, z0, len, ctx2);

        /* At the midpoint the jet is computed using a different
           method, so we only check for overlap */
        for (j = 0; j < len; j++)
        {
            if (i == 1)
                contained = contained && gr_equal(GR_ENTRY(res1, j, sz), GR_ENTRY(res2, j, sz), ctx) != T_FALSE;
            else if (real)
                contained = contained && arb_contains(GR_ENTRY(res1, j, sz), GR_ENTRY(res2, j, sz));
            else
                contained = contained && acb_contains(GR_ENTRY(res1, j, sz), GR_ENTRY(res2, j, sz));
        }

        if (status == GR_SUCCESS && !contained)
        {
            flint_printf("FAIL (overlapping zero, containment)\n");
            printf("ctx = "); gr_ctx_println(ctx); printf("\n");
            printf("nu = "); gr_println(nu, ctx); printf("\n");
            printf("z = "); gr_println(z, ctx); printf("\n");
            printf("z0 = "); gr_println(z0, ctx); printf("\n");
            flint_printf("len = %{slong}\n", len);
            printf("res1 = "); _gr_vec_print(res1, len, ctx); printf("\n");
            printf("res2 = "); _gr_vec_print(res2, len, ctx); printf("\n");
            flint_abort();
        }
    }

    GR_TMP_CLEAR3(nu, z, z0, ctx);
    gr_heap_clear_vec(res1, len, ctx);
    gr_heap_clear_vec(res2, len, ctx);
    gr_ctx_clear(ctx);
    gr_ctx_clear(ctx2);

    return status;
}

/*
    For z exactly zero and nu an integer that does not fit in a slong,
    check that the jet of J is identically zero.
*/
int
test_zero_large_order(flint_rand_t state)
{
    gr_ctx_t ctx;
    gr_ptr res, nu, z;
    fmpz_t m;
    slong len;
    int status = GR_SUCCESS;

    /* Large enough for nu to be exact */
    if (n_randint(state, 2))
        gr_ctx_init_real_arb(ctx, 300);
    else
        gr_ctx_init_complex_acb(ctx, 300);

    GR_TMP_INIT2(nu, z, ctx);
    fmpz_init(m);

    len = n_randint(state, 12);
    res = gr_heap_init_vec(len, ctx);

    /* |nu| >= 2^FLINT_BITS */
    fmpz_randbits(m, state, FLINT_BITS + 1 + n_randint(state, 200));
    status |= gr_set_fmpz(nu, m, ctx);
    status |= gr_zero(z, ctx);

    GR_MUST_SUCCEED(_gr_vec_randtest(res, state, len, ctx));

    status |= gr_bessel_j_jet(res, nu, z, len, ctx);

    if (status != GR_SUCCESS || _gr_vec_is_zero(res, len, ctx) != T_TRUE)
    {
        flint_printf("FAIL (zero, large order)\n");
        printf("ctx = "); gr_ctx_println(ctx); printf("\n");
        printf("nu = "); gr_println(nu, ctx); printf("\n");
        flint_printf("len = %{slong}\n", len);
        printf("res = "); _gr_vec_print(res, len, ctx); printf("\n");
        flint_abort();
    }

    GR_TMP_CLEAR2(nu, z, ctx);
    fmpz_clear(m);
    gr_heap_clear_vec(res, len, ctx);
    gr_ctx_clear(ctx);

    return status;
}

/*
    Check the order_recurrence version against the direct version
    at higher precision for nu equal to, close to or a ball around an
    integer, where the different cases of the algorithm meet.
*/
int
test_order_recurrence(flint_rand_t state)
{
    gr_ctx_t ctx, ctx2;
    gr_ptr res1, res2, nu, z;
    slong sz, len, i, prec;
    int status = GR_SUCCESS;
    int real = n_randint(state, 2);
    int kind = n_randint(state, 2);

    prec = 32 + n_randint(state, 200);

    if (real)
    {
        gr_ctx_init_real_arb(ctx, prec);
        gr_ctx_init_real_arb(ctx2, prec + 200);
    }
    else
    {
        gr_ctx_init_complex_acb(ctx, prec);
        gr_ctx_init_complex_acb(ctx2, prec + 200);
    }

    sz = ctx->sizeof_elem;

    GR_TMP_INIT2(nu, z, ctx);

    len = n_randint(state, 12);
    res1 = gr_heap_init_vec(len, ctx);
    res2 = gr_heap_init_vec(len, ctx);

    /* nu = integer, integer + 2^-k, integer +/- 2^-k or
       integer + random number */
    {
        arb_ptr x = real ? (arb_ptr) nu : acb_realref((acb_ptr) nu);

        arb_set_si(x, z_randint(state, len + 5));

        switch (n_randint(state, 4))
        {
            case 0:
                break;
            case 1:
                {
                    arb_t e;
                    arb_init(e);
                    arb_one(e);
                    arb_mul_2exp_si(e, e, -(slong) n_randint(state, 2 * prec));
                    if (n_randint(state, 2))
                        arb_neg(e, e);
                    arb_add(x, x, e, ARF_PREC_EXACT);
                    arb_clear(e);
                }
                break;
            case 2:
                arb_add_error_2exp_si(x, -(slong) n_randint(state, 2 * prec));
                break;
            default:
                arb_randtest(x, state, prec, 4);
                arb_add_si(x, x, z_randint(state, len + 5), prec);
        }

        if (!real && n_randint(state, 4) == 0)
        {
            arb_randtest(acb_imagref((acb_ptr) nu), state, prec, 4);
            arb_mul_2exp_si(acb_imagref((acb_ptr) nu), acb_imagref((acb_ptr) nu),
                -(slong) n_randint(state, prec));
        }
    }

    /* z nonzero, with |z| between 2^-4 and 2^6 */
    if (real)
    {
        arb_randtest_positive((arb_ptr) z, state, prec, 2);
        arb_mul_2exp_si((arb_ptr) z, (arb_ptr) z, (slong) n_randint(state, 8) - 4);
        if (n_randint(state, 4) == 0)
            arb_neg((arb_ptr) z, (arb_ptr) z);
    }
    else
    {
        acb_randtest((acb_ptr) z, state, prec, 2);
        acb_mul_2exp_si((acb_ptr) z, (acb_ptr) z, (slong) n_randint(state, 8) - 4);
    }

    status |= bessel_jet[kind][ORDER_RECURRENCE](res1, nu, z, len, ctx);
    status |= bessel_jet[kind][DIRECT](res2, nu, z, len, ctx2);

    if (status == GR_SUCCESS)
    {
        for (i = 0; i < len; i++)
        {
            if (gr_equal(GR_ENTRY(res1, i, sz), GR_ENTRY(res2, i, sz), ctx) == T_FALSE)
            {
                flint_printf("FAIL (order recurrence)\n");
                printf("ctx = "); gr_ctx_println(ctx); printf("\n");
                flint_printf("function = %s\n", bessel_name[kind]);
                printf("nu = "); gr_println(nu, ctx); printf("\n");
                printf("z = "); gr_println(z, ctx); printf("\n");
                flint_printf("len = %{slong}\n", len);
                flint_printf("i = %{slong}\n", i);
                printf("res1 = "); _gr_vec_print(res1, len, ctx); printf("\n");
                printf("res2 = "); _gr_vec_print(res2, len, ctx2); printf("\n");
                flint_abort();
            }
        }
    }

    GR_TMP_CLEAR2(nu, z, ctx);
    gr_heap_clear_vec(res1, len, ctx);
    gr_heap_clear_vec(res2, len, ctx);
    gr_ctx_clear(ctx);
    gr_ctx_clear(ctx2);

    return status;
}

/* All tests except test_overlapping_zero and test_zero_large_order,
   which are for J only, pick J or Y at random */
TEST_FUNCTION_START(gr_bessel_jy_jet, state)
{
    slong iter;

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
        test_recurrence(state);

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
        test_consistency(state);

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
        test_methods(state);

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
        test_overlapping_zero(state);

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
        test_zero_large_order(state);

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
        test_order_recurrence(state);

    TEST_FUNCTION_END(state);
}
