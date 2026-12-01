/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include "acb.h"
#include "dfloat.h"
#include "geom2d.h"

/* the Gaussian integers of norm 25 */
static const signed char circle_pts[12][2] = {
    {5, 0}, {4, 3}, {3, 4}, {0, 5}, {-3, 4}, {-4, 3},
    {-5, 0}, {-4, -3}, {-3, -4}, {0, -5}, {3, -4}, {4, -3},
};

static int
randtest_point(gr_ptr x, int small, flint_rand_t state, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    gr_ptr t, u;

    if (!small)
        return gr_randtest(x, state, ctx);

    /* gr_randtest_small only generates rational numbers over qqbar and ca */
    GR_TMP_INIT2(t, u, ctx);
    status |= gr_randtest_small(x, state, ctx);
    status |= gr_randtest_small(t, state, ctx);
    if (gr_i(u, ctx) == GR_SUCCESS)
        status |= gr_addmul(x, t, u, ctx);
    GR_TMP_CLEAR2(t, u, ctx);

    return status;
}

static int
set_gaussian(gr_ptr x, slong re, slong im, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;

    if (im == 0)
        return gr_set_si(x, re, ctx);

    status |= gr_i(x, ctx);
    status |= gr_mul_si(x, x, im, ctx);
    status |= gr_add_si(x, x, re, ctx);

    return status;
}

/* A random integer in [-3, 3], or a random point of norm 25 if circle */
static int
randtest_pattern(gr_ptr t, int circle, flint_rand_t state, gr_ctx_t ctx)
{
    ulong k;

    if (!circle)
        return gr_set_si(t, (slong) n_randint(state, 7) - 3, ctx);

    k = n_randint(state, 12);
    return set_gaussian(t, circle_pts[k][0], circle_pts[k][1], ctx);
}

/* Groups of points on lines and circles, each the image of a pattern by a
   random similarity z -> c + s z, either generic or with Gaussian integer
   coefficients (which keeps the points exact over floating-point types),
   interleaved with random points, in random order. Each line or circle
   passes through the previous point half of the time. */
static int
randtest_degenerate(gr_ptr res, slong n, int small, flint_rand_t state, gr_ctx_t ctx)
{
    int status = GR_SUCCESS, circle = 0;
    slong sz = ctx->sizeof_elem, left = 0, i;
    gr_ptr c, s, t;

    GR_TMP_INIT3(c, s, t, ctx);

    for (i = 0; i < n; i++)
    {
        gr_ptr x = GR_ENTRY(res, i, sz);

        if (left == 0 && n_randint(state, 4) == 0)
        {
            status |= randtest_point(x, small, state, ctx);
            continue;
        }

        if (left == 0)
        {
            circle = n_randint(state, 2);
            left = 3 + circle + n_randint(state, 3);

            if (n_randint(state, 2))
            {
                status |= randtest_point(c, small, state, ctx);
                status |= randtest_point(s, small, state, ctx);
            }
            else
            {
                status |= set_gaussian(c, (slong) n_randint(state, 17) - 8,
                                       (slong) n_randint(state, 17) - 8, ctx);
                status |= set_gaussian(s, (slong) n_randint(state, 7) - 3,
                                       (slong) n_randint(state, 7) - 3, ctx);
            }

            if (i > 0 && n_randint(state, 2))
            {
                status |= randtest_pattern(t, circle, state, ctx);
                status |= gr_mul(c, s, t, ctx);
                status |= gr_sub(c, GR_ENTRY(res, i - 1, sz), c, ctx);
            }
        }

        status |= randtest_pattern(t, circle, state, ctx);
        status |= gr_mul(x, s, t, ctx);
        status |= gr_add(x, x, c, ctx);
        left--;
    }

    for (i = n - 1; i > 0; i--)
        gr_swap(GR_ENTRY(res, i, sz), GR_ENTRY(res, n_randint(state, i + 1), sz), ctx);

    GR_TMP_CLEAR3(c, s, t, ctx);

    return status;
}

int
geom2d_randtest(gr_ptr res, slong n, flint_rand_t state, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    int exact = n_randint(state, 2);
    /* keep exact algebraic numbers of small degree and height */
    int small = (gr_ctx_is_exact(ctx) == T_TRUE && ctx->which_ring != GR_CTX_FMPZI);
    slong i;

    if (n_randint(state, 3) == 0
            || randtest_degenerate(res, n, small, state, ctx) != GR_SUCCESS)
        for (i = 0; i < n; i++)
            status |= randtest_point(GR_ENTRY(res, i, ctx->sizeof_elem), small, state, ctx);

    if (ctx->which_ring == GR_CTX_CC_ACB && exact)
        for (i = 0; i < n; i++)
            acb_get_mid((acb_ptr) res + i, (acb_srcptr) res + i);

    if ((ctx->which_ring == GR_CTX_DFLOAT_BALL
                || ctx->which_ring == GR_CTX_DFLOAT_COMPLEX_BALL) && exact)
    {
        slong m = DFLOAT_CTX_N(ctx);

        for (i = 0; i < n; i++)
        {
            double * x = GR_ENTRY(res, i, ctx->sizeof_elem);

            x[m] = 0.0;
            if (ctx->which_ring == GR_CTX_DFLOAT_COMPLEX_BALL)
                x[2 * m + 1] = 0.0;
        }
    }

    return status;
}
