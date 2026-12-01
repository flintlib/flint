/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "gr_vec.h"
#include "geom2d_test_helpers.h"

#define P(i) gr_vec_entry_ptr(pts, (i), ctx)
#define H(i) P(hull_idx[i])

TEST_GR_FUNCTION_START(geom2d_convex_hull, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, r;
        const char * fail = NULL;
        gr_ctx_t ctx;
        gr_vec_t pts;
        fmpz_vec_t hull;
        slong n, len, i, j, * hull_idx, * count;

        switch (n_randint(state, 10))
        {
            case 0: gr_ctx_init_random(ctx, state); break;
            case 1: gr_ctx_init_fmpzi(ctx); break;
            case 2: gr_ctx_init_complex_qqbar(ctx); break;
            case 3: gr_ctx_init_complex_float_acf(ctx, 2 + n_randint(state, 200)); break;
            case 4: case 5: geom2d_test_ctx_init_dfloat(ctx, state); break;
            default: gr_ctx_init_complex_acb(ctx, 2 + n_randint(state, 200)); break;
        }

        /* sometimes more points over rings with fast predicates */
        if ((ctx->which_ring == GR_CTX_FMPZI || ctx->which_ring == GR_CTX_COMPLEX_FLOAT_ACF
                    || geom2d_test_is_ball(ctx) || geom2d_test_is_dfloat(ctx))
                && n_randint(state, 8) == 0)
            n = n_randint(state, n_randint(state, 8) ? 200 : 1000);
        else
            n = n_randint(state, 12);

        gr_vec_init(pts, n, ctx);
        fmpz_vec_init(hull, n_randint(state, 3));
        hull_idx = flint_malloc((n + 1) * sizeof(slong));
        count = flint_calloc(n + 1, sizeof(slong));
        status |= geom2d_randtest(pts->entries, n, state, ctx);

        if (n_randint(state, 4) == 0)
            for (i = 0; i < n; i++)
                status |= gr_mul_si(P(i), P(i), 4, ctx);

        status |= geom2d_convex_hull(hull, pts, ctx);
        len = fmpz_vec_length(hull);

        if (status != GR_SUCCESS && (ctx->which_ring == GR_CTX_FMPZI
                || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR
                || geom2d_test_is_dyadic(pts->entries, n, ctx)))
            fail = "unexpected failure";

        if (status == GR_SUCCESS && ((len == 0) != (n == 0) || len > n))
            fail = "length";

        for (i = 0; i < len && status == GR_SUCCESS && fail == NULL; i++)
        {
            hull_idx[i] = fmpz_get_si(fmpz_vec_entry_ptr(hull, i));
            if (hull_idx[i] < 0 || hull_idx[i] >= n || count[hull_idx[i]]++ != 0)
                fail = "indices";
            for (j = 0; j < hull_idx[i] && fail == NULL; j++)
                if (geom2d_cmp_lex(&r, P(j), H(i), ctx) == GR_SUCCESS && r == 0)
                    fail = "first occurrence";
        }

        /* hull[0] is the least point, the hull is strictly convex and
           counterclockwise, and all points lie in it */
        for (j = 0; j < n && status == GR_SUCCESS && fail == NULL; j++)
        {
            if (geom2d_cmp_lex(&r, H(0), P(j), ctx) == GR_SUCCESS
                    && (r > 0 || (len == 1 && r != 0)))
                fail = "least point";
        }

        if (status == GR_SUCCESS && fail == NULL && len == 2)
            for (j = 0; j < n && fail == NULL; j++)
                if (geom2d_on_segment(&r, P(j), H(0), H(1), ctx) == GR_SUCCESS && r < 0)
                    fail = "segment";

        for (i = 0; i < len && len >= 3 && status == GR_SUCCESS && fail == NULL; i++)
        {
            if (geom2d_orient(&r, H(i), H((i + 1) % len), H((i + 2) % len), ctx) == GR_SUCCESS
                    && r <= 0)
                fail = "convexity";
            if (i >= 1 && i + 1 < len
                    && geom2d_orient(&r, H(0), H(i), H(i + 1), ctx) == GR_SUCCESS
                    && r <= 0)
                fail = "convexity";
            for (j = 0; j < n && fail == NULL; j++)
                if (geom2d_orient(&r, H(i), H((i + 1) % len), P(j), ctx) == GR_SUCCESS
                        && r < 0)
                    fail = "point outside";
        }

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\npts = %{gr*}\nhull = %{fmpz*}\n",
                         fail, ctx, pts->entries, n, ctx, hull->entries, len);
            flint_abort();
        }

        count_success += (status == GR_SUCCESS);
        count_domain += ((status & GR_DOMAIN) != 0);
        count_unable += ((status & GR_UNABLE) != 0);

        gr_vec_clear(pts, ctx);
        fmpz_vec_clear(hull);
        flint_free(hull_idx);
        flint_free(count);
        gr_ctx_clear(ctx);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}

#undef P
#undef H
