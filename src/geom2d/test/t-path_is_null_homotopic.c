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
#include "gr_vec.h"
#include "geom2d_test_helpers.h"

#define PT(i) gr_vec_entry_ptr(pts, (i), ctx)
#define V(i) gr_vec_entry_ptr(loop, (i), ctx)
#define W(i) gr_vec_entry_ptr(work, (i), ctx)

TEST_GR_FUNCTION_START(geom2d_path_is_null_homotopic, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, st, r1, r2, ok, exact, dyadic;
        const char * fail = NULL;
        gr_ctx_t ctx;
        gr_vec_t pts, loop, work;
        gr_ptr t;
        slong npts, n, i, j, k;

        switch (n_randint(state, 10))
        {
            case 0: gr_ctx_init_random(ctx, state); break;
            case 1: gr_ctx_init_fmpzi(ctx); break;
            case 2: gr_ctx_init_complex_qqbar(ctx); break;
            case 3: gr_ctx_init_complex_float_acf(ctx, 2 + n_randint(state, 200)); break;
            case 4: case 5: geom2d_test_ctx_init_dfloat(ctx, state); break;
            default: gr_ctx_init_complex_acb(ctx, 2 + n_randint(state, 200)); break;
        }
        exact = (gr_ctx_is_exact(ctx) == T_TRUE);

        npts = n_randint(state, 5);
        n = n_randint(state, 7);
        gr_vec_init(pts, npts, ctx);
        gr_vec_init(loop, n, ctx);
        gr_vec_init(work, npts + n, ctx);
        t = gr_heap_init(ctx);
        status |= geom2d_randtest(work->entries, npts + n, state, ctx);
        dyadic = geom2d_test_is_dyadic(work->entries, npts + n, ctx);
        for (i = 0; i < npts; i++)
            status |= gr_set(PT(i), W(i), ctx);
        for (i = 0; i < n; i++)
            status |= gr_set(V(i), W(npts + i), ctx);

        st = geom2d_path_is_null_homotopic(&r1, loop, pts, ctx);
        status |= st;

        if ((st & GR_UNABLE) && (ctx->which_ring == GR_CTX_FMPZI
                || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR || dyadic))
            fail = "unexpected failure";
        if (st == GR_SUCCESS && (npts == 0 || n == 0) && r1 != 1)
            fail = "trivial case";

        /* rotation and reversal */
        if (n > 0)
        {
            k = n_randint(state, n);
            gr_vec_set_length(work, n, ctx);
            for (i = 0; i < n; i++)
                status |= gr_set(W(i), V((i + k) % n), ctx);
            st = geom2d_path_is_null_homotopic(&r2, work, pts, ctx);
            if (status == GR_SUCCESS && st == GR_SUCCESS && r1 != r2)
                fail = "rotation";

            for (i = 0; i < n; i++)
                status |= gr_set(W(i), V(n - 1 - i), ctx);
            st = geom2d_path_is_null_homotopic(&r2, work, pts, ctx);
            if (status == GR_SUCCESS && st == GR_SUCCESS && r1 != r2)
                fail = "reversal";
        }

        /* inserting a vertex m on the edge [a, b] does not change the class
           when the closed triangle (a, m, b) contains none of the points, and
           makes a null-homotopic loop nontrivial when it contains one in its
           interior */
        if (n > 0)
        {
            slong inside = 0;

            j = n_randint(state, n);
            gr_vec_set_length(work, n + 1, ctx);
            for (i = 0; i <= j; i++)
                status |= gr_set(W(i), V(i), ctx);
            status |= geom2d_randtest(W(j + 1), 1, state, ctx);
            for (i = j + 1; i < n; i++)
                status |= gr_set(W(i + 1), V(i), ctx);

            for (k = 0, ok = 1; k < npts && ok; k++)
            {
                ok = (geom2d_in_triangle(&r2, PT(k), V(j), W(j + 1), V((j + 1) % n), ctx) == GR_SUCCESS
                      && r2 != 0);
                inside += (ok && r2 > 0);
            }

            st = geom2d_path_is_null_homotopic(&r2, work, pts, ctx);
            if (status == GR_SUCCESS && ok && st == GR_SUCCESS && inside == 0 && r1 != r2)
                fail = "inserted vertex";
            if (status == GR_SUCCESS && ok && st == GR_SUCCESS && inside == 1 && r1 == 1 && r2 != 0)
                fail = "inserted vertex, one point";
        }

        /* a triangle around one of the points, once, twice, or there and
           back */
        if (npts > 0)
        {
            slong e = 1 + n_randint(state, 4), k0 = n_randint(state, npts);
            int expect = 0;

            gr_vec_set_length(work, 8, ctx);
            status |= gr_set_si(W(6), e, ctx);
            status |= gr_i(W(7), ctx);
            status |= gr_mul_si(W(7), W(7), e, ctx);
            status |= gr_add(W(0), PT(k0), W(6), ctx);
            status |= gr_sub(W(1), PT(k0), W(6), ctx);
            status |= gr_add(W(1), W(1), W(7), ctx);
            status |= gr_sub(W(2), PT(k0), W(6), ctx);
            status |= gr_sub(W(2), W(2), W(7), ctx);

            switch (n_randint(state, 3))
            {
                case 0:
                    for (i = 0; i < 3; i++)
                        status |= gr_set(W(i + 3), W(i), ctx);
                    break;
                case 1:
                    status |= gr_set(W(3), W(0), ctx);
                    status |= gr_set(W(4), W(2), ctx);
                    status |= gr_set(W(5), W(1), ctx);
                    expect = 1;
                    break;
                default:
                    status |= gr_set(W(3), W(0), ctx);
                    status |= gr_set(W(4), W(0), ctx);
                    status |= gr_set(W(5), W(0), ctx);
            }

            for (k = 0, ok = 1; k < npts && ok; k++)
                ok = (k == k0 || (geom2d_in_triangle(&r2, PT(k), W(0), W(1), W(2), ctx) == GR_SUCCESS
                                  && r2 < 0));

            gr_vec_set_length(work, 6, ctx);
            st = geom2d_path_is_null_homotopic(&r2, work, pts, ctx);
            if (status == GR_SUCCESS && ok && st == GR_SUCCESS && r2 != expect)
                fail = "triangle";
            if (status == GR_SUCCESS && ok && exact && st != GR_SUCCESS)
                fail = "triangle, unexpected failure";
        }

        /* a point on the path */
        if (npts > 0 && n > 0)
        {
            j = n_randint(state, n);
            k = n_randint(state, npts);
            status |= gr_set(t, PT(k), ctx);
            status |= gr_add(PT(k), V(j), V((j + 1) % n), ctx);
            if (n_randint(state, 2) || !(exact || geom2d_test_is_ball(ctx))
                    || gr_div_si(PT(k), PT(k), 2, ctx) != GR_SUCCESS)
                status |= gr_set(PT(k), V(j), ctx);

            st = geom2d_path_is_null_homotopic(&r2, loop, pts, ctx);
            if (status == GR_SUCCESS && (st == GR_SUCCESS || (exact && st != GR_DOMAIN)))
                fail = "domain";

            status |= gr_set(PT(k), t, ctx);
        }

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\npts = %{gr*}\nloop = %{gr*}\n",
                         fail, ctx, pts->entries, npts, ctx, loop->entries, n, ctx);
            flint_abort();
        }

        count_success += (status == GR_SUCCESS);
        count_domain += ((status & GR_DOMAIN) != 0);
        count_unable += ((status & GR_UNABLE) != 0);

        gr_vec_clear(pts, ctx);
        gr_vec_clear(loop, ctx);
        gr_vec_clear(work, ctx);
        gr_heap_clear(t, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}

#undef PT
#undef V
#undef W
