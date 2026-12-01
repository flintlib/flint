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
#define P1(i) gr_vec_entry_ptr(path1, (i), ctx)
#define P2(i) gr_vec_entry_ptr(path2, (i), ctx)
#define P3(i) gr_vec_entry_ptr(path3, (i), ctx)

TEST_GR_FUNCTION_START(geom2d_path_homotopic, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, st, r1, r2, ok, dyadic;
        const char * fail = NULL;
        gr_ctx_t ctx;
        gr_vec_t pts, loop, path1, path2, path3;
        slong npts, n, i, j, k, inside;

        switch (n_randint(state, 10))
        {
            case 0: gr_ctx_init_random(ctx, state); break;
            case 1: gr_ctx_init_fmpzi(ctx); break;
            case 2: gr_ctx_init_complex_qqbar(ctx); break;
            case 3: gr_ctx_init_complex_float_acf(ctx, 2 + n_randint(state, 200)); break;
            case 4: case 5: geom2d_test_ctx_init_dfloat(ctx, state); break;
            default: gr_ctx_init_complex_acb(ctx, 2 + n_randint(state, 200)); break;
        }

        npts = n_randint(state, 5);
        n = 1 + n_randint(state, 6);
        j = n_randint(state, n);
        gr_vec_init(pts, npts, ctx);
        gr_vec_init(loop, n, ctx);
        gr_vec_init(path1, j + 1, ctx);
        gr_vec_init(path2, n - j + 1, ctx);
        gr_vec_init(path3, n - j, ctx);

        gr_vec_set_length(path3, npts + n, ctx);
        status |= geom2d_randtest(path3->entries, npts + n, state, ctx);
        dyadic = geom2d_test_is_dyadic(path3->entries, npts + n, ctx);
        for (i = 0; i < npts; i++)
            status |= gr_set(PT(i), P3(i), ctx);
        for (i = 0; i < n; i++)
            status |= gr_set(V(i), P3(npts + i), ctx);

        /* the loop as path1 followed by path2 in reverse order, and path2
           without its first vertex */
        for (i = 0; i <= j; i++)
            status |= gr_set(P1(i), V(i), ctx);
        status |= gr_set(P2(0), V(0), ctx);
        for (i = j; i < n; i++)
            status |= gr_set(P2(n - i), V(i), ctx);
        gr_vec_set_length(path3, n - j, ctx);
        for (i = 0; i < n - j; i++)
            status |= gr_set(P3(i), P2(i + 1), ctx);

        st = geom2d_path_homotopic(&r1, path1, path2, pts, ctx);
        status |= st;

        if ((st & GR_UNABLE) && (ctx->which_ring == GR_CTX_FMPZI
                || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR || dyadic))
            fail = "unexpected failure";

        st = geom2d_path_is_null_homotopic(&r2, loop, pts, ctx);
        if (status == GR_SUCCESS && st == GR_SUCCESS && r1 != r2)
            fail = "loop";

        st = geom2d_path_homotopic(&r2, path2, path1, pts, ctx);
        if (status == GR_SUCCESS && st == GR_SUCCESS && r1 != r2)
            fail = "symmetry";

        st = geom2d_path_homotopic(&r2, path1, path3, pts, ctx);
        if (status == GR_SUCCESS && st == GR_SUCCESS && r1 != r2)
            fail = "different endpoints";

        st = geom2d_path_homotopic(&r2, path1, path1, pts, ctx);
        if (status == GR_SUCCESS && st == GR_SUCCESS && r2 != 1)
            fail = "reflexivity";

        /* [a, b] and [a, c, b] are homotopic iff the triangle (a, c, b)
           contains none of the points, assuming that none of them is on its
           boundary */
        gr_vec_set_length(path1, 3, ctx);
        gr_vec_set_length(path2, 3, ctx);
        status |= geom2d_randtest(path1->entries, 3, state, ctx);
        status |= gr_set(P2(0), P1(0), ctx);
        status |= gr_set(P2(1), P1(2), ctx);
        status |= gr_set(P2(2), P1(1), ctx);
        gr_vec_set_length(path1, 2, ctx);

        for (k = 0, ok = 1, inside = 0; k < npts && ok; k++)
        {
            ok = (geom2d_in_triangle(&r2, PT(k), P2(0), P2(1), P2(2), ctx) == GR_SUCCESS
                  && r2 != 0);
            inside += (ok && r2 > 0);
        }

        st = geom2d_path_homotopic(&r2, path1, path2, pts, ctx);
        if (status == GR_SUCCESS && ok && st == GR_SUCCESS && r2 != (inside == 0))
            fail = "triangle";
        if (status == GR_SUCCESS && ok && gr_ctx_is_exact(ctx) == T_TRUE && st != GR_SUCCESS)
            fail = "triangle, unexpected failure";

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\npts = %{gr*}\nloop = %{gr*}\npath1 = %{gr*}\npath2 = %{gr*}\n",
                         fail, ctx, pts->entries, npts, ctx, loop->entries, n, ctx,
                         path1->entries, path1->length, ctx, path2->entries, path2->length, ctx);
            flint_abort();
        }

        count_success += (status == GR_SUCCESS);
        count_domain += ((status & GR_DOMAIN) != 0);
        count_unable += ((status & GR_UNABLE) != 0);

        gr_vec_clear(pts, ctx);
        gr_vec_clear(loop, ctx);
        gr_vec_clear(path1, ctx);
        gr_vec_clear(path2, ctx);
        gr_vec_clear(path3, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}

#undef PT
#undef V
#undef P1
#undef P2
#undef P3
