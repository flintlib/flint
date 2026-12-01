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
#define W(i) gr_vec_entry_ptr(cvert, (i), ctx)
#define C(i) fmpz_get_si(fmpz_vec_entry_ptr(cell, (i)))
#define Q(i) gr_vec_entry_ptr(qpts, (i), R)
#define V(i) gr_vec_entry_ptr(vert, (i), R)
#define RAD(i) gr_vec_entry_ptr(rad, (i), R)

TEST_GR_FUNCTION_START(geom2d_voronoi, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, st = GR_SUCCESS, exact, r;
        const char * fail = NULL;
        gr_ctx_t ctx, R;
        gr_vec_t pts, cvert, work, qpts, vert, rad;
        gr_ptr u, r1, r2, z, d;
        fmpz_vec_t cell;
        geom2d_delaunay_t D;
        slong n, len, ninf, nout, p = 0, q, i, j, h, t;

        switch (n_randint(state, 10))
        {
            case 0: gr_ctx_init_random(ctx, state); break;
            case 1: case 2: gr_ctx_init_fmpzi(ctx); break;
            case 3: case 4: gr_ctx_init_complex_qqbar(ctx); break;
            case 5: gr_ctx_init_complex_float_acf(ctx, 2 + n_randint(state, 200)); break;
            case 6: case 7: geom2d_test_ctx_init_dfloat(ctx, state); break;
            default: gr_ctx_init_complex_acb(ctx, 2 + n_randint(state, 200)); break;
        }
        exact = (ctx->which_ring == GR_CTX_FMPZI
                 || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR);

        gr_ctx_init_complex_qqbar(R);
        geom2d_delaunay_init(D);
        fmpz_vec_init(cell, n_randint(state, 3));
        n = n_randint(state, 9);
        gr_vec_init(pts, n, ctx);
        gr_vec_init(cvert, n_randint(state, 3), ctx);
        gr_vec_init(work, 0, ctx);
        gr_vec_init(qpts, n, R);
        gr_vec_init(vert, 0, R);
        gr_vec_init(rad, 0, R);
        u = gr_heap_init(ctx);
        r1 = gr_heap_init(ctx);
        r2 = gr_heap_init(ctx);
        z = gr_heap_init(R);
        d = gr_heap_init(R);

        status |= geom2d_randtest(pts->entries, n, state, ctx);
        status |= geom2d_delaunay(D, pts, ctx);

        /* vertices in ctx: centers of the circumcircles of the triangles */
        if (status == GR_SUCCESS)
        {
            st = geom2d_voronoi_vertices(cvert, D, pts, ctx);

            if (st != GR_SUCCESS && ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR)
                fail = "geom2d_voronoi_vertices: unexpected failure";

            if (st == GR_SUCCESS && cvert->length != D->num_vertices)
                fail = "geom2d_voronoi_vertices: length";

            for (t = 0; t < D->num_triangles && st == GR_SUCCESS && fail == NULL; t++)
            {
                h = D->triangle_edge[t];
                st |= gr_sub(u, P(D->origin[h]), W(D->triangle_vertex[t]), ctx);
                st |= gr_abs2(r1, u, ctx);
                for (i = 0; i < 2; i++)
                {
                    h = D->next[h];
                    st |= gr_sub(u, P(D->origin[h]), W(D->triangle_vertex[t]), ctx);
                    st |= gr_abs2(r2, u, ctx);
                    if (st == GR_SUCCESS && (gr_ctx_is_exact(ctx) == T_TRUE
                                             || geom2d_test_is_ball(ctx))
                            && gr_equal(r1, r2, ctx) == T_FALSE)
                        fail = "geom2d_voronoi_vertices: circumcenter";
                }
            }

            if (st == GR_SUCCESS && fail == NULL)
            {
                st |= gr_vec_set(work, pts, ctx);
                st |= geom2d_voronoi_vertices(work, D, work, ctx);
                if (st == GR_SUCCESS && (work->length != cvert->length
                        || _gr_vec_equal(work->entries, cvert->entries, cvert->length, ctx) == T_FALSE))
                    fail = "geom2d_voronoi_vertices: aliasing";
            }
        }

        /* exact vertices and squared radii of the circles */
        if (status == GR_SUCCESS && exact && fail == NULL)
        {
            for (i = 0; i < n; i++)
                status |= gr_set_other(Q(i), gr_vec_entry_srcptr(pts, i, ctx), ctx, R);
            status |= geom2d_voronoi_vertices(vert, D, qpts, R);
            gr_vec_set_length(rad, D->num_vertices, R);
            for (t = 0; t < D->num_triangles; t++)
            {
                status |= gr_sub(z, V(D->triangle_vertex[t]), Q(D->origin[D->triangle_edge[t]]), R);
                status |= gr_abs2(RAD(D->triangle_vertex[t]), z, R);
            }
            if (status != GR_SUCCESS)
                fail = "geom2d_voronoi_vertices: unexpected failure";
        }

        for (p = 0; p < n && status == GR_SUCCESS && fail == NULL; p++)
        {
            geom2d_voronoi_cell(cell, D, p);
            len = fmpz_vec_length(cell);
            q = (D->point_edge[p] < 0) ? p : D->origin[D->point_edge[p]];

            if (D->num_edges == 0 && len != 0)
                fail = "geom2d_voronoi_cell: whole plane";

            /* one passage through infinity for each passage of the outer
               face around the point */
            for (h = 0, nout = 0; h < 2 * D->num_edges; h++)
                nout += (D->origin[h] == q && D->triangle[h] < 0);
            for (i = 0, ninf = 0; i < len; i++)
                ninf += (C(i) == -1);
            if (nout != ninf)
                fail = "geom2d_voronoi_cell: infinity";
            if (ninf == 1 && D->num_triangles > 0 && C(len - 1) != -1)
                fail = "geom2d_voronoi_cell: unbounded cell";

            for (i = 0; i < len && fail == NULL; i++)
            {
                if (C(i) < -1 || C(i) >= D->num_vertices)
                    fail = "geom2d_voronoi_cell: vertex index";
                for (j = 0; j < i && fail == NULL; j++)
                    if (C(i) >= 0 && C(i) == C(j))
                        fail = "geom2d_voronoi_cell: repeated vertex";
            }

            if (!exact || fail != NULL)
                continue;

            /* the vertices of the cell are the vertices at distance from p
               equal to the radius of their circle, in counterclockwise order */
            for (j = 0; j < D->num_vertices && status == GR_SUCCESS && fail == NULL; j++)
            {
                status |= gr_sub(z, V(j), Q(p), R);
                status |= gr_abs2(d, z, R);
                for (i = 0; i < len && C(i) != j; i++) ;
                if (status == GR_SUCCESS && (gr_equal(d, RAD(j), R) == T_TRUE) != (i < len))
                    fail = "geom2d_voronoi_cell: vertex distance";
            }

            for (i = 0; i < len && len >= 3 && status == GR_SUCCESS && fail == NULL; i++)
            {
                if (C(i) < 0 || C((i + 1) % len) < 0 || C((i + 2) % len) < 0)
                    continue;
                status |= geom2d_orient(&r, V(C(i)), V(C((i + 1) % len)), V(C((i + 2) % len)), R);
                if (status == GR_SUCCESS && r <= 0)
                    fail = "geom2d_voronoi_cell: convexity";
            }
        }

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\npts = %{gr*}\nvert = %{gr*}\np = %wd\ncell = %{fmpz*}\n",
                         fail, ctx, pts->entries, n, ctx, cvert->entries, cvert->length, ctx,
                         p - 1, cell->entries, fmpz_vec_length(cell));
            flint_abort();
        }

        status |= st;
        count_success += (status == GR_SUCCESS);
        count_domain += ((status & GR_DOMAIN) != 0);
        count_unable += ((status & GR_UNABLE) != 0);

        gr_heap_clear(u, ctx);
        gr_heap_clear(r1, ctx);
        gr_heap_clear(r2, ctx);
        gr_heap_clear(z, R);
        gr_heap_clear(d, R);
        gr_vec_clear(pts, ctx);
        gr_vec_clear(cvert, ctx);
        gr_vec_clear(work, ctx);
        gr_vec_clear(qpts, R);
        gr_vec_clear(vert, R);
        gr_vec_clear(rad, R);
        fmpz_vec_clear(cell);
        geom2d_delaunay_clear(D);
        gr_ctx_clear(ctx);
        gr_ctx_clear(R);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}

#undef P
#undef W
#undef C
#undef Q
#undef V
#undef RAD
