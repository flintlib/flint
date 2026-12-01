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

TEST_GR_FUNCTION_START(geom2d_delaunay, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, r;
        const char * fail = NULL;
        gr_ctx_t ctx;
        gr_vec_t pts;
        fmpz_vec_t hull;
        geom2d_delaunay_t D;
        slong n, nv, nout, deg, i, j, h, t;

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
                && n_randint(state, 16) == 0)
            n = n_randint(state, n_randint(state, 8) ? 50 : 200);
        else
            n = n_randint(state, 12);

        geom2d_delaunay_init(D);
        fmpz_vec_init(hull, 0);

        if (n_randint(state, 4) == 0)
        {
            j = n_randint(state, 8);
            gr_vec_init(pts, j, ctx);
            GR_IGNORE(geom2d_randtest(pts->entries, j, state, ctx));
            GR_IGNORE(geom2d_delaunay(D, pts, ctx));
            gr_vec_clear(pts, ctx);
        }

        gr_vec_init(pts, n, ctx);
        status |= geom2d_randtest(pts->entries, n, state, ctx);

        if (n_randint(state, 4) == 0)
            for (i = 0; i < n; i++)
                status |= gr_mul_si(P(i), P(i), 4, ctx);

        status |= geom2d_delaunay(D, pts, ctx);

        if (status != GR_SUCCESS && (ctx->which_ring == GR_CTX_FMPZI
                || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR
                || geom2d_test_is_dyadic(pts->entries, n, ctx)))
            fail = "unexpected failure";

        if (status == GR_SUCCESS && D->num_points != n)
            fail = "num_points";

        /* half-edges and triangles */
        for (h = 0; h < 2 * D->num_edges && status == GR_SUCCESS && fail == NULL; h++)
        {
            if (D->origin[h] < 0 || D->origin[h] >= n
                    || D->origin[h] == D->origin[h ^ 1]
                    || D->next[D->prev[h]] != h
                    || D->origin[D->next[h]] != D->origin[h ^ 1]
                    || D->triangle[h] < -1 || D->triangle[h] >= D->num_triangles
                    || D->triangle[D->next[h]] != D->triangle[h]
                    || (D->triangle[h] >= 0 && D->next[D->next[D->next[h]]] != h))
                fail = "half-edge";
        }

        for (t = 0; t < D->num_triangles && status == GR_SUCCESS && fail == NULL; t++)
        {
            h = D->triangle_edge[t];
            if (h < 0 || h >= 2 * D->num_edges || D->triangle[h] != t)
                fail = "triangle_edge";
            else if (geom2d_orient(&r, P(D->origin[h]), P(D->origin[D->next[h]]),
                                   P(D->origin[D->prev[h]]), ctx) == GR_SUCCESS && r <= 0)
                fail = "orientation";
        }

        /* the points are the first occurrences of the input points, each
           with a rotation system covering all its half-edges */
        for (i = 0, nv = 0, deg = 0; i < n && status == GR_SUCCESS && fail == NULL; i++)
        {
            h = D->point_edge[i];
            if (D->num_edges == 0)
            {
                nv = (n > 0);
                if (h != -1)
                    fail = "point_edge";
                continue;
            }
            if (h < 0 || h >= 2 * D->num_edges || D->origin[h] > i)
            {
                fail = "point_edge";
                continue;
            }
            if (geom2d_cmp_lex(&r, P(i), P(D->origin[h]), ctx) == GR_SUCCESS && r != 0)
                fail = "duplicate point";
            for (j = 0; j < i && n <= 30 && fail == NULL; j++)
                if (D->origin[h] == i
                        && geom2d_cmp_lex(&r, P(j), P(i), ctx) == GR_SUCCESS && r == 0)
                    fail = "first occurrence";
            if (D->origin[h] != i)
                continue;
            nv++;
            do
            {
                if (D->origin[h] != i || ++deg > 2 * D->num_edges)
                    fail = "rotation";
                h = geom2d_delaunay_rotate(D, h);
            }
            while (h != D->point_edge[i] && fail == NULL);
        }

        if (status == GR_SUCCESS && fail == NULL && deg != 2 * D->num_edges)
            fail = "degrees";

        /* the outer face is a single cycle around the convex hull, the
           half-edges with the outer face on their right being preferred in
           point_edge */
        for (h = 0, nout = 0; h < 2 * D->num_edges && status == GR_SUCCESS && fail == NULL; h++)
        {
            if (D->triangle[h] >= 0)
                continue;
            nout++;
            if (D->triangle[D->point_edge[D->origin[h ^ 1]] ^ 1] != -1)
                fail = "point_edge on the hull";
            if (geom2d_orient(&r, P(D->origin[h]), P(D->origin[h ^ 1]),
                              P(D->origin[D->next[h] ^ 1]), ctx) == GR_SUCCESS && r > 0)
                fail = "outer face not convex";
        }

        if (status == GR_SUCCESS && fail == NULL && nout > 0)
        {
            for (h = 0; D->triangle[h] >= 0; h++) ;
            for (i = 0, j = h; i < nout; i++)
                j = D->next[j];
            if (j != h)
                fail = "outer cycle";
        }

        if (status == GR_SUCCESS && fail == NULL && nv >= 1
                && (D->num_edges != nv - 1 + D->num_triangles
                    || (nv >= 2 && D->num_triangles != 2 * nv - 2 - nout)))
            fail = "counts";

        if (status == GR_SUCCESS && fail == NULL)
        {
            status |= geom2d_convex_hull(hull, pts, ctx);
            for (i = 0; i < fmpz_vec_length(hull) && status == GR_SUCCESS && fail == NULL; i++)
            {
                j = fmpz_get_si(fmpz_vec_entry_ptr(hull, i));
                if (D->num_edges > 0 && D->triangle[D->point_edge[j] ^ 1] != -1)
                    fail = "hull vertex";
            }
        }

        /* empty circumcircles, only checked against the opposite points of
           the adjacent triangles for larger inputs */
        for (t = 0; t < D->num_triangles && status == GR_SUCCESS && fail == NULL; t++)
        {
            gr_srcptr a, b, c;

            h = D->triangle_edge[t];
            a = P(D->origin[h]);
            b = P(D->origin[D->next[h]]);
            c = P(D->origin[D->prev[h]]);

            for (j = 0; j < n && n <= 30 && fail == NULL; j++)
                if (geom2d_in_circle(&r, a, b, c, P(j), ctx) == GR_SUCCESS && r > 0)
                    fail = "point inside circumcircle";

            for (j = 0; j < 3 && n > 30 && fail == NULL; j++, h = D->next[h])
                if (D->triangle[h ^ 1] >= 0
                        && geom2d_in_circle(&r, a, b, c, P(D->origin[D->prev[h ^ 1]]), ctx) == GR_SUCCESS
                        && r > 0)
                    fail = "point inside circumcircle";
        }

        /* Voronoi vertices: two adjacent triangles share their vertex iff
           they have the same circumcircle; the vertices are numbered in the
           order of their first triangles */
        for (t = 0, j = 0; t < D->num_triangles && status == GR_SUCCESS && fail == NULL; t++)
        {
            if (D->triangle_vertex[t] < 0 || D->triangle_vertex[t] > j
                    || D->triangle_vertex[t] >= D->num_vertices)
                fail = "triangle_vertex";
            j += (D->triangle_vertex[t] == j);
        }

        if (status == GR_SUCCESS && fail == NULL && j != D->num_vertices)
            fail = "num_vertices";

        for (h = 0; h < 2 * D->num_edges && status == GR_SUCCESS && fail == NULL; h++)
        {
            if (D->triangle[h] < 0 || D->triangle[h ^ 1] < 0)
                continue;
            if (geom2d_in_circle(&r, P(D->origin[h]), P(D->origin[h ^ 1]),
                                 P(D->origin[D->prev[h]]), P(D->origin[D->prev[h ^ 1]]),
                                 ctx) == GR_SUCCESS
                    && (r == 0) != (geom2d_delaunay_vertex(D, h) == geom2d_delaunay_vertex(D, h ^ 1)))
                fail = "cocircular triangles";
        }

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\npts = %{gr*}\n", fail, ctx, pts->entries, n, ctx);
            flint_printf("origin = %{slong*}\nnext = %{slong*}\ntriangle = %{slong*}\n",
                         D->origin, 2 * D->num_edges, D->next, 2 * D->num_edges,
                         D->triangle, 2 * D->num_edges);
            flint_abort();
        }

        count_success += (status == GR_SUCCESS);
        count_domain += ((status & GR_DOMAIN) != 0);
        count_unable += ((status & GR_UNABLE) != 0);

        gr_vec_clear(pts, ctx);
        fmpz_vec_clear(hull);
        geom2d_delaunay_clear(D);
        gr_ctx_clear(ctx);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}

#undef P
