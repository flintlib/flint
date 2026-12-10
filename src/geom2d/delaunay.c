/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include "gr_vec.h"
#include "geom2d.h"

/* The points are inserted in the order of geom2d_cmp_lex, so that each new
   point p lies outside the convex hull of the previous ones, and the last
   inserted point q is a vertex of that hull from which some hull edge is
   visible, unless all points are collinear. The new point is joined to the
   chain of visible hull edges around q, and the triangulation is made
   Delaunay again by Lawson flips. */

typedef struct
{
    geom2d_delaunay_struct * D;
    gr_srcptr pts;
    gr_ctx_struct * ctx;
    slong num_half_edges;
    slong * chain;
    slong * stack;
    slong stack_alloc;
}
work_struct;

#define P(i) GR_ENTRY(w->pts, (i), w->ctx->sizeof_elem)

static void
link(geom2d_delaunay_t D, slong a, slong b)
{
    D->next[a] = b;
    D->prev[b] = a;
}

static slong
new_edge(work_struct * w, slong u, slong v)
{
    slong h = w->num_half_edges;

    w->D->origin[h] = u;
    w->D->origin[h + 1] = v;
    w->num_half_edges += 2;

    return h;
}

static void
set_triangle(geom2d_delaunay_t D, slong a, slong b, slong c, slong t)
{
    link(D, a, b);
    link(D, b, c);
    link(D, c, a);
    D->triangle[a] = D->triangle[b] = D->triangle[c] = t;
}

/* whether p is strictly on the left of the outer half-edge h */
static int
visible(int * res, work_struct * w, slong h, slong p)
{
    int status, o;

    status = geom2d_orient(&o, P(w->D->origin[h]), P(w->D->origin[h ^ 1]), P(p), w->ctx);
    *res = (status == GR_SUCCESS && o > 0);

    return status;
}

static void
push(work_struct * w, slong * len, slong h)
{
    if (*len == w->stack_alloc)
    {
        w->stack_alloc *= 2;
        w->stack = flint_realloc(w->stack, w->stack_alloc * sizeof(slong));
    }

    w->stack[(*len)++] = h;
}

/* Restores the Delaunay property after the insertion of p, starting from
   the len half-edges on the stack, each of which has p as the third vertex
   of the triangle on its left. */
static int
legalize(work_struct * w, slong len, slong p)
{
    geom2d_delaunay_struct * D = w->D;
    int status = GR_SUCCESS, r;
    slong h, g, h1, h2, g1, g2, u, v, b, t1, t2;

    while (len > 0 && status == GR_SUCCESS)
    {
        h = w->stack[--len];
        g = h ^ 1;

        if (D->triangle[g] < 0)
            continue;

        u = D->origin[h];
        v = D->origin[g];
        b = D->origin[D->prev[g]];

        status = geom2d_in_circle(&r, P(u), P(v), P(p), P(b), w->ctx);
        if (status != GR_SUCCESS || r <= 0)
            continue;

        /* replace the edge (u, v) of the triangles (u, v, p), (v, u, b) by
           (b, p), with h = (b, p) and g = (p, b) */
        h1 = D->next[h];
        h2 = D->next[h1];
        g1 = D->next[g];
        g2 = D->next[g1];
        t1 = D->triangle[h];
        t2 = D->triangle[g];

        D->origin[h] = b;
        D->origin[g] = p;
        set_triangle(D, h2, g1, h, t1);
        set_triangle(D, g2, h1, g, t2);

        push(w, &len, g1);
        push(w, &len, g2);
    }

    return status;
}

/* Inserts p, given an outer half-edge *last_in ending at the last inserted
   point q (or -1 if q is the only point), and updates *last_in. */
static int
insert(work_struct * w, slong * last_in, slong p, slong q)
{
    geom2d_delaunay_struct * D = w->D;
    int status = GR_SUCCESS, vis;
    slong m, i, h, a, b, s;

    if (*last_in < 0)
    {
        s = new_edge(w, q, p);
        link(D, s, s ^ 1);
        link(D, s ^ 1, s);
        D->triangle[s] = D->triangle[s ^ 1] = -1;
        *last_in = s;
        return GR_SUCCESS;
    }

    m = 0;
    for (h = *last_in; ; h = D->prev[h])
    {
        status = visible(&vis, w, h, p);
        if (!vis)
            break;
        w->chain[m++] = h;
    }

    for (i = 0; i < m / 2; i++)
        FLINT_SWAP(slong, w->chain[i], w->chain[m - 1 - i]);

    for (h = D->next[*last_in]; status == GR_SUCCESS; h = D->next[h])
    {
        status = visible(&vis, w, h, p);
        if (!vis)
            break;
        w->chain[m++] = h;
    }

    if (status != GR_SUCCESS)
        return status;

    if (m == 0)
    {
        /* all points are collinear, and q is an end of the segment they
           span */
        h = D->next[*last_in];
        s = new_edge(w, q, p);
        link(D, *last_in, s);
        link(D, s, s ^ 1);
        link(D, s ^ 1, h);
        D->triangle[s] = D->triangle[s ^ 1] = -1;
        *last_in = s;
        return GR_SUCCESS;
    }

    /* the chain goes through w_0, ..., w_m; the new edges are
       s + 2 i = (w_i, p) */
    a = D->prev[w->chain[0]];
    b = D->next[w->chain[m - 1]];

    s = new_edge(w, D->origin[w->chain[0]], p);
    for (i = 1; i <= m; i++)
    {
        h = w->chain[i - 1];
        new_edge(w, D->origin[h ^ 1], p);
        set_triangle(D, h, s + 2 * i, (s + 2 * (i - 1)) ^ 1, D->num_triangles++);
    }

    link(D, a, s);
    link(D, s, (s + 2 * m) ^ 1);
    link(D, (s + 2 * m) ^ 1, b);
    D->triangle[s] = D->triangle[(s + 2 * m) ^ 1] = -1;
    *last_in = s;

    /* the stack holds at least m entries */
    for (i = 0; i < m; i++)
        w->stack[i] = w->chain[i];

    return legalize(w, m, p);
}

/* The Voronoi vertices are the classes of triangles connected by edges
   whose two triangles have the same circumcircle, numbered in the order of
   their first triangles. */
static int
group_triangles(work_struct * w)
{
    geom2d_delaunay_struct * D = w->D;
    int status = GR_SUCCESS, r;
    slong h, t, s, k, len;
    char * flat;

    flat = flint_calloc(D->num_edges + 1, sizeof(char));

    for (h = 0; h < 2 * D->num_edges && status == GR_SUCCESS; h += 2)
    {
        if (D->triangle[h] < 0 || D->triangle[h + 1] < 0)
            continue;

        status = geom2d_in_circle(&r, P(D->origin[h]), P(D->origin[h + 1]),
                                  P(D->origin[D->prev[h]]),
                                  P(D->origin[D->prev[h + 1]]), w->ctx);
        flat[h / 2] = (r == 0);
    }

    D->num_vertices = 0;
    for (t = 0; t < D->num_triangles; t++)
        D->triangle_vertex[t] = -1;

    for (t = 0; t < D->num_triangles && status == GR_SUCCESS; t++)
    {
        if (D->triangle_vertex[t] >= 0)
            continue;

        D->triangle_vertex[t] = D->num_vertices;
        len = 0;
        push(w, &len, t);

        while (len > 0)
        {
            s = w->stack[--len];
            for (k = 0, h = D->triangle_edge[s]; k < 3; k++, h = D->next[h])
            {
                if (flat[h / 2] && D->triangle_vertex[D->triangle[h ^ 1]] < 0)
                {
                    D->triangle_vertex[D->triangle[h ^ 1]] = D->num_vertices;
                    push(w, &len, D->triangle[h ^ 1]);
                }
            }
        }

        D->num_vertices++;
    }

    flint_free(flat);

    return status;
}

int
geom2d_delaunay(geom2d_delaunay_t D, const gr_vec_t pts, gr_ctx_t ctx)
{
    int status = GR_SUCCESS, c;
    slong n = pts->length, m, i, h, p, last_in = -1;
    slong * idx, * rep;
    work_struct w[1];

    idx = flint_malloc((n + 1) * sizeof(slong));
    rep = flint_malloc((n + 1) * sizeof(slong));

    status = geom2d_sort_lex(idx, pts, ctx);

    /* the sort is stable, so this keeps the first occurrence of each point */
    for (i = 0, m = 0; i < n && status == GR_SUCCESS; i++)
    {
        if (m > 0)
            status = geom2d_cmp_lex(&c, gr_vec_entry_srcptr(pts, idx[m - 1], ctx),
                                    gr_vec_entry_srcptr(pts, idx[i], ctx), ctx);
        if (m == 0 || c != 0)
            idx[m++] = idx[i];
        rep[idx[i]] = idx[m - 1];
    }

    D->num_points = n;
    D->num_edges = 0;
    D->num_triangles = 0;
    D->num_vertices = 0;
    D->origin = flint_realloc(D->origin, (6 * m + 1) * sizeof(slong));
    D->next = flint_realloc(D->next, (6 * m + 1) * sizeof(slong));
    D->prev = flint_realloc(D->prev, (6 * m + 1) * sizeof(slong));
    D->triangle = flint_realloc(D->triangle, (6 * m + 1) * sizeof(slong));
    D->point_edge = flint_realloc(D->point_edge, (n + 1) * sizeof(slong));
    D->triangle_edge = flint_realloc(D->triangle_edge, (2 * m + 1) * sizeof(slong));
    D->triangle_vertex = flint_realloc(D->triangle_vertex, (2 * m + 1) * sizeof(slong));

    w->D = D;
    w->pts = pts->entries;
    w->ctx = ctx;
    w->num_half_edges = 0;
    w->chain = flint_malloc((m + 1) * sizeof(slong));
    w->stack_alloc = m + 16;
    w->stack = flint_malloc(w->stack_alloc * sizeof(slong));

    for (i = 1; i < m && status == GR_SUCCESS; i++)
        status = insert(w, &last_in, idx[i], idx[i - 1]);

    if (status == GR_SUCCESS)
    {
        D->num_edges = w->num_half_edges / 2;

        /* on the hull, prefer the half-edge with the outer face on its right */
        for (p = 0; p < n; p++)
            D->point_edge[p] = -1;
        for (h = 0; h < 2 * D->num_edges; h++)
        {
            p = D->origin[h];
            if (D->point_edge[p] < 0 || D->triangle[h ^ 1] < 0)
                D->point_edge[p] = h;
            if (D->triangle[h] >= 0)
                D->triangle_edge[D->triangle[h]] = h;
        }
        for (p = 0; p < n; p++)
            D->point_edge[p] = D->point_edge[rep[p]];

        status = group_triangles(w);
    }

    if (status != GR_SUCCESS)
    {
        D->num_edges = 0;
        D->num_triangles = 0;
        D->num_vertices = 0;
    }

    flint_free(idx);
    flint_free(rep);
    flint_free(w->chain);
    flint_free(w->stack);

    return status;
}

#undef P
