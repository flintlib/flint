/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include "fmpz.h"
#include "fmpz_vec.h"
#include "gr_vec.h"
#include "geom2d.h"

int
geom2d_voronoi_vertices(gr_vec_t res, const geom2d_delaunay_t D,
                        const gr_vec_t pts, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    slong t, h, v;
    gr_vec_t tmp;

    if (res == pts)
    {
        gr_vec_init(tmp, 0, ctx);
        status = geom2d_voronoi_vertices(tmp, D, pts, ctx);
        FLINT_SWAP(gr_vec_struct, *res, *tmp);
        gr_vec_clear(tmp, ctx);
        return status;
    }

    gr_vec_set_length(res, D->num_vertices, ctx);

    /* the vertices are numbered in the order of their first triangles */
    for (t = 0, v = 0; t < D->num_triangles && status == GR_SUCCESS; t++)
    {
        if (D->triangle_vertex[t] != v)
            continue;

        h = D->triangle_edge[t];
        status = geom2d_circumcenter(gr_vec_entry_ptr(res, v, ctx),
                                     gr_vec_entry_srcptr(pts, D->origin[h], ctx),
                                     gr_vec_entry_srcptr(pts, D->origin[D->next[h]], ctx),
                                     gr_vec_entry_srcptr(pts, D->origin[D->prev[h]], ctx),
                                     ctx);
        v++;
    }

    return status;
}

void
geom2d_voronoi_cell(fmpz_vec_t res, const geom2d_delaunay_t D, slong p)
{
    slong h, h0 = D->point_edge[p], v, len = 0;

    fmpz_vec_set_length(res, 0);

    if (h0 < 0)
        return;

    h = h0;
    do
    {
        v = geom2d_delaunay_vertex(D, h);

        /* the triangles of a cocircular polygon are consecutive */
        if (v < 0 || len == 0 || fmpz_cmp_si(res->entries + len - 1, v) != 0)
        {
            fmpz_vec_set_length(res, len + 1);
            fmpz_set_si(res->entries + len, v);
            len++;
        }

        h = geom2d_delaunay_rotate(D, h);
    }
    while (h != h0);

    if (len >= 2 && fmpz_sgn(res->entries) >= 0 && fmpz_equal(res->entries, res->entries + len - 1))
        len--;

    fmpz_vec_set_length(res, len);
}
