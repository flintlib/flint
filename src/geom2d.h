/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Code (Claude Sonnet 4.6, Claude Opus 4.8, Claude Opus 5.5) */

#ifndef GEOM2D_H
#define GEOM2D_H

#ifdef GEOM2D_INLINES_C
#define GEOM2D_INLINE
#else
#define GEOM2D_INLINE static inline
#endif

#include "gr.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOM2D_MAX_PTS 4

typedef struct
{
    slong num_points;
    slong num_edges;
    slong num_triangles;
    slong num_vertices;
    slong * origin;
    slong * next;
    slong * prev;
    slong * triangle;
    slong * point_edge;
    slong * triangle_edge;
    slong * triangle_vertex;
}
geom2d_delaunay_struct;

typedef geom2d_delaunay_struct geom2d_delaunay_t[1];

typedef int (*geom2d_pred_func)(int * res, gr_srcptr * pts, gr_ctx_t ctx);

WARN_UNUSED_RESULT int geom2d_predicate_via_acb(int * res, geom2d_pred_func pred, gr_srcptr * pts, slong npts, slong deg, gr_ctx_t ctx);

WARN_UNUSED_RESULT int _geom2d_orient(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx);
WARN_UNUSED_RESULT int geom2d_orient(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx);

WARN_UNUSED_RESULT int geom2d_in_triangle(int * res, gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx);

WARN_UNUSED_RESULT int _geom2d_in_circle(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_srcptr d, gr_ctx_t ctx);
WARN_UNUSED_RESULT int geom2d_in_circle(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_srcptr d, gr_ctx_t ctx);

WARN_UNUSED_RESULT int _geom2d_on_segment(int * res, gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx);
WARN_UNUSED_RESULT int geom2d_on_segment(int * res, gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx);

WARN_UNUSED_RESULT int _geom2d_cmp_lex(int * res, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx);
WARN_UNUSED_RESULT int geom2d_cmp_lex(int * res, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx);
WARN_UNUSED_RESULT int geom2d_sort_lex(slong * idx, const gr_vec_t pts, gr_ctx_t ctx);

WARN_UNUSED_RESULT int geom2d_circumcenter(gr_ptr res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx);

WARN_UNUSED_RESULT int geom2d_convex_hull(fmpz_vec_t hull, const gr_vec_t pts, gr_ctx_t ctx);

void geom2d_delaunay_init(geom2d_delaunay_t D);
void geom2d_delaunay_clear(geom2d_delaunay_t D);

WARN_UNUSED_RESULT int geom2d_delaunay(geom2d_delaunay_t D, const gr_vec_t pts, gr_ctx_t ctx);

GEOM2D_INLINE slong
geom2d_delaunay_dest(const geom2d_delaunay_t D, slong h)
{
    return D->origin[h ^ 1];
}

GEOM2D_INLINE slong
geom2d_delaunay_rotate(const geom2d_delaunay_t D, slong h)
{
    return D->prev[h] ^ 1;
}

GEOM2D_INLINE slong
geom2d_delaunay_vertex(const geom2d_delaunay_t D, slong h)
{
    return (D->triangle[h] < 0) ? -1 : D->triangle_vertex[D->triangle[h]];
}

WARN_UNUSED_RESULT int geom2d_voronoi_vertices(gr_vec_t res, const geom2d_delaunay_t D, const gr_vec_t pts, gr_ctx_t ctx);
void geom2d_voronoi_cell(fmpz_vec_t res, const geom2d_delaunay_t D, slong p);

WARN_UNUSED_RESULT int geom2d_path_is_null_homotopic(int * res, const gr_vec_t path, const gr_vec_t pts, gr_ctx_t ctx);
WARN_UNUSED_RESULT int geom2d_path_homotopic(int * res, const gr_vec_t path1, const gr_vec_t path2, const gr_vec_t pts, gr_ctx_t ctx);

WARN_UNUSED_RESULT int geom2d_randtest(gr_ptr res, slong n, flint_rand_t state, gr_ctx_t ctx);

#ifdef __cplusplus
}
#endif

#endif
