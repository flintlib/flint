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

WARN_UNUSED_RESULT int geom2d_convex_hull(fmpz_vec_t hull, const gr_vec_t pts, gr_ctx_t ctx);

WARN_UNUSED_RESULT int geom2d_path_is_null_homotopic(int * res, const gr_vec_t path, const gr_vec_t pts, gr_ctx_t ctx);
WARN_UNUSED_RESULT int geom2d_path_homotopic(int * res, const gr_vec_t path1, const gr_vec_t path2, const gr_vec_t pts, gr_ctx_t ctx);

WARN_UNUSED_RESULT int geom2d_randtest(gr_ptr res, slong n, flint_rand_t state, gr_ctx_t ctx);

#ifdef __cplusplus
}
#endif

#endif
