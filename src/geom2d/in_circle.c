/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Code (Claude Sonnet 4.6, Claude Opus 4.8, Claude Opus 5.5) */

#include "geom2d.h"

/* Sign of the incircle determinant

       | px  py  px^2 + py^2 |
       | qx  qy  qx^2 + qy^2 |        (px + i py = a - d, etc.)
       | rx  ry  rx^2 + ry^2 |

   expanded along the last column. Over qqbar, working with the real and
   imaginary parts is much faster than the equivalent complex formula
   Im(|p|^2 conj(q) r + |q|^2 conj(r) p + |r|^2 conj(p) q). */

int
_geom2d_in_circle(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c,
                  gr_srcptr d, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    gr_ptr t, px, py, qx, qy, rx, ry, m, det;

    *res = 0;

    GR_TMP_INIT5(t, px, py, qx, qy, ctx);
    GR_TMP_INIT4(rx, ry, m, det, ctx);

    status |= gr_sub(t, a, d, ctx);
    status |= gr_re(px, t, ctx);
    status |= gr_im(py, t, ctx);
    status |= gr_sub(t, b, d, ctx);
    status |= gr_re(qx, t, ctx);
    status |= gr_im(qy, t, ctx);
    status |= gr_sub(t, c, d, ctx);
    status |= gr_re(rx, t, ctx);
    status |= gr_im(ry, t, ctx);

    status |= gr_mul(m, qx, ry, ctx);
    status |= gr_submul(m, qy, rx, ctx);
    status |= gr_mul(t, px, px, ctx);
    status |= gr_addmul(t, py, py, ctx);
    status |= gr_mul(det, t, m, ctx);

    status |= gr_mul(m, rx, py, ctx);
    status |= gr_submul(m, ry, px, ctx);
    status |= gr_mul(t, qx, qx, ctx);
    status |= gr_addmul(t, qy, qy, ctx);
    status |= gr_addmul(det, t, m, ctx);

    status |= gr_mul(m, px, qy, ctx);
    status |= gr_submul(m, py, qx, ctx);
    status |= gr_mul(t, rx, rx, ctx);
    status |= gr_addmul(t, ry, ry, ctx);
    status |= gr_addmul(det, t, m, ctx);

    status |= gr_zero(t, ctx);
    status |= gr_cmp(res, det, t, ctx);

    GR_TMP_CLEAR5(t, px, py, qx, qy, ctx);
    GR_TMP_CLEAR4(rx, ry, m, det, ctx);

    return status;
}

static int
in_circle_pts(int * res, gr_srcptr * v, gr_ctx_t ctx)
{
    return _geom2d_in_circle(res, v[0], v[1], v[2], v[3], ctx);
}

int
geom2d_in_circle(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_srcptr d,
                 gr_ctx_t ctx)
{
    gr_srcptr v[4] = {a, b, c, d};
    return geom2d_predicate_via_acb(res, in_circle_pts, v, 4, 4, ctx);
}
