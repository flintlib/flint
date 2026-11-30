/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Code (Claude Sonnet 4.6, Claude Opus 4.8, Claude Opus 5.5) */

#include "qqbar.h"
#include "geom2d.h"


int
_geom2d_on_segment(int * res, gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    int o;
    int cmp_re_a = 0, cmp_re_b = 0, cmp_im_a = 0, cmp_im_b = 0;

    *res = 0;

    if (ctx->which_ring == GR_CTX_REAL_ALGEBRAIC_QQBAR
            || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR)
    {
        cmp_re_a = qqbar_cmp_re((qqbar_srcptr) p, (qqbar_srcptr) a);
        cmp_re_b = qqbar_cmp_re((qqbar_srcptr) p, (qqbar_srcptr) b);
        cmp_im_a = qqbar_cmp_im((qqbar_srcptr) p, (qqbar_srcptr) a);
        cmp_im_b = qqbar_cmp_im((qqbar_srcptr) p, (qqbar_srcptr) b);
    }
    else
    {
        gr_ptr xp, xa, xb, yp, ya, yb;

        GR_TMP_INIT5(xp, xa, xb, yp, ya, ctx);
        GR_TMP_INIT(yb, ctx);

        status |= gr_re(xp, p, ctx);
        status |= gr_re(xa, a, ctx);
        status |= gr_re(xb, b, ctx);
        status |= gr_im(yp, p, ctx);
        status |= gr_im(ya, a, ctx);
        status |= gr_im(yb, b, ctx);

        if (status == GR_SUCCESS)
        {
            status = gr_cmp(&cmp_re_a, xp, xa, ctx) | gr_cmp(&cmp_re_b, xp, xb, ctx);

            /* When the real parts cannot be compared, the imaginary parts may
               still show that p is outside the bounding box. */
            if (status == GR_SUCCESS)
            {
                if (cmp_re_a * cmp_re_b <= 0)
                    status = gr_cmp(&cmp_im_a, yp, ya, ctx) | gr_cmp(&cmp_im_b, yp, yb, ctx);
            }
            else if ((gr_cmp(&cmp_im_a, yp, ya, ctx) | gr_cmp(&cmp_im_b, yp, yb, ctx)) == GR_SUCCESS
                        && cmp_im_a * cmp_im_b > 0)
            {
                status = GR_SUCCESS;
            }
        }

        GR_TMP_CLEAR5(xp, xa, xb, yp, ya, ctx);
        GR_TMP_CLEAR(yb, ctx);

        if (status != GR_SUCCESS)
            return status;
    }

    /* outside the bounding box: no need to decide the orientation */
    if (cmp_re_a * cmp_re_b > 0 || cmp_im_a * cmp_im_b > 0)
    {
        *res = -1;
        return GR_SUCCESS;
    }

    if ((cmp_re_a == 0 && cmp_im_a == 0) || (cmp_re_b == 0 && cmp_im_b == 0))
    {
        *res = 0;
        return GR_SUCCESS;
    }

    status = _geom2d_orient(&o, a, b, p, ctx);
    if (status == GR_SUCCESS)
        *res = (o == 0) ? 1 : -1;

    return status;
}

static int
on_segment_pts(int * res, gr_srcptr * v, gr_ctx_t ctx)
{
    return _geom2d_on_segment(res, v[0], v[1], v[2], ctx);
}

int
geom2d_on_segment(int * res, gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)
{
    gr_srcptr v[3] = {p, a, b};
    return geom2d_predicate_via_acb(res, on_segment_pts, v, 3, 2, ctx);
}
