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

int
geom2d_in_triangle(int * res,
                   gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_srcptr c,
                   gr_ctx_t ctx)
{
    int o[3];
    int status[3];
    int has_pos = 0, has_neg = 0, has_zero = 0, nknown = 0;

    *res = 0;

    status[0] = geom2d_orient(o + 0, a, b, p, ctx);
    status[1] = geom2d_orient(o + 1, b, c, p, ctx);
    status[2] = geom2d_orient(o + 2, c, a, p, ctx);

    if ((status[0] | status[1] | status[2]) & GR_DOMAIN)
        return GR_DOMAIN;

    for (int i = 0; i < 3; i++)
    {
        if (status[i] == GR_SUCCESS)
        {
            nknown++;
            if (o[i] > 0)
                has_pos = 1;
            else if (o[i] < 0)
                has_neg = 1;
            else
                has_zero = 1;
        }
    }

    if (has_pos && has_neg)  /* outside regardless of third edge */
    {
        *res = -1;
        return GR_SUCCESS;
    }
    else if (nknown < 3)
    {
        return GR_UNABLE;
    }
    else if (has_pos || has_neg)
    {
        *res = has_zero ? 0 : 1;
        return GR_SUCCESS;
    }
    else
    {
        /* The three signed areas add up to that of (a, b, c), so this only
           happens when the triangle is degenerate and p is on its line. The
           triangle is then the union of its edges. */
        gr_srcptr v[4] = {a, b, c, a};

        for (int i = 0; i < 3; i++)
        {
            status[i] = geom2d_on_segment(o + i, p, v[i], v[i + 1], ctx);

            if (status[i] == GR_SUCCESS && o[i] >= 0)
            {
                *res = 0;
                return GR_SUCCESS;
            }
        }

        if ((status[0] | status[1] | status[2]) == GR_SUCCESS)
            *res = -1;
        return status[0] | status[1] | status[2];
    }
}
