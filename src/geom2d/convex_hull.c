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

/* Andrew's monotone chain algorithm, with the points sorted in the order of
   geom2d_cmp_lex, from left to right along the lower side of the hull, then
   back along its upper side. */
int
geom2d_convex_hull(fmpz_vec_t hull, const gr_vec_t pts, gr_ctx_t ctx)
{
    int status = GR_SUCCESS, c, o;
    slong n = pts->length, i, m, k, start, len;
    slong * idx, * stack;

#define P(i) gr_vec_entry_srcptr(pts, (i), ctx)

    idx = flint_malloc((n + 1) * sizeof(slong));
    stack = flint_malloc((2 * n + 1) * sizeof(slong));

    status = geom2d_sort_lex(idx, pts, ctx);

    /* the sort is stable, so this keeps the first occurrence of each point */
    for (i = 1, m = (n > 0); i < n && status == GR_SUCCESS; i++)
    {
        status = geom2d_cmp_lex(&c, P(idx[m - 1]), P(idx[i]), ctx);
        if (c != 0)
            idx[m++] = idx[i];
    }

    k = 0;
    start = 2;
    for (i = 0; i < m && status == GR_SUCCESS; i++)
    {
        for ( ; k >= start; k--)
        {
            status = geom2d_orient(&o, P(stack[k - 2]), P(stack[k - 1]), P(idx[i]), ctx);
            if (status != GR_SUCCESS || o > 0)
                break;
        }
        stack[k++] = idx[i];
    }

    start = k + 1;
    for (i = m - 2; i >= 0 && status == GR_SUCCESS; i--)
    {
        for ( ; k >= start; k--)
        {
            status = geom2d_orient(&o, P(stack[k - 2]), P(stack[k - 1]), P(idx[i]), ctx);
            if (status != GR_SUCCESS || o > 0)
                break;
        }
        stack[k++] = idx[i];
    }

    if (status == GR_SUCCESS)
    {
        /* the first point is repeated at the end, unless m <= 1 */
        len = (m <= 1) ? m : k - 1;

        fmpz_vec_set_length(hull, len);
        for (i = 0; i < len; i++)
            fmpz_set_si(fmpz_vec_entry_ptr(hull, i), stack[i]);
    }

#undef P

    flint_free(idx);
    flint_free(stack);

    return status;
}
