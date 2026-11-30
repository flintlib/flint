/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include "geom2d.h"

/* With p = b - a, q = c - a, the center is
   a + (|p|^2 q - |q|^2 p) / (conj(p) q - p conj(q)). */
int
geom2d_circumcenter(gr_ptr res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    gr_ptr p, q, s, t, u;

    GR_TMP_INIT5(p, q, s, t, u, ctx);

    status |= gr_sub(p, b, a, ctx);
    status |= gr_sub(q, c, a, ctx);

    status |= gr_abs2(t, p, ctx);
    status |= gr_mul(s, t, q, ctx);
    status |= gr_abs2(t, q, ctx);
    status |= gr_submul(s, t, p, ctx);

    status |= gr_conj(t, p, ctx);
    status |= gr_mul(t, t, q, ctx);
    status |= gr_conj(u, t, ctx);
    status |= gr_sub(t, t, u, ctx);

    status |= gr_div(s, s, t, ctx);
    status |= gr_add(res, a, s, ctx);

    GR_TMP_CLEAR5(p, q, s, t, u, ctx);

    return status;
}
