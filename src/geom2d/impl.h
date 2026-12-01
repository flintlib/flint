/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#ifndef GEOM2D_IMPL_H
#define GEOM2D_IMPL_H

#include "dfloat.h"
#include "geom2d.h"

/* Filters evaluating the predicates on d1b enclosures of the coordinates,
   before geom2d_predicate. */

/* Sets z[2 i] and z[2 i + 1] to enclosures of the real and imaginary parts
   of pts[i] and returns 1 when ctx is a dfloat ring, or, if arf is set, the
   acb or acf ring; returns 0 otherwise. */
int _geom2d_get_d1b(d1b_struct * z, gr_srcptr * pts, slong npts, int arf, gr_ctx_t ctx);

int _geom2d_orient_d1b(int * res, const d1b_struct * a, const d1b_struct * b, const d1b_struct * c);

/* geom2d_predicate, without the evaluation in d1cb when the points already
   went through a d1b filter */
int _geom2d_predicate(int * res, geom2d_pred_func pred, gr_srcptr * pts, slong npts, slong deg, int filtered, gr_ctx_t ctx);

#endif
