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

void
geom2d_delaunay_init(geom2d_delaunay_t D)
{
    D->num_points = 0;
    D->num_edges = 0;
    D->num_triangles = 0;
    D->num_vertices = 0;
    D->origin = NULL;
    D->next = NULL;
    D->prev = NULL;
    D->triangle = NULL;
    D->point_edge = NULL;
    D->triangle_edge = NULL;
    D->triangle_vertex = NULL;
}

void
geom2d_delaunay_clear(geom2d_delaunay_t D)
{
    flint_free(D->origin);
    flint_free(D->next);
    flint_free(D->prev);
    flint_free(D->triangle);
    flint_free(D->point_edge);
    flint_free(D->triangle_edge);
    flint_free(D->triangle_vertex);
}
