/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Code (Claude Sonnet 4.6, Claude Opus 4.8, Claude Opus 5.5) */

/* Include functions *********************************************************/

#include "t-circumcenter.c"
#include "t-convex_hull.c"
#include "t-delaunay.c"
#include "t-in_circle.c"
#include "t-in_triangle.c"
#include "t-on_segment.c"
#include "t-orient.c"
#include "t-path_homotopic.c"
#include "t-path_is_null_homotopic.c"
#include "t-voronoi.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(geom2d_circumcenter),
    TEST_FUNCTION(geom2d_convex_hull),
    TEST_FUNCTION(geom2d_delaunay),
    TEST_FUNCTION(geom2d_in_circle),
    TEST_FUNCTION(geom2d_in_triangle),
    TEST_FUNCTION(geom2d_on_segment),
    TEST_FUNCTION(geom2d_orient),
    TEST_FUNCTION(geom2d_path_homotopic),
    TEST_FUNCTION(geom2d_path_is_null_homotopic),
    TEST_FUNCTION(geom2d_voronoi),
};

/* main function *************************************************************/

TEST_MAIN(tests)
