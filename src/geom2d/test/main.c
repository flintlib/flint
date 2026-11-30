/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Code (Claude Sonnet 4.6, Claude Opus 4.8) */

/* Include functions *********************************************************/

#include "t-in_circle.c"
#include "t-in_triangle.c"
#include "t-on_segment.c"
#include "t-orient.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(geom2d_in_circle),
    TEST_FUNCTION(geom2d_in_triangle),
    TEST_FUNCTION(geom2d_on_segment),
    TEST_FUNCTION(geom2d_orient),
};

/* main function *************************************************************/

TEST_MAIN(tests)
