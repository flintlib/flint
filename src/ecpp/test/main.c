/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-cert_str.c"
#include "t-classgroup.c"
#include "t-cornacchia.c"
#include "t-curve.c"
#include "t-fp.c"
#include "t-is_probabprime.c"
#include "t-is_prime.c"
#include "t-poly_find_root.c"
#include "t-prove.c"
#include "t-smooth.c"
#include "t-sqrt.c"
#include "t-tower.c"
#include "t-verify.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(ecpp_cert_str),
    TEST_FUNCTION(ecpp_classgroup),
    TEST_FUNCTION(ecpp_cornacchia),
    TEST_FUNCTION(ecpp_curve),
    TEST_FUNCTION(ecpp_fp),
    TEST_FUNCTION(ecpp_is_probabprime),
    TEST_FUNCTION(ecpp_is_prime),
    TEST_FUNCTION(ecpp_poly_find_root),
    TEST_FUNCTION(ecpp_prove),
    TEST_FUNCTION(ecpp_smooth),
    TEST_FUNCTION(ecpp_sqrt),
    TEST_FUNCTION(ecpp_tower),
    TEST_FUNCTION(ecpp_verify)
};

/* main function *************************************************************/

TEST_MAIN(tests)
