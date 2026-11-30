/*
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-complex_roots.c"
#include "t-evaluate_acb.c"
#include "t-evaluate_arb.c"
#include "t-gauss_period_minpoly.c"
#include "t-mahler_measure.c"
#include "t-real_roots.c"
#include "t-refine_root_arb.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(arb_fmpz_poly_complex_roots),
    TEST_FUNCTION(arb_fmpz_poly_evaluate_acb),
    TEST_FUNCTION(arb_fmpz_poly_evaluate_arb),
    TEST_FUNCTION(arb_fmpz_poly_gauss_period_minpoly),
    TEST_FUNCTION(arb_fmpz_poly_mahler_measure),
    TEST_FUNCTION(arb_fmpz_poly_real_roots),
    TEST_FUNCTION(arb_fmpz_poly_refine_root_arb),
};

/* main function *************************************************************/

TEST_MAIN(tests)
