/*
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-bessel_jy_jet.c"
#include "t-chebyshev.c"
#include "t-fac.c"
#include "t-fib.c"
#include "t-gamma_beta_inv.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(gr_bessel_jy_jet),
    TEST_FUNCTION(gr_special_chebyshev),
    TEST_FUNCTION(gr_special_fac),
    TEST_FUNCTION(gr_special_fib),
    TEST_FUNCTION(gr_special_gamma_beta_inv)
};

/* main function *************************************************************/

TEST_MAIN(tests)
