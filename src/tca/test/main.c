/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

/* (before gr_special.h, which declares the Dirichlet functions only after it) */
#include "dirichlet.h"

#include "t-arith.c"
#include "t-api.c"
#include "t-richardson.c"
#include "t-elementary.c"
#include "t-roots.c"
#include "t-qqbar.c"
#include "t-numeric.c"
#include "t-gc.c"
#include "t-dense.c"
#include "t-dense_form.c"
#include "t-threads.c"
#include "t-subfields.c"
#include "t-poly.c"
#include "t-factor.c"
#include "t-trig.c"
#include "t-special.c"
#include "t-catalog.c"
#include "t-options.c"
#include "t-hypgeom.c"
#include "t-modforms.c"
#include "t-exp_torsion.c"
#include "t-factored.c"
#include "t-unlimited.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(tca_arith),
    TEST_FUNCTION(tca_api),
    TEST_FUNCTION(tca_richardson),
    TEST_FUNCTION(tca_elementary),
    TEST_FUNCTION(tca_roots),
    TEST_FUNCTION(tca_qqbar),
    TEST_FUNCTION(tca_numeric),
    TEST_FUNCTION(tca_gc),
    TEST_FUNCTION(tca_dense),
    TEST_FUNCTION(tca_dense_form),
    TEST_FUNCTION(tca_threads),
    TEST_FUNCTION(tca_subfields),
    TEST_FUNCTION(tca_poly),
    TEST_FUNCTION(tca_factor),
    TEST_FUNCTION(tca_trig),
    TEST_FUNCTION(tca_special),
    TEST_FUNCTION(tca_catalog),
    TEST_FUNCTION(tca_options),
    TEST_FUNCTION(tca_hypgeom),
    TEST_FUNCTION(tca_modforms),
    TEST_FUNCTION(tca_exp_torsion),
    TEST_FUNCTION(tca_factored),
    TEST_FUNCTION(tca_unlimited)
};

/* main function *************************************************************/

TEST_MAIN(tests)
