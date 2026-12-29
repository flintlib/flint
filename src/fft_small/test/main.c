/*
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-fmpz_poly_mul.c"
#include "t-gr_transformed_nmod_poly.c"
#include "t-gr_transformed_nmod_poly_cyclic.c"
#include "t-mpn_add_inplace_c.c"
#include "t-mpn_mulmid.c"
#include "t-mpn_mul_shared.c"
#include "t-mpn_mul_precomp.c"
#include "t-mpn_ctx_to_from_ffts.c"
#include "t-mpn_cyclic.c"
#include "t-sd_fft_mpn_mulmod_2expp1.c"
#include "t-mul.c"
#include "t-nmod_poly_divrem.c"
#include "t-nmod_poly_mul.c"
#include "t-nmod_poly_mul_tr.c"
#include "t-nmod_poly_mul_tr_precomp.c"
#include "t-op_mpn.c"
#include "t-op_nmod.c"
#include "t-plan_direct_fft.c"
#include "t-plan_set_bound_reduced.c"
#include "t-sd_fft.c"
#include "t-transformed_mpn.c"
#include "t-transformed_mpn_get_low.c"
#include "t-transformed_mpn_threads.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(_fmpz_poly_mul_mid_mpn_ctx),
    TEST_FUNCTION(gr_transformed_nmod_poly),
    TEST_FUNCTION(gr_transformed_nmod_poly_cyclic),
    TEST_FUNCTION(flint_mpn_add_inplace_c),
    TEST_FUNCTION(_mpn_ctx_mpn_mul_range),
    TEST_FUNCTION(_fft_small_mpn_mul_shared),
    TEST_FUNCTION(_fft_small_mpn_mul_precomp),
    TEST_FUNCTION(mpn_ctx_mpn_mul),
    TEST_FUNCTION(mpn_ctx_to_from_ffts),
    TEST_FUNCTION(fft_small_mpn_cyclic),
    TEST_FUNCTION(sd_fft_mpn_mulmod_2expp1),
    TEST_FUNCTION(_nmod_poly_divrem_mpn_ctx),
    TEST_FUNCTION(_nmod_poly_mul_mid_mpn_ctx),
    TEST_FUNCTION(_nmod_poly_mul_tr_mpn_ctx),
    TEST_FUNCTION(_nmod_poly_mul_tr_precomp),
    TEST_FUNCTION(fft_small_op_mpn),
    TEST_FUNCTION(fft_small_op_nmod),
    TEST_FUNCTION(fft_small_plan_direct_fft),
    TEST_FUNCTION(_fft_small_plan_set_bound_reduced),
    TEST_FUNCTION(sd_fft),
    TEST_FUNCTION(gr_transformed_mpn),
    TEST_FUNCTION(gr_transformed_mpn_get_low),
    TEST_FUNCTION(gr_transformed_mpn_threads)
};

/* main function *************************************************************/

TEST_MAIN(tests)
