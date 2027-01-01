/*
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-add.c"
#include "t-addmul_submul.c"
#include "t-can_solve.c"
#include "t-charpoly_berkowitz.c"
#include "t-charpoly.c"
#include "t-charpoly_danilevsky.c"
#include "t-concat_horizontal.c"
#include "t-concat_vertical.c"
#include "t-det.c"
#include "t-det_howell.c"
#include "t-howell_form.c"
#include "t-init_clear.c"
#include "t-inv.c"
#include "t-invert_rows_cols.c"
#include "t-left_nullspace.c"
#include "t-lu_classical.c"
#include "t-lu_classical_delayed.c"
#include "t-lu_recursive.c"
#include "t-minpoly.c"
#include "t-mul_blas.c"
#include "t-mul_fp50.c"
#include "t-mul_k52.c"
#include "t-mul.c"
#include "t-mul_classical_threaded.c"
#include "t-mul_nmod_vec.c"
#include "t-mul_rows_u32.c"
#include "t-mul_strassen.c"
#include "t-mul_u8.c"
#include "t-mul_tiles.c"
#include "t-mul_u32.c"
#include "t-mul_u52.c"
#include "t-neg.c"
#include "t-nmod_vec_mul.c"
#include "t-nullspace.c"
#include "t-permute_rows.c"
#include "t-ple.c"
#include "t-ple_nullspace.c"
#include "t-pow.c"
#include "t-randrank_profile.c"
#include "t-rank.c"
#include "t-rref.c"
#include "t-scalar_addmul_ui.c"
#include "t-scalar_mul.c"
#include "t-solve.c"
#include "t-solve_tri_delayed.c"
#include "t-solve_tri_tiles.c"
#include "t-solve_tril.c"
#include "t-solve_tril_classical.c"
#include "t-solve_tril_recursive.c"
#include "t-solve_tril_right.c"
#include "t-solve_triu.c"
#include "t-solve_triu_classical.c"
#include "t-solve_triu_recursive.c"
#include "t-solve_triu_right.c"
#include "t-solve_vec.c"
#include "t-trace.c"
#include "t-transpose.c"
#include "t-window_init_clear.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(nmod_mat_add),
    TEST_FUNCTION(nmod_mat_addmul_submul),
    TEST_FUNCTION(nmod_mat_can_solve),
    TEST_FUNCTION(nmod_mat_charpoly_berkowitz),
    TEST_FUNCTION(nmod_mat_charpoly),
    TEST_FUNCTION(nmod_mat_charpoly_danilevsky),
    TEST_FUNCTION(nmod_mat_concat_horizontal),
    TEST_FUNCTION(nmod_mat_concat_vertical),
    TEST_FUNCTION(nmod_mat_det),
    TEST_FUNCTION(nmod_mat_det_howell),
    TEST_FUNCTION(nmod_mat_howell_form),
    TEST_FUNCTION(nmod_mat_init_clear),
    TEST_FUNCTION(nmod_mat_inv),
    TEST_FUNCTION(nmod_mat_invert_rows_cols),
    TEST_FUNCTION(nmod_mat_left_nullspace),
    TEST_FUNCTION(nmod_mat_lu_classical),
    TEST_FUNCTION(nmod_mat_lu_classical_delayed),
    TEST_FUNCTION(nmod_mat_lu_recursive),
    TEST_FUNCTION(nmod_mat_minpoly),
    TEST_FUNCTION(nmod_mat_mul_blas),
    TEST_FUNCTION(nmod_mat_mul_fp50),
    TEST_FUNCTION(nmod_mat_mul_k52),
    TEST_FUNCTION(nmod_mat_mul),
    TEST_FUNCTION(nmod_mat_mul_classical_threaded),
    TEST_FUNCTION(nmod_mat_mul_nmod_vec),
    TEST_FUNCTION(_nmod_mat_mul_rows_u32),
    TEST_FUNCTION(nmod_mat_mul_strassen),
    TEST_FUNCTION(nmod_mat_mul_u8),
    TEST_FUNCTION(nmod_mat_mul_tiles),
    TEST_FUNCTION(nmod_mat_mul_u32),
    TEST_FUNCTION(nmod_mat_mul_u52),
    TEST_FUNCTION(nmod_mat_neg),
    TEST_FUNCTION(nmod_mat_nmod_vec_mul),
    TEST_FUNCTION(nmod_mat_nullspace),
    TEST_FUNCTION(nmod_mat_permute_rows),
    TEST_FUNCTION(nmod_mat_ple),
    TEST_FUNCTION(nmod_mat_ple_nullspace),
    TEST_FUNCTION(nmod_mat_pow),
    TEST_FUNCTION(nmod_mat_randrank_profile),
    TEST_FUNCTION(nmod_mat_rank),
    TEST_FUNCTION(nmod_mat_rref),
    TEST_FUNCTION(nmod_mat_scalar_addmul_ui),
    TEST_FUNCTION(nmod_mat_scalar_mul),
    TEST_FUNCTION(nmod_mat_solve),
    TEST_FUNCTION(nmod_mat_solve_tri_delayed),
    TEST_FUNCTION(nmod_mat_solve_tri_tiles),
    TEST_FUNCTION(nmod_mat_solve_tril),
    TEST_FUNCTION(nmod_mat_solve_tril_classical),
    TEST_FUNCTION(nmod_mat_solve_tril_recursive),
    TEST_FUNCTION(nmod_mat_solve_tril_right),
    TEST_FUNCTION(nmod_mat_solve_triu),
    TEST_FUNCTION(nmod_mat_solve_triu_classical),
    TEST_FUNCTION(nmod_mat_solve_triu_recursive),
    TEST_FUNCTION(nmod_mat_solve_triu_right),
    TEST_FUNCTION(nmod_mat_solve_vec),
    TEST_FUNCTION(nmod_mat_trace),
    TEST_FUNCTION(nmod_mat_transpose),
    TEST_FUNCTION(nmod_mat_window_init_clear)
};

/* main function *************************************************************/

TEST_MAIN(tests)
