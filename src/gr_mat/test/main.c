/*
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-adjugate.c"
#include "t-eig_qr.c"
#include "t-charpoly.c"
#include "t-charpoly_danilevsky.c"
#include "t-charpoly_faddeev_bsgs.c"
#include "t-charpoly_faddeev.c"
#include "t-charpoly_gauss.c"
#include "t-charpoly_householder.c"
#include "t-companion.c"
#include "t-concat_horizontal.c"
#include "t-concat_vertical.c"
#include "t-conjugate_transpose.c"
#include "t-det_berkowitz.c"
#include "t-det_cofactor.c"
#include "t-det_fflu.c"
#include "t-det_lu.c"
#include "t-diagonalization.c"
#include "t-exp.c"
#include "t-func_jordan.c"
#include "t-hadamard.c"
#include "t-hessenberg.c"
#include "t-hessenberg_gauss.c"
#include "t-hessenberg_householder.c"
#include "t-hessenberg_qr.c"
#include "t-hessenberg_reduce.c"
#include "t-hilbert.c"
#include "t-inv.c"
#include "t-invert_rows_cols.c"
#include "t-is_orthogonal.c"
#include "t-lq.c"
#include "t-lu.c"
#include "t-lu_classical.c"
#include "t-lu_recursive.c"
#include "t-minpoly_field.c"
#include "t-mul.c"
#include "t-mul_rosowski.c"
#include "t-mul_strassen.c"
#include "t-mul_waksman.c"
#include "t-nullspace.c"
#include "t-permanent.c"
#include "t-permute_cols.c"
#include "t-permute_rows.c"
#include "t-pow.c"
#include "t-pow_fmpq.c"
#include "t-pow_scalar.c"
#include "t-properties.c"
#include "t-qr.c"
#include "t-randrank.c"
#include "t-randsimilar.c"
#include "t-rank.c"
#include "t-rank_fflu.c"
#include "t-rank_lu.c"
#include "t-reduce_row.c"
#include "t-rref_den_fflu.c"
#include "t-rref_fflu.c"
#include "t-rref_lu.c"
#include "t-schur_reorder.c"
#include "t-set_str.c"
#include "t-scalar.c"
#include "t-solve.c"
#include "t-solve_den.c"
#include "t-solve_den_fflu.c"
#include "t-solve_fflu.c"
#include "t-solve_field.c"
#include "t-solve_lu.c"
#include "t-solve_tril.c"
#include "t-solve_triu.c"
#include "t-window_init_clear.c"
#include "t-gr_poly_solve_lode_newton.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(gr_mat_adjugate),
    TEST_FUNCTION(gr_mat_eig_qr),
    TEST_FUNCTION(gr_mat_charpoly),
    TEST_FUNCTION(gr_mat_charpoly_danilevsky),
    TEST_FUNCTION(gr_mat_charpoly_faddeev_bsgs),
    TEST_FUNCTION(gr_mat_charpoly_faddeev),
    TEST_FUNCTION(gr_mat_charpoly_gauss),
    TEST_FUNCTION(gr_mat_charpoly_householder),
    TEST_FUNCTION(gr_mat_companion),
    TEST_FUNCTION(gr_mat_concat_horizontal),
    TEST_FUNCTION(gr_mat_concat_vertical),
    TEST_FUNCTION(gr_mat_conjugate_transpose),
    TEST_FUNCTION(gr_mat_det_berkowitz),
    TEST_FUNCTION(gr_mat_det_cofactor),
    TEST_FUNCTION(gr_mat_det_fflu),
    TEST_FUNCTION(gr_mat_det_lu),
    TEST_FUNCTION(gr_mat_diagonalization),
    TEST_FUNCTION(gr_mat_exp),
    TEST_FUNCTION(gr_mat_func_jordan),
    TEST_FUNCTION(gr_mat_gr_poly_solve_lode_newton),
    TEST_FUNCTION(gr_mat_hadamard),
    TEST_FUNCTION(gr_mat_hessenberg),
    TEST_FUNCTION(gr_mat_hessenberg_gauss),
    TEST_FUNCTION(gr_mat_hessenberg_householder),
    TEST_FUNCTION(gr_mat_hessenberg_qr),
    TEST_FUNCTION(gr_mat_hessenberg_reduce),
    TEST_FUNCTION(gr_mat_hilbert),
    TEST_FUNCTION(gr_mat_inv),
    TEST_FUNCTION(gr_mat_invert_rows_cols),
    TEST_FUNCTION(gr_mat_is_orthogonal),
    TEST_FUNCTION(gr_mat_lq),
    TEST_FUNCTION(gr_mat_lu),
    TEST_FUNCTION(gr_mat_lu_classical),
    TEST_FUNCTION(gr_mat_lu_recursive),
    TEST_FUNCTION(gr_mat_minpoly_field),
    TEST_FUNCTION(gr_mat_mul),
    TEST_FUNCTION(gr_mat_mul_rosowski),
    TEST_FUNCTION(gr_mat_mul_strassen),
    TEST_FUNCTION(gr_mat_mul_waksman),
    TEST_FUNCTION(gr_mat_nullspace),
    TEST_FUNCTION(gr_mat_permanent),
    TEST_FUNCTION(gr_mat_permute_cols),
    TEST_FUNCTION(gr_mat_permute_rows),
    TEST_FUNCTION(gr_mat_pow),
    TEST_FUNCTION(gr_mat_pow_fmpq),
    TEST_FUNCTION(gr_mat_pow_scalar),
    TEST_FUNCTION(gr_mat_properties),
    TEST_FUNCTION(gr_mat_qr),
    TEST_FUNCTION(gr_mat_randrank),
    TEST_FUNCTION(gr_mat_randsimilar),
    TEST_FUNCTION(gr_mat_rank),
    TEST_FUNCTION(gr_mat_rank_fflu),
    TEST_FUNCTION(gr_mat_rank_lu),
    TEST_FUNCTION(gr_mat_reduce_row),
    TEST_FUNCTION(gr_mat_rref_den_fflu),
    TEST_FUNCTION(gr_mat_rref_fflu),
    TEST_FUNCTION(gr_mat_rref_lu),
    TEST_FUNCTION(gr_mat_schur_reorder),
    TEST_FUNCTION(gr_mat_scalar),
    TEST_FUNCTION(gr_mat_set_str),
    TEST_FUNCTION(gr_mat_solve),
    TEST_FUNCTION(gr_mat_solve_den),
    TEST_FUNCTION(gr_mat_solve_den_fflu),
    TEST_FUNCTION(gr_mat_solve_fflu),
    TEST_FUNCTION(gr_mat_solve_field),
    TEST_FUNCTION(gr_mat_solve_lu),
    TEST_FUNCTION(gr_mat_solve_tril),
    TEST_FUNCTION(gr_mat_solve_triu),
    TEST_FUNCTION(gr_mat_window_init_clear)
};

/* main function *************************************************************/

TEST_MAIN(tests)
