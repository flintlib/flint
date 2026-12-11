/*
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-2add_n_inplace.c"
#include "t-bdiv_qr.c"
#include "t-binv.c"
#include "t-brsqrt.c"
#include "t-bsqrt.c"
#include "t-cdiv_qr.c"
#include "t-divexact.c"
#include "t-divisible.c"
#include "t-inv.c"
#include "t-mpz_div.c"
#include "t-pow.c"
#include "t-ndiv_qr.c"
#include "t-powmod.c"
#include "t-sqrtmod.c"
#include "t-sqrtrem.c"
#include "t-tdiv_qr.c"
#include "t-divapprox.c"
#include "t-invapprox.c"
#include "t-divides.c"
#include "t-divrem_1_preinv.c"
#include "t-divrem_preinv1.c"
#include "t-divrem_preinvn.c"
#include "t-dot.c"
#include "t-poly_mulmid_classical.c"
#include "t-fmmamod_precond_matrix.c"
#include "t-fmmamod_preinvn.c"
#include "t-fmms1.c"
#include "t-gcd.c"
#include "t-gcd_vec.c"
#include "t-gcdext.c"
#include "t-hgcd.c"
#include "t-mpz_gcd.c"
#include "t-mod_preinvn.c"
#include "t-mul.c"
#include "t-mul_n.c"
#include "t-mul_shared.c"
#include "t-mul_complex.c"
#include "t-mullow_complex.c"
#include "t-mulmid_complex.c"
#include "t-mul_toom22.c"
#include "t-mullow_n.c"
#include "t-divhigh.c"
#include "t-mulhigh.c"
#include "t-sqrthigh.c"
#include "t-mulhigh_n.c"
#include "t-mulhigh_n_tab.c"
#include "t-mulhigh_n_recursive.c"
#include "t-mulhigh_n_normalised.c"
#include "t-mulmid.c"
#include "t-mulmid_n.c"
#include "t-mulmod_2expp1.c"
#include "t-mulmod_precond_matrix.c"
#include "t-mulmod_precond_shoup.c"
#include "t-mulmod_preinv1.c"
#include "t-mulmod_preinvn.c"
#include "t-mulmod_preinvn_small.c"
#include "t-multi_crt.c"
#include "t-remove_2exp.c"
#include "t-remove_power.c"
#include "t-sqr.c"
#include "t-sqrhigh_n.c"
#include "t-sqrhigh_n_normalised.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(flint_mpn_2add_n_inplace),
    TEST_FUNCTION(flint_mpn_bdiv_qr),
    TEST_FUNCTION(flint_mpn_binv),
    TEST_FUNCTION(flint_mpn_brsqrt),
    TEST_FUNCTION(flint_mpn_bsqrt),
    TEST_FUNCTION(flint_mpn_cdiv_qr),
    TEST_FUNCTION(flint_mpn_divexact),
    TEST_FUNCTION(flint_mpn_divisible),
    TEST_FUNCTION(flint_mpn_inv),
    TEST_FUNCTION(flint_mpz_div),
    TEST_FUNCTION(flint_mpn_pow),
    TEST_FUNCTION(flint_mpn_ndiv_qr),
    TEST_FUNCTION(flint_mpn_powmod_preinvn),
    TEST_FUNCTION(flint_mpn_sqrtmod),
    TEST_FUNCTION(flint_mpn_sqrtrem),
    TEST_FUNCTION(flint_mpn_tdiv_qr),
    TEST_FUNCTION(flint_mpn_divapprox),
    TEST_FUNCTION(flint_mpn_invapprox),
    TEST_FUNCTION(flint_mpn_divides),
    TEST_FUNCTION(flint_mpn_divrem_1_preinv),
    TEST_FUNCTION(flint_mpn_divrem_preinv1),
    TEST_FUNCTION(flint_mpn_divrem_preinvn),
    TEST_FUNCTION(flint_mpn_dot),
    TEST_FUNCTION(_flint_mpn_poly_mulmid_classical),
    TEST_FUNCTION(flint_mpn_fmmamod_precond_matrix),
    TEST_FUNCTION(flint_mpn_fmmamod_preinvn),
    TEST_FUNCTION(flint_mpn_fmms1),
    TEST_FUNCTION(flint_mpn_gcd),
    TEST_FUNCTION(_flint_mpn_gcd_inplace),
    TEST_FUNCTION(flint_mpn_gcd_vec),
    TEST_FUNCTION(flint_mpn_gcdext),
    TEST_FUNCTION(_flint_mpn_gcdext_inplace),
    TEST_FUNCTION(flint_mpn_hgcd),
    TEST_FUNCTION(flint_mpz_gcd),
    TEST_FUNCTION(flint_mpn_mod_preinvn),
    TEST_FUNCTION(flint_mpn_mul),
    TEST_FUNCTION(flint_mpn_mul_shared),
    TEST_FUNCTION(flint_mpn_mul_n),
    TEST_FUNCTION(flint_mpn_mul_complex),
    TEST_FUNCTION(flint_mpn_mullow_complex),
    TEST_FUNCTION(flint_mpn_mulmid_complex),
    TEST_FUNCTION(flint_mpn_mul_toom22),
    TEST_FUNCTION(flint_mpn_mullow_n),
    TEST_FUNCTION(flint_mpn_mulhigh_n_tab),
    TEST_FUNCTION(flint_mpn_divhigh),
    TEST_FUNCTION(flint_mpn_mulhigh),
    TEST_FUNCTION(flint_mpn_sqrthigh),
    TEST_FUNCTION(flint_mpn_mulhigh_n),
    TEST_FUNCTION(flint_mpn_mulhigh_n_recursive),
    TEST_FUNCTION(flint_mpn_mulhigh_n_normalised),
    TEST_FUNCTION(flint_mpn_mulmid),
    TEST_FUNCTION(flint_mpn_mulmid_n),
    TEST_FUNCTION(flint_mpn_mulmod_2expp1),
    TEST_FUNCTION(flint_mpn_mulmod_precond_matrix),
    TEST_FUNCTION(flint_mpn_mulmod_precond_shoup),
    TEST_FUNCTION(flint_mpn_mulmod_preinv1),
    TEST_FUNCTION(flint_mpn_mulmod_preinvn),
    TEST_FUNCTION(flint_mpn_mulmod_preinvn_small),
    TEST_FUNCTION(flint_mpn_multi_crt),
    TEST_FUNCTION(flint_mpn_remove_2exp),
    TEST_FUNCTION(flint_mpn_remove_power),
    TEST_FUNCTION(flint_mpn_sqr),
    TEST_FUNCTION(flint_mpn_sqrhigh_n),
    TEST_FUNCTION(flint_mpn_sqrhigh_n_normalised)
};

/* main function *************************************************************/

TEST_MAIN(tests)
