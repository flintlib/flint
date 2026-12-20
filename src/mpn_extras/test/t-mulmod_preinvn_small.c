/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "mpn_extras.h"

/*
    The fixed-length cases of flint_mpn_mulmod_preinvn (shifted operands)
    and flint_mpn_mulmod_preinvn_2, _3, _4 (unshifted operands), for
    products and squares, against fmpz arithmetic, with operands and
    moduli having long runs of zero and one bits.
*/
TEST_FUNCTION_START(flint_mpn_mulmod_preinvn_small, state)
{
    slong iter;

    for (iter = 0; iter < 100000 * flint_test_multiplier(); iter++)
    {
        mp_size_t n = 2 + n_randint(state, 3), i;
        fmpz_t D, A, B, R, S;
        mp_limb_t d[4], dinv[4], a[4], b[4], r[4], as[4], bs[4];
        ulong norm;
        int square = n_randint(state, 3) == 0;

        fmpz_init(D); fmpz_init(A); fmpz_init(B); fmpz_init(R); fmpz_init(S);

        do {
            fmpz_randtest_unsigned(D, state, n * FLINT_BITS);
        } while (fmpz_size(D) != n);

        fmpz_randtest_unsigned(A, state, n * FLINT_BITS);
        fmpz_mod(A, A, D);
        if (square)
            fmpz_set(B, A);
        else
        {
            fmpz_randtest_unsigned(B, state, n * FLINT_BITS);
            fmpz_mod(B, B, D);
        }
        if (n_randint(state, 8) == 0)
            fmpz_sub_ui(A, D, 1);
        if (!square && n_randint(state, 8) == 0)
            fmpz_sub_ui(B, D, 1 + n_randint(state, 2));
        if (square)
            fmpz_set(B, A);

        fmpz_mul(S, A, B);
        fmpz_mod(S, S, D);

        fmpz_get_ui_array(d, n, D);
        norm = flint_clz(d[n - 1]);

        /* shifted modulus and operands */
        fmpz_mul_2exp(R, D, norm);
        fmpz_get_ui_array(d, n, R);
        flint_mpn_preinvn(dinv, d, n);
        fmpz_mul_2exp(R, A, norm);
        fmpz_get_ui_array(as, n, R);
        fmpz_mul_2exp(R, B, norm);
        fmpz_get_ui_array(bs, n, R);

        if (square)
            flint_mpn_mulmod_preinvn(r, as, as, n, d, dinv, norm);
        else
            flint_mpn_mulmod_preinvn(r, as, bs, n, d, dinv, norm);

        fmpz_set_ui_array(R, r, n);
        fmpz_fdiv_q_2exp(R, R, norm);
        if (!fmpz_equal(R, S) || mpn_cmp(r, d, n) >= 0)
            TEST_FUNCTION_FAIL("shifted: n = %wd, square = %d\nD = %{fmpz}\nA = %{fmpz}\nB = %{fmpz}\nR = %{fmpz}\nS = %{fmpz}\n",
                n, square, D, A, B, R, S);

        /* aliased output */
        for (i = 0; i < n; i++)
            r[i] = as[i];
        if (square)
            flint_mpn_mulmod_preinvn(r, r, r, n, d, dinv, norm);
        else
            flint_mpn_mulmod_preinvn(r, r, bs, n, d, dinv, norm);
        fmpz_set_ui_array(R, r, n);
        fmpz_fdiv_q_2exp(R, R, norm);
        if (!fmpz_equal(R, S))
            TEST_FUNCTION_FAIL("shifted, aliased: n = %wd, square = %d\n", n, square);

        /* unshifted operands */
        fmpz_get_ui_array(a, n, A);
        fmpz_get_ui_array(b, n, B);

        if (n == 2)
            flint_mpn_mulmod_preinvn_2(r, a, square ? a : b, d, dinv, norm);
        else if (n == 3)
            flint_mpn_mulmod_preinvn_3(r, a, square ? a : b, d, dinv, norm);
        else
            flint_mpn_mulmod_preinvn_4(r, a, square ? a : b, d, dinv, norm);

        fmpz_set_ui_array(R, r, n);
        if (!fmpz_equal(R, S))
            TEST_FUNCTION_FAIL("unshifted: n = %wd, square = %d\nD = %{fmpz}\nA = %{fmpz}\nB = %{fmpz}\nR = %{fmpz}\nS = %{fmpz}\n",
                n, square, D, A, B, R, S);

        fmpz_clear(D); fmpz_clear(A); fmpz_clear(B); fmpz_clear(R); fmpz_clear(S);
    }

    TEST_FUNCTION_END(state);
}
