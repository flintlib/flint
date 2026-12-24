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
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "fmpz_poly/impl.h"
#include "ulong_extras.h"

/* coefficients of the given number of bits (random sign unless
   nonnegative), with a fraction of zeros */
static void
_randvec(fmpz * v, slong len, slong bits, int sign, int zeros, flint_rand_t state)
{
    slong i;

    for (i = 0; i < len; i++)
    {
        if (zeros && n_randint(state, 2))
            fmpz_zero(v + i);
        else
        {
            fmpz_randbits(v + i, state, bits);
            if (!sign)
                fmpz_abs(v + i, v + i);
        }
    }
}

TEST_FUNCTION_START(fmpz_poly_mulmid_split, state)
{
    slong iter;

    /* the underscore function and the chunk sizes, against the dispatcher
       on operands with very different coefficient sizes */
    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        slong len1, len2, b1, b2, n, nlo, nhi, chunk;
        int big = (n_randint(state, 50) == 0);
        fmpz * a, * b, * r1, * r2;

        len1 = 1 + n_randint(state, big ? 300 : 40);
        len2 = 1 + n_randint(state, big ? 300 : 40);
        b1 = 1 + n_randint(state, big ? 2000 : 200);
        b2 = 1 + n_randint(state, big ? 50000 : 5000);
        if (n_randint(state, 2))
            FLINT_SWAP(slong, b1, b2);

        n = len1 + len2 - 1;
        nlo = n_randint(state, n);
        nhi = nlo + 1 + n_randint(state, n - nlo);
        if (n_randint(state, 4) == 0)
        {
            nlo = 0;
            nhi = n;
        }

        a = _fmpz_vec_init(len1);
        b = _fmpz_vec_init(len2);
        r1 = _fmpz_vec_init(nhi - nlo);
        r2 = _fmpz_vec_init(nhi - nlo);

        _randvec(a, len1, b1, n_randint(state, 2), n_randint(state, 4) == 0, state);
        _randvec(b, len2, b2, n_randint(state, 2), n_randint(state, 4) == 0, state);
        if (n_randint(state, 30) == 0)
            _fmpz_vec_zero(a, len1);

        /* (the classical product costs len1 len2 multiplications of the
           large coefficients, too much for the big cases) */
        if (big)
            _fmpz_poly_mulmid_KS(r1, a, len1, b, len2, nlo, nhi);
        else
            _fmpz_poly_mulmid_classical(r1, a, len1, b, len2, nlo, nhi);

        if (n_randint(state, 2))
        {
            _fmpz_poly_mulmid_split(r2, a, len1, b, len2, nlo, nhi);
            chunk = 0;
        }
        else
        {
            /* explicit chunk sizes down to one limb; the small operand is
               the one with the shorter coefficients, as in the
               dispatcher, but any choice is valid */
            slong sb1 = _fmpz_vec_max_bits(a, len1);
            slong sb2 = _fmpz_vec_max_bits(b, len2);
            chunk = 1 + n_randint(state, 40);

            if (n_randint(state, 2))
                _fmpz_poly_mulmid_split_bits(r2, a, len1, sb1, b, len2, sb2, nlo, nhi, chunk);
            else
                _fmpz_poly_mulmid_split_bits(r2, b, len2, sb2, a, len1, sb1, nlo, nhi, chunk);
        }

        if (!_fmpz_vec_equal(r1, r2, nhi - nlo))
        {
            flint_printf("FAIL: _fmpz_poly_mulmid_split\n");
            flint_printf("len1 = %wd, len2 = %wd, bits %wd %wd, window [%wd, %wd), chunk %wd\n",
                len1, len2, b1, b2, nlo, nhi, chunk);
            fflush(stdout);
            flint_abort();
        }

        _fmpz_vec_clear(a, len1);
        _fmpz_vec_clear(b, len2);
        _fmpz_vec_clear(r1, nhi - nlo);
        _fmpz_vec_clear(r2, nhi - nlo);
    }

    /* the non-underscore function, with aliasing */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t a, b, c, d;
        slong nlo, nhi;
        int aliasing;

        fmpz_poly_init(a);
        fmpz_poly_init(b);
        fmpz_poly_init(c);
        fmpz_poly_init(d);

        fmpz_poly_randtest(a, state, n_randint(state, 30), 1 + n_randint(state, 100));
        fmpz_poly_randtest(b, state, n_randint(state, 30), 1 + n_randint(state, 5000));
        if (n_randint(state, 2))
            fmpz_poly_swap(a, b);

        nlo = n_randint(state, 40);
        nhi = n_randint(state, 70);
        aliasing = n_randint(state, 5);

        if (aliasing >= 3)
            fmpz_poly_set(b, a);

        fmpz_poly_mul_classical(c, a, b);
        fmpz_poly_shift_right(c, c, nlo);
        fmpz_poly_truncate(c, FLINT_MAX(0, nhi - nlo));

        if (aliasing == 0)
            fmpz_poly_mulmid_split(d, a, b, nlo, nhi);
        else if (aliasing == 1)
        {
            fmpz_poly_set(d, a);
            fmpz_poly_mulmid_split(d, d, b, nlo, nhi);
        }
        else if (aliasing == 2)
        {
            fmpz_poly_set(d, b);
            fmpz_poly_mulmid_split(d, a, d, nlo, nhi);
        }
        else if (aliasing == 3)
            fmpz_poly_mulmid_split(d, a, a, nlo, nhi);
        else
        {
            fmpz_poly_set(d, a);
            fmpz_poly_mulmid_split(d, d, d, nlo, nhi);
        }

        if (!fmpz_poly_equal(c, d))
        {
            flint_printf("FAIL: fmpz_poly_mulmid_split\n");
            flint_printf("aliasing = %d, nlo = %wd, nhi = %wd\n", aliasing, nlo, nhi);
            fmpz_poly_print(a), flint_printf("\n\n");
            fmpz_poly_print(b), flint_printf("\n\n");
            fmpz_poly_print(c), flint_printf("\n\n");
            fmpz_poly_print(d), flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_poly_clear(a);
        fmpz_poly_clear(b);
        fmpz_poly_clear(c);
        fmpz_poly_clear(d);
    }

    /* the dispatcher on shapes where it selects the split (one per
       branch of the selection), against the classical algorithm */
    for (iter = 0; iter < 4 * flint_test_multiplier(); iter++)
    {
        static const slong shapes[][5] = {
            /* lenS, lenL, bitsS, bitsL, full window? */
            { 256, 256,   64, 40000, 1 },       /* Kronecker branch, balanced */
            {  16,  16,  600, 30000, 1 },       /* Kronecker branch, short */
            { 192,  48,  500, 30000, 1 },       /* packed branch, S longer */
            {  48, 192,  500, 30000, 1 },       /* packed branch, S shorter */
            { 161,  41,  464, 60000, 0 },       /* middle window */
        };
        slong j = n_randint(state, 5);
        slong lenS = shapes[j][0], lenL = shapes[j][1];
        slong n = lenS + lenL - 1, nlo, nhi;
        fmpz * S, * L, * r1, * r2;

        if (shapes[j][4])
        {
            nlo = 0;
            nhi = n;
        }
        else
        {
            nlo = FLINT_MIN(lenS, lenL) - 1;
            nhi = FLINT_MAX(lenS, lenL);
        }

        S = _fmpz_vec_init(lenS);
        L = _fmpz_vec_init(lenL);
        r1 = _fmpz_vec_init(nhi - nlo);
        r2 = _fmpz_vec_init(nhi - nlo);
        _randvec(S, lenS, shapes[j][2], n_randint(state, 2), 0, state);
        _randvec(L, lenL, shapes[j][3], n_randint(state, 2), 0, state);

        _fmpz_poly_mulmid_classical(r1, S, lenS, L, lenL, nlo, nhi);
        if (n_randint(state, 2))
            _fmpz_poly_mulmid(r2, S, lenS, L, lenL, nlo, nhi);
        else
            _fmpz_poly_mulmid(r2, L, lenL, S, lenS, nlo, nhi);

        if (!_fmpz_vec_equal(r1, r2, nhi - nlo))
        {
            flint_printf("FAIL: _fmpz_poly_mulmid (split branch), shape %wd\n", j);
            fflush(stdout);
            flint_abort();
        }

        _fmpz_vec_clear(S, lenS);
        _fmpz_vec_clear(L, lenL);
        _fmpz_vec_clear(r1, nhi - nlo);
        _fmpz_vec_clear(r2, nhi - nlo);
    }

    TEST_FUNCTION_END(state);
}
