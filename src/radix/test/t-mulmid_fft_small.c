/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "radix.h"

FLINT_DLL extern int radix_mulmid_force_threading;

TEST_FUNCTION_START(radix_mulmid_fft_small, state)
{
#if FLINT_HAVE_FFT_SMALL
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        radix_t radix;
        nn_ptr a, b, c, d;
        slong an, bn, lo, hi;
        int squaring;

        radix_mulmid_force_threading = n_randint(state, 2);
        if (iter % 8 == 0)
            flint_set_num_threads(1 + n_randint(state, 8));

        radix_init_randtest(radix, state);

        if (n_randint(state, 10) == 0)
        {
            an = 1 + n_randint(state, 30000);
            bn = 1 + n_randint(state, 30000);
        }
        else
        {
            an = 1 + n_randint(state, 40);
            bn = 1 + n_randint(state, 40);
        }

        squaring = n_randint(state, 2);
        if (squaring)
            an = bn;

        lo = n_randint(state, an + bn);
        hi = lo + 1 + n_randint(state, an + bn - lo);

        a = flint_malloc(an * sizeof(ulong));
        b = flint_malloc(bn * sizeof(ulong));
        c = flint_malloc((hi - lo) * sizeof(ulong));
        d = flint_malloc((hi - lo) * sizeof(ulong));

        radix_randtest_limbs(a, state, an, radix);
        radix_randtest_limbs(b, state, bn, radix);
        radix_randtest_limbs(c, state, hi - lo, radix);
        radix_randtest_limbs(d, state, hi - lo, radix);

        if (squaring)
        {
            radix_mulmid_fft_small(c, a, an, a, an, lo, hi, radix);
            radix_mulmid_naive(d, a, an, a, an, lo, hi, radix);
        }
        else
        {
            radix_mulmid_fft_small(c, a, an, b, bn, lo, hi, radix);
            radix_mulmid_naive(d, a, an, b, bn, lo, hi, radix);
        }

        if (mpn_cmp(c, d, hi - lo) != 0)
        {
            flint_printf("FAIL: mul\n");
            flint_printf("an = %wd, bn = %wd, lo = %wd, hi = %wd, squaring = %d\n", an, bn, lo, hi, squaring);
            flint_printf("%{ulong*}\n", a, an);
            flint_printf("%{ulong*}\n", b, bn);
            flint_printf("%{ulong*}\n", c, hi - lo);
            flint_printf("%{ulong*}\n", d, hi - lo);
            flint_abort();
        }

        radix_clear(radix);

        flint_free(a);
        flint_free(b);
        flint_free(c);
        flint_free(d);
    }

    /* windows which are short compared to the longer operand, as in the
       middle products of Newton iterations: the transposed product */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        radix_t radix;
        nn_ptr a, b, c, d;
        slong an, bn, sn, ln, m, lo, hi;

        radix_mulmid_force_threading = n_randint(state, 2);
        if (iter % 8 == 0)
            flint_set_num_threads(1 + n_randint(state, 8));

        radix_init_randtest(radix, state);

        sn = 1 + n_randint(state, n_randint(state, 10) == 0 ? 10000 : 1000);
        ln = sn + n_randint(state, 3 * sn + 100);
        m = 1 + n_randint(state, ln);

        switch (n_randint(state, 5))
        {
            case 0:     /* full sums: the middle product */
                lo = sn - 1;
                break;
            case 4:     /* the middle product with a few guard limbs on
                           each side, as in the Newton iterations */
                lo = sn - 1 - (slong) n_randint(state, 5);
                lo = FLINT_MAX(lo, 0);
                m = ln - sn + 1 + n_randint(state, 8) + (sn - 1 - lo);
                break;
            case 1:     /* starting at or after the full sums */
                lo = sn - 1 + n_randint(state, ln + 1);
                break;
            case 2:     /* ending before the end of the longer operand */
                lo = n_randint(state, FLINT_MIN(sn, ln - m + 1));
                break;
            default:    /* anywhere */
                lo = n_randint(state, ln + sn);
        }

        lo = FLINT_MIN(lo, ln + sn - 1);
        hi = FLINT_MIN(lo + m, ln + sn);

        if (n_randint(state, 2))
            an = ln, bn = sn;
        else
            an = sn, bn = ln;

        a = flint_malloc(an * sizeof(ulong));
        b = flint_malloc(bn * sizeof(ulong));
        c = flint_malloc((hi - lo) * sizeof(ulong));
        d = flint_malloc((hi - lo) * sizeof(ulong));

        if (n_randint(state, 2))
        {
            radix_rand_limbs(a, state, an, radix);
            radix_rand_limbs(b, state, bn, radix);
        }
        else
        {
            radix_randtest_limbs(a, state, an, radix);
            radix_randtest_limbs(b, state, bn, radix);
        }

        radix_randtest_limbs(c, state, hi - lo, radix);
        radix_randtest_limbs(d, state, hi - lo, radix);

        radix_mulmid_fft_small(c, a, an, b, bn, lo, hi, radix);
        radix_mulmid_naive(d, a, an, b, bn, lo, hi, radix);

        if (mpn_cmp(c, d, hi - lo) != 0)
        {
            flint_printf("FAIL: short window\n");
            flint_printf("an = %wd, bn = %wd, lo = %wd, hi = %wd\n", an, bn, lo, hi);
            flint_abort();
        }

        radix_clear(radix);

        flint_free(a);
        flint_free(b);
        flint_free(c);
        flint_free(d);
    }

#endif

    TEST_FUNCTION_END(state);
}
