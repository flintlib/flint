/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdint.h>
#include "test_helpers.h"
#include "ulong_extras.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

/* whether this build has the uint32 rows product */
#define ROWS_U32_EXPECTED (FLINT_BITS == 64 \
        && (NMOD_MAT_HAVE_VECMAT_U64 || NMOD_MAT_HAVE_VECMAT_NEON))

#define RU32_SENTINEL UWORD(0x5a5a5a5a)

TEST_FUNCTION_START(_nmod_mat_mul_rows_u32, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        nmod_mat_t A, B, C;
        uint32_t * a, * b, * c;
        slong m, k, n, lda, ldb, ldc, i, j;
        ulong p;
        int top, res;

        switch (n_randint(state, 6))
        {
            case 0: p = UWORD(1) << 31; break;
            case 1: p = 2 + n_randint(state, 1000); break;
            case 2: p = n_randprime(state, 31, 1); break;
            /* above 2^31: declined */
            case 3: p = (UWORD(1) << 31) + 1 + n_randint(state, UWORD(1) << 30); break;
            default: p = 2 + n_randint(state, UWORD(1) << 31); break;
        }

        m = n_randint(state, 21);
        k = n_randint(state, 4) == 0 ? n_randint(state, 4)
            : n_randint(state, 2) ? 1 + n_randint(state, 100)
                                  : 15 * (1 + n_randint(state, 30)) + n_randint(state, 3);
        n = n_randint(state, 2) ? n_randint(state, 40) : n_randint(state, 300);
        lda = k + (n_randint(state, 2) ? n_randint(state, 10) : 0);
        ldb = n + (n_randint(state, 2) ? n_randint(state, 10) : 0);
        ldc = n + 1 + (n_randint(state, 2) ? n_randint(state, 10) : 0);
        top = n_randint(state, 3) == 0;    /* every entry p - 1 */

        nmod_mat_init(A, m, k, p);
        nmod_mat_init(B, k, n, p);
        nmod_mat_init(C, m, n, p);

        for (i = 0; i < m; i++)
            for (j = 0; j < k; j++)
                nmod_mat_entry(A, i, j) = top ? p - 1 : n_randint(state, p);
        for (i = 0; i < k; i++)
            for (j = 0; j < n; j++)
                nmod_mat_entry(B, i, j) = top ? p - 1 : n_randint(state, p);

        a = flint_malloc((m * lda + 1) * sizeof(uint32_t));
        b = flint_malloc((k * ldb + 1) * sizeof(uint32_t));
        c = flint_malloc((m * ldc + 1) * sizeof(uint32_t));

        for (i = 0; i < m; i++)
            for (j = 0; j < k; j++)
                a[i * lda + j] = (uint32_t) nmod_mat_entry(A, i, j);
        for (i = 0; i < k; i++)
            for (j = 0; j < n; j++)
                b[i * ldb + j] = (uint32_t) nmod_mat_entry(B, i, j);
        for (i = 0; i < m * ldc + 1; i++)
            c[i] = (uint32_t) RU32_SENTINEL;

        res = _nmod_mat_mul_rows_u32(c, ldc, a, lda, b, ldb, m, k, n, C->mod);

        if (p > (UWORD(1) << 31) || !ROWS_U32_EXPECTED)
        {
            if (res != 0)
                TEST_FUNCTION_FAIL("should have declined: p = %wu\n", p);
            for (i = 0; i < m * ldc + 1; i++)
                if (c[i] != (uint32_t) RU32_SENTINEL)
                    TEST_FUNCTION_FAIL("declined but wrote C: p = %wu\n", p);
        }
        else
        {
            if (res != 1)
                TEST_FUNCTION_FAIL("declined: p = %wu, m = %wd, k = %wd, n = %wd\n",
                                   p, m, k, n);

            nmod_mat_mul(C, A, B);

            for (i = 0; i < m; i++)
            {
                for (j = 0; j < n; j++)
                    if (c[i * ldc + j] != (uint32_t) nmod_mat_entry(C, i, j))
                        TEST_FUNCTION_FAIL("wrong entry (%wd, %wd): p = %wu, m = %wd, "
                                           "k = %wd, n = %wd, strides %wd %wd %wd, "
                                           "top = %d\n",
                                           i, j, p, m, k, n, lda, ldb, ldc, top);
                /* the entries between the rows of C are left alone */
                for (j = n; j < ldc; j++)
                    if (c[i * ldc + j] != (uint32_t) RU32_SENTINEL)
                        TEST_FUNCTION_FAIL("wrote past row %wd: p = %wu, m = %wd, "
                                           "n = %wd, ldc = %wd\n", i, p, m, n, ldc);
            }
            if (c[m * ldc] != (uint32_t) RU32_SENTINEL)
                TEST_FUNCTION_FAIL("wrote past C: p = %wu, m = %wd, n = %wd\n",
                                   p, m, n);
        }

        flint_free(a);
        flint_free(b);
        flint_free(c);
        nmod_mat_clear(A);
        nmod_mat_clear(B);
        nmod_mat_clear(C);
    }

    TEST_FUNCTION_END(state);
}

#undef RU32_SENTINEL
#undef ROWS_U32_EXPECTED
