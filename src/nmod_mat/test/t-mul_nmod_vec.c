/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "nmod_vec.h"
#include "nmod_mat.h"

TEST_FUNCTION_START(nmod_mat_mul_nmod_vec, state)
{
    slong i;

    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        ulong p;
        nmod_mat_t A, B, C;
        ulong * b, * c;
        ulong ** bb, ** cc;
        slong j, m, n, blen;

        p = n_randtest_not_zero(state);
        m = n_randint(state, 50);
        n = n_randint(state, 50);
        blen = n_randint(state, 50);

        nmod_mat_init(C, m, 1, p);
        nmod_mat_init(A, m, n, p);
        nmod_mat_init(B, n, 1, p);
        c = _nmod_vec_init(m);
        b = _nmod_vec_init(blen);

        nmod_mat_randtest(A, state);
        _nmod_vec_randtest(c, state, m, A->mod);
        _nmod_vec_randtest(b, state, blen, A->mod);

        cc = FLINT_ARRAY_ALLOC(m, ulong*);
        for (j = 0; j < m; j++)
        {
            cc[j] = FLINT_ARRAY_ALLOC(1, ulong);
            cc[j][0] = c[j];
        }

        bb = FLINT_ARRAY_ALLOC(blen, ulong*);
        for (j = 0; j < blen; j++)
        {
            bb[j] = FLINT_ARRAY_ALLOC(1, ulong);
            bb[j][0] = b[j];
        }

        nmod_mat_mul_nmod_vec(c, A, b, blen);
        nmod_mat_mul_nmod_vec_ptr(cc, A, (const ulong * const *)bb, blen);

        /* supposed to match mul of the chopped or zero-extended b */
        for (j = 0; j < n && j < blen; j++)
            nmod_mat_entry(B, j, 0) = b[j];

        nmod_mat_mul(C, A, B);

        for (j = 0; j < m; j++)
            if (nmod_mat_entry(C, j, 0) != c[j] || nmod_mat_entry(C, j, 0) != cc[j][0])
                TEST_FUNCTION_FAIL("");

        nmod_mat_clear(A);
        nmod_mat_clear(B);
        nmod_mat_clear(C);
        _nmod_vec_clear(c);
        _nmod_vec_clear(b);

        for (j = 0; j < m; j++)
        {
            flint_free(cc[j]);
        }
        flint_free(cc);

        for (j = 0; j < blen; j++)
        {
            flint_free(bb[j]);
        }
        flint_free(bb);
    }

    /* against one dot product per row (_nmod_vec_dot), moduli up to 2^31
       and just above (the NEON tier), long vectors with many folds, entries
       at n - 1 at times, 1 to 10 rows (three per pass and the rest) */
    for (i = 0; i < 300 * flint_test_multiplier(); i++)
    {
        nmod_mat_t A;
        ulong * b, * c, p;
        slong j, m, len;
        int top = n_randint(state, 4) == 0;
        dot_params_t params;

        switch (n_randint(state, 6))
        {
            case 0: p = UWORD(1) << 31; break;
            case 1: p = (UWORD(1) << 31) - 1; break;
            case 2: p = (UWORD(1) << 31) + 1; break;
            case 3: p = 2 + n_randint(state, UWORD(1) << 20); break;
            default: p = 2 + n_randint(state, UWORD(1) << 31); break;
        }
        m = 1 + n_randint(state, 10);
        len = n_randint(state, 2) ? n_randint(state, 40) : n_randint(state, 1100);

        nmod_mat_init(A, m, len, p);
        b = _nmod_vec_init(len);
        c = _nmod_vec_init(m);

        if (top)
        {
            for (j = 0; j < m * len; j++)
                nmod_mat_entry(A, j / FLINT_MAX(len, 1), j % FLINT_MAX(len, 1)) = p - 1;
            for (j = 0; j < len; j++)
                b[j] = p - 1;
        }
        else
        {
            nmod_mat_randfull(A, state);
            for (j = 0; j < len; j++)
                b[j] = n_randint(state, p);
        }

        nmod_mat_mul_nmod_vec(c, A, b, len);

        params = _nmod_vec_dot_params(len, A->mod);
        for (j = 0; j < m; j++)
            if (c[j] != _nmod_vec_dot(nmod_mat_entry_ptr(A, j, 0), b, len,
                                      A->mod, params))
                TEST_FUNCTION_FAIL("p = %wu, m = %wd, len = %wd, row %wd\n",
                                   p, m, len, j);

        nmod_mat_clear(A);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
    }

    TEST_FUNCTION_END(state);
}
