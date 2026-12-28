/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "nmod_vec.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

/* random moduli, more often near the bounds of the kinds of tiles */
static ulong
random_modulus_tiles(flint_rand_t state)
{
    const int bits = 2 + n_randint(state, FLINT_BITS - 1);
    ulong n;

    switch (n_randint(state, 4))
    {
        case 0:     /* just below a power of two */
            n = (bits == FLINT_BITS ? UWORD_MAX : (UWORD(1) << bits) - 1)
                    - n_randint(state, 3);
            break;
        case 1:     /* just above a power of two */
            n = (UWORD(1) << (bits - 1)) + n_randint(state, 4);
            break;
        case 2:
            n = n_randbits(state, bits);
            /* a random power of 2 */
            n = (n >> n_randint(state, bits)) | 1;
            n <<= bits - FLINT_BIT_COUNT(n);
            break;
        default:
            n = n_randbits(state, bits);
    }

    return FLINT_MAX(n, 2);
}

/* mode 0: random entries, 1: all n - 1, 2: about half of them near n */
static void
randfull_tiles(nmod_mat_t mat, flint_rand_t state, int mode)
{
    const ulong n = mat->mod.n;
    slong i, j;

    for (i = 0; i < mat->r; i++)
        for (j = 0; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = (mode == 1) ? n - 1
                : (mode == 2 && n_randint(state, 2)) ? n - 1 - n_randint(state, 2)
                : n_randint(state, n);
}

#define PAGE_WORDS 512

/* an r x c matrix whose last entry is the last word of a page, copied from src
   (possibly NULL); returns the memory to be freed */
static ulong *
init_page_end(nmod_mat_t mat, slong r, slong c, const nmod_mat_struct * src,
              ulong mod)
{
    const slong len = (r * c + PAGE_WORDS - 1) / PAGE_WORDS * PAGE_WORDS;
    ulong * mem = flint_aligned_alloc(PAGE_WORDS * sizeof(ulong),
                                      len * sizeof(ulong));

    mat->entries = mem + (len - r * c);
    mat->r = r;
    mat->c = c;
    mat->stride = c;
    nmod_init(&mat->mod, mod);
    if (src != NULL)
        nmod_mat_set(mat, src);
    return mem;
}

TEST_FUNCTION_START(nmod_mat_mul_tiles, state)
{
    slong it;

    /* matrices ending at the end of a page, for which the masked loads and
       stores of the last columns are replaced */
    for (it = 0; it < 300 * flint_test_multiplier(); it++)
    {
        const slong m = 1 + n_randint(state, 10);
        const slong k = 1 + n_randint(state, 20);
        const slong n = 1 + n_randint(state, 40);
        const ulong mod = random_modulus_tiles(state);
        nmod_mat_t A, B0, C0, S, B, C, D;
        ulong * mem[3];
        int kind, op;

        nmod_mat_init(A, m, k, mod);
        nmod_mat_init(B0, k, n, mod);
        nmod_mat_init(C0, m, n, mod);
        nmod_mat_init(S, m, n, mod);
        randfull_tiles(A, state, n_randint(state, 3));
        randfull_tiles(B0, state, n_randint(state, 3));
        randfull_tiles(C0, state, n_randint(state, 3));
        mem[0] = init_page_end(B, k, n, B0, mod);
        mem[1] = init_page_end(C, m, n, C0, mod);
        mem[2] = init_page_end(D, m, n, C0, mod);

        for (kind = 1; kind <= 7; kind++)
            for (op = 0; op < 4; op++)
            {
                const int neg = op & 1;

                if (!_nmod_mat_mul_tiles(D->entries, D->stride,
                                         op < 2 ? NULL : C->entries, C->stride,
                                         A->entries, A->stride, m, k, B, neg,
                                         kind, 0))
                    continue;

                nmod_mat_mul_classical(S, A, B0);
                if (neg)
                    nmod_mat_neg(S, S);
                if (op >= 2)
                    nmod_mat_add(S, S, C0);

                if (!nmod_mat_equal(D, S))
                    TEST_FUNCTION_FAIL("end of page: kind %d, op %d\n"
                        "m = %wd, k = %wd, n = %wd, modulus = %wu\n",
                        kind, op, m, k, n, mod);
            }

        /* the route of nmod_mat_mul, and the rows path */
        nmod_mat_mul_classical(S, A, B0);
        nmod_mat_mul(D, A, B);
        if (!nmod_mat_equal(D, S))
            TEST_FUNCTION_FAIL("end of page: nmod_mat_mul\n"
                "m = %wd, k = %wd, n = %wd, modulus = %wu\n", m, k, n, mod);

        {
            const slong r = FLINT_MIN(m, NMOD_MAT_MUL_ROWS_MAX);
            ulong * d[NMOD_MAT_MUL_ROWS_MAX];
            const ulong * a[NMOD_MAT_MUL_ROWS_MAX];
            slong i;

            nmod_mat_set(D, C0);
            for (i = 0; i < r; i++)
            {
                d[i] = nmod_mat_entry_ptr(D, m - r + i, 0);
                a[i] = nmod_mat_entry_ptr(A, m - r + i, 0);
            }
            if (_nmod_mat_mul_rows_simd(d, a, r, k, B))
                for (i = 0; i < r; i++)
                    if (!_nmod_vec_equal(d[i],
                                nmod_mat_entry_ptr(S, m - r + i, 0), n))
                        TEST_FUNCTION_FAIL("end of page: rows path\n"
                            "m = %wd, k = %wd, n = %wd, modulus = %wu\n",
                            r, k, n, mod);
        }

        flint_aligned_free(mem[0]);
        flint_aligned_free(mem[1]);
        flint_aligned_free(mem[2]);
        nmod_mat_clear(A);
        nmod_mat_clear(B0);
        nmod_mat_clear(C0);
        nmod_mat_clear(S);
    }

    for (it = 0; it < 500 * flint_test_multiplier(); it++)
    {
        const slong m = 1 + n_randint(state, 14);
        const slong k = 1 + n_randint(state, n_randint(state, 8) ? 20 : 600);
        const slong n = 1 + n_randint(state, n_randint(state, 8) ? 70 : 500);
        const ulong mod = random_modulus_tiles(state);
        const int mode = n_randint(state, 3);
        /* strides larger than the lengths of the rows, sometimes */
        const slong ea = n_randint(state, 4), eb = n_randint(state, 4);
        const slong ed = n_randint(state, 4), jb = n_randint(state, 4);
        nmod_mat_t A, A0, B, B0, C, D, D0, AB, S;
        int kind, op;

        nmod_mat_init(A0, m, k + ea, mod);
        nmod_mat_init(B0, k, jb + n + eb, mod);
        nmod_mat_init(D0, m, n + ed, mod);
        nmod_mat_init(C, m, n, mod);
        nmod_mat_init(AB, m, n, mod);
        nmod_mat_init(S, m, n, mod);
        nmod_mat_window_init(A, A0, 0, 0, m, k);
        nmod_mat_window_init(B, B0, 0, jb, k, jb + n);
        nmod_mat_window_init(D, D0, 0, 0, m, n);

        randfull_tiles(A0, state, mode);
        randfull_tiles(B0, state, mode);
        randfull_tiles(C, state, n_randint(state, 3));
        nmod_mat_mul_classical(AB, A, B);

        for (kind = 0; kind <= 8; kind++)
        {
            const int auto_kind = (kind == 0);
            const int kd = auto_kind ? _nmod_mat_mul_tiles_kind(k, mod) : kind;

            /* A B, - A B, C + A B, C - A B, then the last two in place */
            for (op = 0; op < 6; op++)
            {
                const int neg = op & 1, copy = n_randint(state, 2);
                const nmod_mat_struct * E = (op < 2) ? NULL : (op < 4) ? C : D;
                slong i, j;

                randfull_tiles(D0, state, 0);
                if (op >= 4)
                    nmod_mat_set(D, C);
                nmod_mat_set(S, D);

                if (!_nmod_mat_mul_tiles(D->entries, D->stride,
                                         E == NULL ? NULL : E->entries,
                                         E == NULL ? 0 : E->stride,
                                         A->entries, A->stride, m, k, B,
                                         neg, kd, copy))
                {
                    /* declined: nothing written, and never the kind chosen
                       for this modulus */
                    if ((auto_kind && kd != 0) || !nmod_mat_equal(D, S))
                        TEST_FUNCTION_FAIL("declined: kind %d, n = %wu\n",
                                           kd, mod);
                    continue;
                }

                if (op < 2)
                    nmod_mat_zero(S);
                else
                    nmod_mat_set(S, C);
                if (neg)
                    nmod_mat_sub(S, S, AB);
                else
                    nmod_mat_add(S, S, AB);

                if (!nmod_mat_equal(D, S))
                    TEST_FUNCTION_FAIL("kind %d, op %d, copy %d\n"
                        "m = %wd, k = %wd, n = %wd, modulus = %wu\n",
                        kd, op, copy, m, k, n, mod);

                /* nothing written after the rows: mark the entries there,
                   then run again */
                for (i = 0; i < m; i++)
                    for (j = n; j < n + ed; j++)
                        nmod_mat_entry(D0, i, j) = (i + j) % mod;
                if (op < 4)
                    _nmod_mat_mul_tiles(D->entries, D->stride,
                                        E == NULL ? NULL : E->entries,
                                        E == NULL ? 0 : E->stride,
                                        A->entries, A->stride, m, k, B,
                                        neg, kd, copy);
                for (i = 0; i < m; i++)
                    for (j = n; j < n + ed; j++)
                        if (nmod_mat_entry(D0, i, j) != (ulong) (i + j) % mod)
                            TEST_FUNCTION_FAIL("write after the row, kind %d, "
                                "m = %wd, k = %wd, n = %wd, modulus = %wu\n",
                                kd, m, k, n, mod);
            }
        }

        nmod_mat_window_clear(A);
        nmod_mat_window_clear(B);
        nmod_mat_window_clear(D);
        nmod_mat_clear(A0);
        nmod_mat_clear(B0);
        nmod_mat_clear(D0);
        nmod_mat_clear(C);
        nmod_mat_clear(AB);
        nmod_mat_clear(S);
    }

    TEST_FUNCTION_END(state);
}
