/*
    Copyright (C) 2010,2012 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_mat.h"

/* gcc11 on x86_64 generates significantly worse code with -O3 */
PUSH_OPTIONS
OPTIMIZE_O2

/*
with op = 0, computes D = A*B
with op = 1, computes D = C + A*B
with op = -1, computes D = C - A*B
*/

/*
    The basic code. In the _DOT2_HALF band it runs the one-word products of
    _NMOD_VEC_DOT2_HALF, not the _DOT2 loop that NMOD_VEC_DOT runs there:
    products of 16 x 16 matrices at 32 bits are 1.17-1.39x faster on Ice
    Lake, Cascade Lake, Zen 4 and Meteor Lake (Dec 2026). Each loop nest is
    a function of its own, not inlined: when both were compiled within
    _nmod_mat_mul_classical_op, the products of 8 x 8 matrices in the
    one-limb and split bands ran 0.87-0.97x as fast. On AArch64 the basic
    code keeps the single inlined nest of NMOD_VEC_DOT: on Apple M4, the
    one-word loop ran the products of 16 x 16 matrices at 32 bits 0.57x as
    fast, and an out-of-line nest ran 0.93-0.96x as fast at some sizes.
*/
#if defined(__aarch64__)
static inline void
#else
FLINT_STATIC_NOINLINE void
#endif
_nmod_mat_addmul_basic_op(nn_ptr D, slong Dstride, nn_srcptr C, slong Cstride, nn_srcptr A, slong Astride,
    nn_srcptr B, slong Bstride, slong m, slong k, slong n, int op, nmod_t mod, dot_params_t params)
{
    slong i, j, l;
    ulong c;

    for (i = 0; i < m; i++)
    {
        for (j = 0; j < n; j++)
        {
            NMOD_VEC_DOT(c, l, k, A[i * Astride + l], B[l * Bstride + j], mod, params);

            if (op == 1)
                c = nmod_add(C[i * Cstride + j], c, mod);
            else if (op == -1)
                c = nmod_sub(C[i * Cstride + j], c, mod);

            D[i * Dstride + j] = c;
        }
    }
}

#if !defined(__aarch64__)
FLINT_STATIC_NOINLINE void
_nmod_mat_addmul_basic_half_op(nn_ptr D, slong Dstride, nn_srcptr C, slong Cstride, nn_srcptr A, slong Astride,
    nn_srcptr B, slong Bstride, slong m, slong k, slong n, int op, nmod_t mod)
{
    slong i, j, l;
    ulong c;

    for (i = 0; i < m; i++)
    {
        for (j = 0; j < n; j++)
        {
            _NMOD_VEC_DOT2_HALF(c, l, k, A[i * Astride + l], B[l * Bstride + j], mod)

            if (op == 1)
                c = nmod_add(C[i * Cstride + j], c, mod);
            else if (op == -1)
                c = nmod_sub(C[i * Cstride + j], c, mod);

            D[i * Dstride + j] = c;
        }
    }
}
#endif

static inline void
_nmod_mat_addmul_transpose_op(nn_ptr D, slong Dstride, nn_srcptr C, slong Cstride, nn_srcptr A, slong Astride,
    nn_srcptr B, slong Bstride, slong m, slong k, slong n, int op, nmod_t mod, dot_params_t params)
{
    nn_ptr tmp;
    ulong c;
    slong i, j;

    tmp = flint_malloc(sizeof(ulong) * k * n);

    _nmod_mat_transpose(tmp, k, B, Bstride, k, n);

    for (i = 0; i < m; i++)
    {
        for (j = 0; j < n; j++)
        {
            c = _nmod_vec_dot(A + i * Astride, tmp + j*k, k, mod, params);

            if (op == 1)
                c = nmod_add(C[i * Cstride + j], c, mod);
            else if (op == -1)
                c = nmod_sub(C[i * Cstride + j], c, mod);

            D[i * Dstride + j] = c;
        }
    }

    flint_free(tmp);
}

/* Assumes nlimbs = 1 */
static void
_nmod_mat_addmul_packed_op(nn_ptr D, slong Dstride, nn_srcptr C, slong Cstride, nn_srcptr A, slong Astride,
    nn_srcptr B, slong Bstride, slong M, slong N, slong K, int op, nmod_t mod)
{
    slong i, j, k;
    slong Kpack;
    int pack, pack_bits;
    ulong c, d, mask;
    nn_ptr tmp;
    nn_srcptr Aptr;
    nn_ptr Tptr;

    /* bound unreduced entry */
    c = N * (mod.n-1) * (mod.n-1);
    pack_bits = FLINT_BIT_COUNT(c);
    pack = FLINT_BITS / pack_bits;
    Kpack = (K + pack - 1) / pack;

    if (pack_bits == FLINT_BITS)
        mask = UWORD(-1);
    else
        mask = (UWORD(1) << pack_bits) - 1;

    tmp = _nmod_vec_init(Kpack * N);

    /* pack and transpose B */
    for (i = 0; i < Kpack; i++)
    {
        for (k = 0; k < N; k++)
        {
            c = B[k * Bstride + i * pack];

            for (j = 1; j < pack && i * pack + j < K; j++)
                c |= B[k * Bstride + i * pack + j] << (pack_bits * j);

            tmp[i * N + k] = c;
        }
    }

    /* multiply */
    for (i = 0; i < M; i++)
    {
        for (j = 0; j < Kpack; j++)
        {
            Aptr = A + i * Astride;
            Tptr = tmp + j * N;

            c = 0;

            /* unroll by 4 */
            for (k = 0; k + 4 <= N; k += 4)
            {
                c += Aptr[k + 0] * Tptr[k + 0];
                c += Aptr[k + 1] * Tptr[k + 1];
                c += Aptr[k + 2] * Tptr[k + 2];
                c += Aptr[k + 3] * Tptr[k + 3];
            }

            for ( ; k < N; k++)
                c += Aptr[k] * Tptr[k];

            /* unpack and reduce */
            for (k = 0; k < pack && j * pack + k < K; k++)
            {
                d = (c >> (k * pack_bits)) & mask;
                NMOD_RED(d, d, mod);

                if (op == 1)
                    d = nmod_add(C[i * Cstride + j * pack + k], d, mod);
                else if (op == -1)
                    d = nmod_sub(C[i * Cstride + j * pack + k], d, mod);

                D[i * Dstride + j * pack + k] = d;
            }
        }
    }

    _nmod_vec_clear(tmp);
}

/*
    Whether to transpose B for m = 2 to NMOD_MAT_MUL_TRANSPOSE_CUTOFF - 1
    rows (k >= NMOD_MAT_MUL_TRANSPOSE_CUTOFF). The basic code reads the
    columns of B with stride n; the transposed code pays for a copy of B
    (k n words), then runs contiguous dot products. Transposing paid (2 to
    8 rows, k = 24 to 512, n = 2 to 512, 20 to 60 bits; Apple M4, Zen 4,
    Ice Lake SP, Meteor Lake):
    - from k = 256 with 4 rows or more, and from k = 1000 (the former rule):
      at 50 and 60 bits the basic code was 1.2 to 3.1 times slower there on
      average on Zen 4 and Ice Lake SP (up to 4.2 times), even for n = 4;
    - from k = 32 where the dot products are vectorized (_DOT1, _DOT_POW2;
      moduli below 2^32 with AVX2), with n >= 4 below k = 64;
    - otherwise once B is large enough: from k n = 2^13 with AVX2, whose
      dot products above 2^32 are vectorized from some length, and 2^15
      elsewhere (scalar dot products above 2^32, as on NEON).
    Against the former rule alone, this took 0.65 (Zen 4), 0.82 (Ice Lake
    SP) and 0.89 (M4) of the time on average, within 1.2% of the better of
    the two codes. Zen 4 gained the most: there the column reads alias in
    the cache when n is a power of two (transposed / basic down to 0.06 at
    k = n = 512).
*/
static int
_nmod_mat_mul_classical_transpose_wanted(slong m, slong k, slong n,
                                         dot_params_t params, nmod_t mod)
{
    int vec = params.method == _DOT1 || params.method == _DOT_POW2
              || (NMOD_VEC_LIB_HAVE_AVX2 && mod.norm >= FLINT_BITS - 32);

    if (m < 2)
        return 0;

    if (k >= 1000 || (m >= 4 && k >= 256))
        return 1;

    if (vec && k >= 32 && (n >= 4 || k >= 64))
        return 1;

    return k >= 64 && (ulong) k * (ulong) n
                          >= (NMOD_VEC_LIB_HAVE_AVX2 ? UWORD(1) << 13
                                                     : UWORD(1) << 15);
}

void
_nmod_mat_mul_classical_op(nmod_mat_t D, const nmod_mat_t C,
                                const nmod_mat_t A, const nmod_mat_t B, int op)
{
    slong m, k, n;
    nmod_t mod;

    mod = A->mod;
    m = A->r;
    k = A->c;
    n = B->c;

    if (m == 0 || n == 0)
        return;

    if (k == 0 || mod.n == 1)  // covers params.method == _DOT0
    {
        if (op == 0)
            nmod_mat_zero(D);
        else
            nmod_mat_set(D, C);
        return;
    }

    const dot_params_t params = _nmod_vec_dot_params(k, mod);

    // TODO vec_dot changes --> thresholds to re-examine
    if (params.method == _DOT1 && m > 10 && k > 10 && n > 10)
    {
        _nmod_mat_addmul_packed_op(D->entries, D->stride,
            (op == 0) ? NULL : C->entries,
            (op == 0) ? 0 : C->stride,
            A->entries, A->stride, B->entries, B->stride, m, k, n, op, D->mod);
    }
    /*
        a small inner dimension, or few rows where transposing B does not
        pay (see _nmod_mat_mul_classical_transpose_wanted): the basic code,
        which reads the columns of B with stride n; otherwise transpose +
        nmod_vec_dot, to benefit from contiguous dot products (vectorized
        for most moduli)
    */
    else if (k < NMOD_MAT_MUL_TRANSPOSE_CUTOFF
        || (m < NMOD_MAT_MUL_TRANSPOSE_CUTOFF
            && !_nmod_mat_mul_classical_transpose_wanted(m, k, n, params, mod)))
    {
#if !defined(__aarch64__)
        if (params.method == _DOT2_HALF)
            _nmod_mat_addmul_basic_half_op(D->entries, D->stride,
                (op == 0) ? NULL : C->entries,
                (op == 0) ? 0 : C->stride,
                A->entries, A->stride, B->entries, B->stride, m, k, n, op, D->mod);
        else
#endif
        _nmod_mat_addmul_basic_op(D->entries, D->stride,
            (op == 0) ? NULL : C->entries,
            (op == 0) ? 0 : C->stride,
            A->entries, A->stride, B->entries, B->stride, m, k, n, op, D->mod, params);
    }
    else
    {
        _nmod_mat_addmul_transpose_op(D->entries, D->stride,
            (op == 0) ? NULL : C->entries,
            (op == 0) ? 0 : C->stride,
            A->entries, A->stride, B->entries, B->stride, m, k, n, op, D->mod, params);
    }
}


void
nmod_mat_mul_classical(nmod_mat_t C, const nmod_mat_t A, const nmod_mat_t B)
{
    _nmod_mat_mul_classical_op(C, NULL, A, B, 0);
}

POP_OPTIONS
