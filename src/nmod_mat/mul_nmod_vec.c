/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod_vec.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

#if NMOD_MAT_HAVE_VECMAT_NEON

/*
    c[j] = sum_{i < len} x[i] y[j][i] for R <= 4 vectors y[j] sharing the
    loads of x, NEON, entries below n <= 2^31 (ulong), F products per lane
    between two folds (_nmod_vec_dot_folds). Each step of 8 entries feeds
    four accumulators per y[j] (lanes 0-1 and 2-3 of its two vectors of 4
    entries, umlal and umlal2), so that the latency of umlal is hidden; the
    pattern of the split dot products of msolve's sparse FGLM (3 rows per
    pass, 4 accumulators per row, which doubled their throughput in cache
    against 2 on an Apple M4 Max), with the folds of the fold path instead
    of a split at bit 56 (31-bit moduli included). The last len mod 8
    products are added to the two-word totals.
*/
FLINT_FORCE_INLINE void
neon_dots(ulong * c, const ulong * x, const ulong * const * y, int R,
          slong len, nmod_t mod, slong F)
{
    const slong len8 = len & ~(slong) 7;
    uint64x2_t acc[4][4], hs[4];
    uint32x4_t x0, x1, y0, y1;
    slong i = 0, iend, p;
    int j, q;

    for (j = 0; j < R; j++)
    {
        for (q = 0; q < 4; q++)
            acc[j][q] = vdupq_n_u64(0);
        hs[j] = vdupq_n_u64(0);
    }

    while (i < len8)
    {
        /* one product per lane of each accumulator per step */
        iend = FLINT_MIN(len8, i + 8 * F);

        for ( ; i < iend; i += 8)
        {
            x0 = _nmod_mat_neon_load4(x + i);
            x1 = _nmod_mat_neon_load4(x + i + 4);
            for (j = 0; j < R; j++)
            {
                y0 = _nmod_mat_neon_load4(y[j] + i);
                y1 = _nmod_mat_neon_load4(y[j] + i + 4);
                _nmod_mat_neon_mac(acc[j], y0, x0);
                _nmod_mat_neon_mac(acc[j] + 2, y1, x1);
            }
        }

        for (j = 0; j < R; j++)
            for (q = 0; q < 4; q++)
                hs[j] = vaddq_u64(hs[j], _nmod_mat_neon_fold(&acc[j][q]));
    }

    for (j = 0; j < R; j++)
    {
        /* the accumulators below 2^32, the lanes of hs below 2^63 for
           len < 2^34 */
        const ulong l = vaddvq_u64(vaddq_u64(vaddq_u64(acc[j][0], acc[j][1]),
                                             vaddq_u64(acc[j][2], acc[j][3])));
        const ulong h = vaddvq_u64(hs[j]);
        ulong t1, t0, s1, s0;

        add_ssaaaa(t1, t0, h >> 32, h << 32, UWORD(0), l);
        for (p = len8; p < len; p++)
        {
            umul_ppmm(s1, s0, x[p], y[j][p]);
            add_ssaaaa(t1, t0, t1, t0, s1, s0);
        }
        NMOD2_RED2(c[j], t1, t0, mod);
    }
}

void
_nmod_mat_neon_dots(ulong * c, const ulong * x, const ulong * const * y,
                    slong R, slong len, nmod_t mod, slong F)
{
    FLINT_ASSERT(1 <= R && R <= 4 && mod.n <= (UWORD(1) << 31));
    FLINT_ASSERT(len >= 0 && len < (WORD(1) << 34) && F >= 4);

    switch (R)
    {
        case 1: neon_dots(c, x, y, 1, len, mod, F); break;
        case 2: neon_dots(c, x, y, 2, len, mod, F); break;
        case 3: neon_dots(c, x, y, 3, len, mod, F); break;
        case 4: neon_dots(c, x, y, 4, len, mod, F); break;
        default: FLINT_UNREACHABLE;
    }
}

#endif

/*
    c = A b, one dot product per row of A; on NEON for n <= 2^31, three rows
    at a time sharing the loads of b (_nmod_mat_neon_dots), where
    _nmod_vec_dot is scalar.
*/
void nmod_mat_mul_nmod_vec(
    ulong * c,
    const nmod_mat_t A,
    const ulong * b, slong blen)
{
    const slong len = FLINT_MIN(A->c, blen);

#if NMOD_MAT_HAVE_VECMAT_NEON
    if (A->mod.n <= (UWORD(1) << 31) && len >= 1)
    {
        const slong F = _nmod_vec_dot_folds(A->mod.n);
        const ulong * y[3];
        slong i, j, R;

        for (i = 0; i < A->r; i += R)
        {
            R = FLINT_MIN(A->r - i, 3);
            for (j = 0; j < R; j++)
                y[j] = nmod_mat_entry_ptr(A, i + j, 0);
            _nmod_mat_neon_dots(c + i, b, y, R, len, A->mod, F);
        }
        return;
    }
#endif

    const dot_params_t params = _nmod_vec_dot_params(len, A->mod);

    for (slong i = 0; i < A->r; i++)
        c[i] = _nmod_vec_dot(nmod_mat_entry_ptr(A, i, 0), b, len, A->mod, params);
}

void nmod_mat_mul_nmod_vec_ptr(
    ulong * const * c,
    const nmod_mat_t A,
    const ulong * const * b, slong blen)
{
    slong i;
    slong len = FLINT_MIN(A->c, blen);
    slong nrows = A->r;
    ulong * bb, * cc;
    TMP_INIT;

    TMP_START;

    bb = TMP_ARRAY_ALLOC(len, ulong);
    cc = TMP_ARRAY_ALLOC(nrows, ulong);

    for (i = 0; i < len; i++)
        bb[i] = b[i][0];

    nmod_mat_mul_nmod_vec(cc, A, bb, len);

    for (i = 0; i < nrows; i++)
        c[i][0] = cc[i];

    TMP_END;
}
