/*
    Copyright (C) 2010 Fredrik Johansson
    Copyright (C) 2020 William Hart
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_mat.h"
#include "thread_support.h"

#include "longlong.h"
#include "flint-mparam.h"
#include "nmod_mat/impl.h"

#if FLINT_BITS == 64

/*
    Dimension from which nmod_mat_mul_blas is preferred when one dgemm pass
    suffices (0: never), for the current thread count: BLAS_1PASS_CUTOFF
    measured with 1 thread, BLAS_1PASS_CUTOFF_MT with 4, their geometric
    mean for 2 threads, and the latter for 3 threads or more.
*/
static slong
_blas_1pass_cutoff(slong num_threads)
{
    slong c1 = FLINT_NMOD_MAT_MUL_BLAS_1PASS_CUTOFF;
    slong c4 = FLINT_NMOD_MAT_MUL_BLAS_1PASS_CUTOFF_MT;

    if (num_threads <= 1)
        return c1;
    if (num_threads >= 3 || c1 <= 0 || c4 <= 0)
        return c4;
    return (slong) n_sqrt((ulong) c1 * (ulong) c4);
}

/*
    Whether nmod_mat_mul_blas is preferred to the kernels for n < 2^32: from
    BLAS_1PASS_CUTOFF(_MT) on (0: never) when it can do the product in one
    dgemm pass, k*(n/2)^2 < 2^53. Here half < 2^31, so half^2 does not
    overflow. min_dim > 100: the BLAS branch of nmod_mat_mul requires it, and
    the kernels must not be skipped without BLAS taking over.
*/
static int
_blas_1pass_wanted(slong k, slong min_dim, ulong modn, slong num_threads)
{
    const ulong half = modn / 2;
    const slong cut = _blas_1pass_cutoff(num_threads);

    return cut > 0 && min_dim >= cut && min_dim > 100
        && (half == 0 || (ulong) k <= ((UWORD(1) << 53) - 1) / (half * half));
}

#endif

/*
    C = A * B with all dimensions at most tmax (a constant at each call
    site, <= 8): the bound k (n - 1)^2 on the dot products tells whether
    they fit one word, two words with the high word below n (one reduction
    by NMOD_RED2_BOUNDED if nu + bitcount(k) <= FLINT_BITS - 2, else by
    NMOD_RED2), or three words. The bound with k = tmax decides for most
    moduli; the bound with the actual k only for the others.
*/
FLINT_FORCE_INLINE void
_nmod_mat_mul_tiny_impl(nmod_mat_t C, const nmod_mat_t A, const nmod_mat_t B,
                        slong tmax)
{
    const slong m = A->r, k = A->c, n = B->c;
    const nmod_t mod = C->mod;
    ulong t[64], bh, bl, kh, kl, s0, s1, s2, h, l;
    slong i, j, q;
    int words;

    FLINT_ASSERT(m <= tmax && k <= tmax && n <= tmax && tmax <= 8);

    /* (bh, bl) = (n - 1)^2 */
    umul_ppmm(bh, bl, mod.n - 1, mod.n - 1);

    if (bh == 0 && bl <= UWORD_MAX / tmax)
        words = 1;
    else if (bh != 0 && bh + 1 <= mod.n / tmax)
        words = 2;
    else
    {
        /* one word if bh = 0 and k bl does not overflow; otherwise two
           words if bh = 0 (then k < n) or k (bh + 1) <= n */
        umul_ppmm(kh, kl, (bh == 0) ? bl : bh + 1, (ulong) k);
        words = (bh == 0) ? ((kh == 0) ? 1 : 2)
                          : ((kh == 0 && kl <= mod.n) ? 2 : 3);
    }

    if (words == 1)
    {
        for (i = 0; i < m; i++)
        {
            const ulong * a = nmod_mat_entry_ptr(A, i, 0);
            for (j = 0; j < n; j++)
            {
                s0 = 0;
                for (q = 0; q < k; q++)
                    s0 += a[q] * nmod_mat_entry(B, q, j);
                NMOD_RED(t[i * n + j], s0, mod);
            }
        }
    }
    else if (words == 2 && NMOD_BITS(mod) + FLINT_BIT_COUNT((ulong) k) <= FLINT_BITS - 2)
    {
        /* the sums are below k 2^(2 nu) <= 2^(nu + FLINT_BITS - 2) (and
           nu >= 3, as two words are needed) */
        for (i = 0; i < m; i++)
        {
            const ulong * a = nmod_mat_entry_ptr(A, i, 0);
            for (j = 0; j < n; j++)
            {
                s1 = s0 = 0;
                for (q = 0; q < k; q++)
                {
                    umul_ppmm(h, l, a[q], nmod_mat_entry(B, q, j));
                    add_ssaaaa(s1, s0, s1, s0, h, l);
                }
                NMOD_RED2_BOUNDED(t[i * n + j], s1, s0, mod);
            }
        }
    }
    else if (words == 2)
    {
        for (i = 0; i < m; i++)
        {
            const ulong * a = nmod_mat_entry_ptr(A, i, 0);
            for (j = 0; j < n; j++)
            {
                s1 = s0 = 0;
                for (q = 0; q < k; q++)
                {
                    umul_ppmm(h, l, a[q], nmod_mat_entry(B, q, j));
                    add_ssaaaa(s1, s0, s1, s0, h, l);
                }
                NMOD_RED2(t[i * n + j], s1, s0, mod);
            }
        }
    }
    else
    {
        /* the sums are below k 2^(2 nu) <= 2^(2 nu + 3): NMOD_RED3_BOUNDED
           applies if nu <= FLINT_BITS - 1 (here nu > FLINT_BITS / 2) */
        for (i = 0; i < m; i++)
        {
            const ulong * a = nmod_mat_entry_ptr(A, i, 0);
            for (j = 0; j < n; j++)
            {
                s2 = s1 = s0 = 0;
                for (q = 0; q < k; q++)
                {
                    umul_ppmm(h, l, a[q], nmod_mat_entry(B, q, j));
                    add_sssaaaaaa(s2, s1, s0, s2, s1, s0, UWORD(0), h, l);
                }
                if (mod.norm != 0)
                    NMOD_RED3_BOUNDED(t[i * n + j], s2, s1, s0, mod);
                else
                    NMOD_RED3(t[i * n + j], s2, s1, s0, mod);
            }
        }
    }

    for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
            nmod_mat_entry(C, i, j) = t[i * n + j];
}

/* C = A * B for A of size 1 x 1 (not inlined, to keep the code of
   nmod_mat_mul before it small) */
FLINT_STATIC_NOINLINE void
_nmod_mat_mul_scalar_row(nmod_mat_t C, const nmod_mat_t A, const nmod_mat_t B)
{
    _nmod_vec_scalar_mul_nmod(nmod_mat_entry_ptr(C, 0, 0),
                              nmod_mat_entry_ptr(B, 0, 0), B->c,
                              nmod_mat_entry(A, 0, 0), C->mod);
}

void
_nmod_mat_mul_tiny(nmod_mat_t C, const nmod_mat_t A, const nmod_mat_t B)
{
    _nmod_mat_mul_tiny_impl(C, A, B, 8);
}

/* nmod_mat_mul has a section of its own for NEON (and any other target
   whose vector code has neither IFMA nor the x86 integer tiers) */
#define NMOD_MAT_MUL_NEON_SECTION (FLINT_BITS == 64 && NMOD_MAT_HAVE_FPV \
    && !NMOD_MAT_HAVE_VECMAT_U64 && !NMOD_MAT_HAVE_MUL_U52)

#if NMOD_MAT_MUL_NEON_SECTION

/* routes of nmod_mat_mul on NEON for 2 to 2 NMOD_MAT_MUL_ROWS_MAX rows */
#define NMOD_MAT_NEON_ROWS 0        /* the rows path (by blocks beyond
                                       NMOD_MAT_MUL_ROWS_MAX rows) */
#define NMOD_MAT_NEON_COLS 1        /* the few-columns path */
#define NMOD_MAT_NEON_CLASSICAL 2   /* nmod_mat_mul_classical */
#define NMOD_MAT_NEON_U32 3         /* nmod_mat_mul_u32 */

/*
    Which route nmod_mat_mul takes on NEON for m = 2 to 2 ROWS_MAX rows (8),
    k >= 2 and n columns, for n <= 2^31 (the fold tier of the rows path) or
    2^31 < n < 2^50 (its fp50 tier; up to ROWS_MAX rows for n <= 2^32). The
    rule of ROWS_MAX rows also decides for the blocks beyond. Fitted on
    Apple M4 (all the routes timed at 20, 31 and 50 bits, m = 2..8, k, n =
    2..512; blocks: 5 to 64 rows, k, n = 64..8192).

    - n <= 2^31: the classical code at small k (up to 2.4 times faster
      than the fold tier, whose final reduction is scalar), the u32 kernel
      at small k with more columns (up to 2.5 times faster at 4 rows), the
      few-columns path at 2 and 3 columns (1.3-1.9 times faster from
      k = 64, and from k = 32 with 4 rows or more: 0.52-0.93 of the time
      of the other routes) and at 4 columns with 5 to 8 rows from k = 16
      (0.32-0.90; up to 1.27 times slower with 2 to 4 rows); blocks of up
      to 4 rows won against the u32 kernel at 5 and 6
      rows (0.73-0.93 of its time on average from k, n = 64) but lost at 7
      and 8 (1.02-1.14 times), except for k >= 64 and n <= 32 (see
      _nmod_mat_mul_rows_band_max). Replay of the measurements: 1.00-1.01
      times the best route on average at 2 to 4 rows (1.10-1.24 with the
      fold tier always taken), 1.01-1.03 at 5 to 8 (1.23-1.42).
    - Otherwise, for n <= 2^32 the u32 kernel where it is faster (larger k
      and n; from 4 rows for 32-bit n, where its folds come every few
      products), then the classical code where it is faster (n <= 3, and
      small n relative to k), otherwise the rows path. At 50 bits the
      blocks (up to 8 rows) beat the k52 kernel, the only one on Apple at
      33 to 52 bits, which was 1.8-6.7 times slower for k <= 16: 1.01-1.02
      times the best route on average at 5 to 8 rows instead of 1.47-1.79.
*/
static int
_nmod_mat_mul_neon_route(slong m, slong k, slong n, ulong modn)
{
    const slong r = FLINT_MIN(m, NMOD_MAT_MUL_ROWS_MAX);

    if (NMOD_MAT_HAVE_VECMAT_NEON && modn <= (UWORD(1) << 31))
    {
        if (n <= 3)
            return (k >= (r == 4 ? 32 : 64)) ? NMOD_MAT_NEON_COLS
                                              : NMOD_MAT_NEON_CLASSICAL;
        if (n == 4 && m >= 5 && k >= 16)
            return NMOD_MAT_NEON_COLS;
        if ((k <= 4 && (r == 2 || n <= (r == 3 ? 64 : 12)))
                || (n <= 6 && k <= 8))
            return NMOD_MAT_NEON_CLASSICAL;
        if ((r == 4 && k <= 24 && n >= 16) || (r == 3 && k <= 8 && n >= 128)
                || (m > 6 && !(k >= 64 && n <= 32)))
            return NMOD_MAT_NEON_U32;
        return NMOD_MAT_NEON_ROWS;
    }

    if (m <= NMOD_MAT_MUL_ROWS_MAX && modn <= (UWORD(1) << 32)
            && ((m >= 4 && ((k >= 16 && n >= (k >= 512 ? 6 : 4))
                            || (k >= 8 && n >= 16)))
                || (modn <= (UWORD(1) << 31)
                    && ((m == 3 && ((k >= 32 && n >= 8) || (k >= 16 && n >= 20)))
                        || (m == 2 && k >= 128 && n >= 24)))))
        return NMOD_MAT_NEON_U32;

    if (n <= 3 || (n <= 6 && k >= 8)
            || (n <= 12 && n * (r == 2 ? 3 : 5) <= k)
            || (r == 2 && k >= 128 && n <= 20)
            || (k >= 512 && n <= 24))
        return NMOD_MAT_NEON_CLASSICAL;

    return NMOD_MAT_NEON_ROWS;
}

/* the most rows for which nmod_mat_mul follows _nmod_mat_mul_neon_route
   (n < 2^50); between 2^31 and 2^32 the kernels take more rows */
#define NMOD_MAT_NEON_ROUTE_MAX_ROWS(n) \
    ((NMOD_MAT_HAVE_VECMAT_NEON && ((n) <= (UWORD(1) << 31) \
                                    || (n) > (UWORD(1) << 32))) \
     ? 2 * NMOD_MAT_MUL_ROWS_MAX : NMOD_MAT_MUL_ROWS_MAX)

#endif

/*
    Few columns and a long k (8 to 23 columns, k > 8n) for which the rows path
    is used with one thread for any number of rows of A, by blocks beyond
    NMOD_MAT_MUL_ROWS_MAX, unless the tiles take the shape. There the kernels
    pad B to a whole tile, and the few-columns path and the classical code
    make one dot product per entry. Time over that of the routes used
    before, on average for m = 2 to 256, k = 128 to 1024: with IFMA, 0.78 to
    0.91 up to 2^52 (Zen 4, Ice Lake SP); on x86 without IFMA, 0.80 to 0.93
    at 51-52 bits, and 0.73 to 0.80 up to 2^26, where the tiles take k <= 32n
    and the partial vectors of columns (Meteor Lake, Cascade Lake, AVX2 code
    on Zen 4 and Ice Lake SP). The rows path lost at 31 bits without IFMA,
    and does not gain above 2^52.
*/
static int
_nmod_mat_mul_rows_long(slong k, slong n, ulong modn)
{
#if FLINT_BITS == 64
    if (n < 8 || n >= 24 || k <= 8 * n)
        return 0;
    if (NMOD_MAT_HAVE_MUL_U52)
        return modn <= (UWORD(1) << 52);
    if (NMOD_MAT_HAVE_VECMAT_U32)
        return modn < (UWORD(1) << 26)
            || (modn >= (UWORD(1) << 50) && modn <= (UWORD(1) << 52));
#endif
    (void) k; (void) n; (void) modn;
    return 0;
}

/*
    Whether nmod_mat_mul tries the rows path for m = 2..NMOD_MAT_MUL_ROWS_MAX
    rows, k >= 2 and n columns, when the modulus modn has one (on top of the
    conditions in nmod_mat_mul). Measured on Zen 4 and Ice Lake SP
    (AVX512-IFMA), Cascade Lake (AVX-512 without IFMA) and Apple M4, 20 to
    64 bits, m = 2, 3, 4, 8, k = 2..512, n = 2..32, against what nmod_mat_mul
    does otherwise (the few-columns path, the SIMD kernels, or the classical
    code). On x86 without IFMA, where 5 to 8 rows were taken by blocks of 4
    (the band) before they were taken in one call, the same rule holds: the
    blocks won at 5 to 8 rows wherever it took a block of 4 (Cascade
    Lake, k, n = 64..2048).

    The few-columns path, for 2 to 8 rows, compared with the other routes:
    - without IFMA, n > 2^32: faster for 2 and 3 columns from k = 16, and
      for 4 columns from k = 64, usually by 5 to 20% and sometimes more;
    - with IFMA, n > 2^26: faster for 2 columns from k = 16. For 3 columns
      this depends on the processor (faster on Zen 4, slower on Ice Lake
      SP), hence FLINT_NMOD_MAT_MUL_COLS3_MIN_K;
    - with IFMA, n <= 2^26: slower, except for 2 columns from k = 128.
    Measured for k = 16 to 512 on Zen 4, Ice Lake SP, Meteor Lake and
    Cascade Lake.
*/
static int
_nmod_mat_mul_rows_wanted(slong m, slong k, slong n, ulong modn,
                          slong num_threads)
{
    int kernel_shape = (n >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM
        && (m >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM
            || (2 * m >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM
                && n >= 4 * FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM)));
    int x86_no_ifma = NMOD_MAT_HAVE_VECMAT_U64 && !NMOD_MAT_HAVE_MUL_U52;

    (void) kernel_shape;

    if (num_threads == 1 && _nmod_mat_mul_rows_long(k, n, modn))
        return 1;

#if NMOD_MAT_MUL_NEON_SECTION
    /* NEON: the routes of _nmod_mat_mul_neon_route (the band asks for
       NMOD_MAT_MUL_ROWS_MAX rows) */
    if (NMOD_MAT_HAVE_VECMAT_NEON && modn < (UWORD(1) << 50))
        return _nmod_mat_mul_neon_route(m, k, n, modn) == NMOD_MAT_NEON_ROWS;
#endif

    /* the few-columns path for 2 to 4 columns from these inner dimensions
       (see the comment above _nmod_mat_mul_rows_wanted) */
    if (n >= 2 && n <= NMOD_MAT_MUL_COLS_MAX && num_threads == 1
            && NMOD_MAT_MUL_COLS_IS_SIMD(modn))
    {
        slong kmin;

        /* without IFMA, 2 columns: the rows path below k = 8, the
           classical code from 8 to 63 and the few-columns path from 64
           (see _nmod_mat_mul_cols_wanted) */
        if (x86_no_ifma)
            kmin = (n == 2) ? 8 : (n == 3) ? 16 : (n == 4) ? 64 : WORD_MAX;
        else if (modn <= (UWORD(1) << 26))
            kmin = (n == 2) ? 128 : WORD_MAX;
        else
            kmin = (n == 2) ? 16
                   : (n == 3 && FLINT_NMOD_MAT_MUL_COLS3_MIN_K > 0)
                   ? FLINT_NMOD_MAT_MUL_COLS3_MIN_K : WORD_MAX;

        if (k >= kmin)
            return 0;
    }

    if (NMOD_MAT_NMOD_VEC_MUL_IS_U64(modn))
    {
#if FLINT_BITS == 64
        if (modn <= (UWORD(1) << 61))
            return n >= NMOD_MAT_MUL_ROWS_U64_MIN_COLS || (n >= 4 && k <= 128);
        /* above 2^61 with IFMA, for n >= 64 (Zen 4 and Ice Lake SP, 8
           rows, k, n = 64..8192): from k = 256 on, the classical
           code tied or won (up to 1.3x faster) while B was small, whereas
           the rows path was 1.5 to 14 times faster for k <= 128, and won
           again for large B (from about 2^21 entries, up to 3 times
           faster at k = n = 8192) */
        else if (NMOD_MAT_HAVE_MUL_U52 && n >= 64)
            return k <= 128 || (ulong) k * (ulong) n
                                   >= (ulong) FLINT_NMOD_MAT_MUL_ROWS_STREAM_ENTRIES;
        else
            return n >= NMOD_MAT_MUL_ROWS_U64_MIN_COLS
                && !(m >= 4 && k >= 256 && n < 32 && n % 8 != 0);
#else
        return n >= NMOD_MAT_MUL_ROWS_U64_MIN_COLS;
#endif
    }

#if FLINT_BITS == 64
    /* for small k, the rows path takes its fp50 tier (see
       NMOD_MAT_VECMAT_U32_TO_FP50), which also beats the kernels; at 3
       columns it takes 0.52-0.87 of the time of the few-columns path for
       k <= 6 */
    if (NMOD_MAT_HAVE_VECMAT_U32 && modn <= (UWORD(1) << 32))
        return (n >= 4 && (NMOD_MAT_VECMAT_U32_TO_FP50(k, n)
                           || !(k <= 4 && kernel_shape)))
            || (n == 3 && k <= 6);

    /* for k <= 2, the kernels where nmod_mat_mul reaches them (more than
       NMOD_MAT_MUL_COLS_MAX columns, otherwise the few-columns path comes
       first) and where they are fp50 (above 32 bits) */
    if (NMOD_MAT_HAVE_MUL_U52 && modn <= (UWORD(1) << 52))
    {
        flint_bitcnt_t bits = FLINT_BIT_COUNT(modn);

        /* 8 rows with small k above 2^26 (two IFMA per product): the fp50
           kernel was up to 2.8 times faster for k <= 4 from 12 to 32
           columns on, and for k = 6 to 8 from 64 to 128 columns on
           (Zen 4 and Ice Lake SP, 31 and 50 bits, k, n = 2..512);
           nmod_mat_mul takes it for these shapes, also below 2^32 */
        if (m >= 8 && modn > (UWORD(1) << 26) && modn <= (UWORD(1) << 50)
                && ((k <= 4 && n >= 16) || (k <= 8 && n >= 128)))
            return 0;

        return !(k <= 2 && kernel_shape && n > NMOD_MAT_MUL_COLS_MAX
                 && bits > 32 && bits <= FLINT_NMOD_MAT_MUL_FP50_MAX_BITS);
    }
#endif

    return 1;
}

/*
    Thin products (few columns, small k) for which the blocks of rows are
    used for any number of rows. Time of the blocks over that of the best of
    the few-columns path, the classical code and the kernels, on average for
    33 to 1024 rows:
    - IFMA, n = 2..8, k <= 32, up to 2^26: 0.66 on Zen 4 and 0.69 on Ice Lake
      SP (0.39-1.08);
    - x86 without IFMA, n = 3..7, k <= 8, up to 2^32: 0.73-0.96 (Meteor Lake,
      Cascade Lake, AVX2 code on Zen 4 and Ice Lake SP), although up to 1.8
      for some shapes;
    - x86 without IFMA, above 2^32 and below 2^50, k <= 4, 12, 32 for n = 2,
      3, 4..7: 0.68-0.84 on the same machines (0.40-1.22).
*/
static int
_nmod_mat_mul_rows_thin(slong k, slong n, ulong modn)
{
#if FLINT_BITS == 64
    if (NMOD_MAT_HAVE_MUL_U52)
        return modn <= (UWORD(1) << 26) && n <= 8 && k <= 32;
    if (NMOD_MAT_HAVE_VECMAT_U64 && modn <= (UWORD(1) << 32))
        return n >= 3 && n <= 7 && k <= 8;
    if (NMOD_MAT_HAVE_VECMAT_U64 && modn < (UWORD(1) << 50))
        return n >= 2 && n <= 7 && k <= (n == 2 ? 4 : n == 3 ? 12 : 32);
#endif
    (void) k; (void) n; (void) modn;
    return 0;
}

/*
    Whether nmod_mat_mul takes the few-columns path for B with n columns
    (2 <= n <= NMOD_MAT_MUL_COLS_MAX) when it gets there: on x86 without
    IFMA (2^32 < n < 2^50), 2 columns below k = 64 go to the classical
    code instead, which took 0.59-0.82 of the time of the few-columns path
    at k = 8 and 0.62-1.01 at k = 16 (2 to 8 rows; Meteor Lake, Cascade
    Lake, AVX2 code on Zen 4 and Ice Lake SP), and 0.79-1.12 at k = 32;
    for thin products with more rows it was 1.1-1.3 times faster than
    nmod_mat_mul on average at 50 bits (up to 1.8 times). Below k = 8,
    _nmod_mat_mul_rows_wanted keeps the rows path for up to 8 rows, which
    took 0.57-0.79 of the time of the better of the two at k <= 6 (AVX2
    code; Cascade Lake up to k = 3).

    On NEON up to 2^31, for k <= 4 (Apple M4, 64 to 1024 rows): 2 and 3
    columns go to the classical code, as for up to 2 NMOD_MAT_MUL_ROWS_MAX
    rows (_nmod_mat_mul_neon_route), which took 0.63-0.66 of the time of
    the few-columns path; 4 columns go to nmod_mat_mul_fp50, whose tile has
    4 columns there, which took 0.48 of it (see nmod_mat_mul).
*/
static int
_nmod_mat_mul_cols_wanted(slong k, slong n, ulong modn)
{
#if FLINT_BITS == 64
    if (NMOD_MAT_HAVE_VECMAT_U64 && !NMOD_MAT_HAVE_MUL_U52
            && n == 2 && k < 64 && modn > (UWORD(1) << 32))
        return 0;
    if (NMOD_MAT_HAVE_VECMAT_NEON && n <= 3 && k <= 4
            && modn <= (UWORD(1) << 31))
        return 0;
#endif
    (void) k; (void) n; (void) modn;
    return 1;
}

/*
    Most rows of A (beyond NMOD_MAT_MUL_ROWS_MAX) for which nmod_mat_mul
    uses the rows path by blocks, for an inner dimension k and n columns
    (see FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX and the following limits in
    impl.h), wherever _nmod_mat_mul_rows_wanted takes a block of
    NMOD_MAT_MUL_ROWS_MAX rows of that shape: against the classical code
    (moduli without SIMD kernel) and against the SIMD kernels, which pack
    all of B at each call.
*/
static slong
_nmod_mat_mul_rows_band_max(slong k, slong n, ulong modn)
{
    /* only where a block of NMOD_MAT_MUL_ROWS_MAX rows is wanted (small n
       may rather go to the few-columns path); above 2^61 with IFMA, the
       rows path itself only for k <= 128 or large B when n >= 64 */
    if (!_nmod_mat_mul_rows_wanted(NMOD_MAT_MUL_ROWS_MAX, k, n, modn, 1))
        return 0;

    if (_nmod_mat_mul_rows_thin(k, n, modn)
            || _nmod_mat_mul_rows_long(k, n, modn))
        return WORD_MAX;

#if FLINT_BITS == 64
    /* tiny k, with more columns: against the kernels, 0.58-0.98 of the time
       on average for each number of rows from 9 to 16 (x86 without IFMA) */
    if (NMOD_MAT_HAVE_VECMAT_U32 && modn < (UWORD(1) << 50) && k <= 3 && n >= 8)
        return 2 * NMOD_MAT_MUL_ROWS_MAX;

    if (!NMOD_MAT_MUL_HAVE_SIMD_KERNEL(modn))
    {
        if (modn > (UWORD(1) << 61))
        {
            const ulong kn = (ulong) k * (ulong) n;
            const ulong big = (ulong) FLINT_NMOD_MAT_MUL_ROWS_STREAM_ENTRIES;

            if (NMOD_MAT_HAVE_MUL_U52)
                return (k <= 128 || (kn >= 2 * big && k >= 1024 && n >= 1024))
                       ? FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_U64_HALVES : 0;
            else
                return (k <= 128 || kn >= big)
                       ? FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_U64
                       : FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_U64_HALVES;
        }
        return FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_U64;
    }

    /* large B: the limits that differ by size of B (256-bit vectors) */
    const int large = (ulong) k * (ulong) n
                          >= (ulong) FLINT_NMOD_MAT_MUL_ROWS_STREAM_ENTRIES;

    /* one IFMA per product with IFMA, the fold path without */
    if (NMOD_MAT_HAVE_MUL_U52 ? modn <= (UWORD(1) << 26)
                              : (NMOD_MAT_HAVE_VECMAT_U32
                                 && modn <= (UWORD(1) << 31)))
        return large ? FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_LOW_LARGE
                     : FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_LOW;
    /* NEON fold tier: 7 and 8 rows only for k >= 64 and n <= 32 (see
       _nmod_mat_mul_neon_route), unless the band is off */
    if (NMOD_MAT_HAVE_VECMAT_NEON && modn <= (UWORD(1) << 31)
            && k >= 64 && n <= 32
            && FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX > NMOD_MAT_MUL_ROWS_MAX)
        return FLINT_MAX(FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX,
                         2 * NMOD_MAT_MUL_ROWS_MAX);
    if (NMOD_MAT_HAVE_MUL_U52 || modn <= (UWORD(1) << 31))
        return FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX;
    if (modn <= (UWORD(1) << 32))
        return FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_U32;
    if (modn < (UWORD(1) << 50))
        return large ? FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_FP50_LARGE
                     : FLINT_NMOD_MAT_MUL_ROWS_BAND_MAX_FP50;
    /* 2^50 <= n <= 2^52 without IFMA (the u64 path against the kernels),
       not measured */
    return NMOD_MAT_MUL_ROWS_MAX;
#else
    (void) modn;
    return NMOD_MAT_MUL_ROWS_MAX;
#endif
}

/*
    Outer products (k = 1) for which nmod_mat_mul_fp50 is preferred to one
    _nmod_vec_scalar_mul_nmod per row: B filling exactly the columns of its
    tile, on x86 without IFMA. The latter took 0.8-1.5 times as long with
    n = 8 columns and 64 rows or more (AVX2 code on Zen 4, Ice Lake SP and
    Meteor Lake), and 0.9-1.75 times with n = 16 and 32 (Cascade Lake).
    With any other n, the partial tile makes the fp50 kernel up to 4 times
    slower than it.
*/
static int
_nmod_mat_mul_outer_fp50(slong m, slong n, ulong modn)
{
#if FLINT_BITS == 64
    if (NMOD_MAT_HAVE_VECMAT_U64 && !NMOD_MAT_HAVE_MUL_U52
            && m >= 32 && modn < (UWORD(1) << 50))
        return NMOD_MAT_HAVE_VECMAT_512 ? (n == 16 || n == 32) : (n == 8);
#endif
    (void) m; (void) n; (void) modn;
    return 0;
}

/*
    With an external BLAS, the dimensions from which nmod_mat_mul_blas is
    preferred to the vector code of FLINT with one thread: when one dgemm
    pass suffices, with several passes and a CRT without IFMA (33 to 52
    bits), and above 2^52 (as at the end of nmod_mat_mul).
*/
static int
_nmod_mat_mul_prefers_blas(slong k, slong min_dim, ulong modn)
{
#if FLINT_BITS == 64 && FLINT_USES_BLAS
    if (modn < (UWORD(1) << 32))
        return _blas_1pass_wanted(k, min_dim, modn, 1);
    if (modn <= (UWORD(1) << 52))
        return !NMOD_MAT_HAVE_MUL_U52
            && FLINT_NMOD_MAT_MUL_K52_BLAS_CUTOFF > 0
            && min_dim >= FLINT_NMOD_MAT_MUL_K52_BLAS_CUTOFF;
    return min_dim > 450;
#else
    (void) k; (void) min_dim; (void) modn;
    return 0;
#endif
}

void
nmod_mat_mul(nmod_mat_t C, const nmod_mat_t A, const nmod_mat_t B)
{
    slong m = A->r;
    slong k = A->c;
    slong n = B->c;
    slong min_dim = FLINT_MIN(FLINT_MIN(m, k), n);
    slong cutoff, flint_num_threads;

    FLINT_ASSERT(C->r == A->r);
    FLINT_ASSERT(C->c == B->c);
    FLINT_ASSERT(A->c == B->r);

    /* tiny matrices: before the costs of the dispatch below and of the
       setup of the routines it calls */
    if (m <= NMOD_MAT_MUL_TINY_MAX && k <= NMOD_MAT_MUL_TINY_MAX
            && n <= NMOD_MAT_MUL_TINY_MAX)
    {
        _nmod_mat_mul_tiny_impl(C, A, B, NMOD_MAT_MUL_TINY_MAX);
        return;
    }

    /* a scalar times a row of more than NMOD_MAT_MUL_TINY_MAX entries */
    if (m == 1 && k == 1)
    {
        _nmod_mat_mul_scalar_row(C, A, B);
        return;
    }

    /*
        One row: nmod_mat_nmod_vec_mul, for every modulus and any number of
        threads, before the costs of the dispatch below (about 3 ns of the
        6-8 ns they took on small shapes, Sapphire Rapids). It has its own
        rule for narrow B, and without SIMD path (on NEON above 2^50, or
        without vector code) its fallback reads B by blocks of rows, whereas
        the classical code read it by columns, 2.4 times (D = 256) to 14
        times (D = 4096, 8192) slower than dot products on the transpose for
        1 x D times D x D at 60 bits on Apple M4 (and for k, n <= 512, 1.13
        times the best route on average, where nmod_mat_nmod_vec_mul was
        1.02).
    */
    if (m == 1 && C != A && C != B)
    {
        nmod_mat_nmod_vec_mul(nmod_mat_entry_ptr(C, 0, 0),
                              nmod_mat_entry_ptr(A, 0, 0), k, B);
        return;
    }

    flint_num_threads = _nmod_mat_mul_num_threads(m, k, n, C->mod.n);

    /*
        Outer product: each row of C is a scalar times the row B. The other
        routes below reduce sums of a single product: up to 13 times
        slower for m = 2-64 rows and n = 2-128 columns (Sapphire Rapids,
        with AVX-512 IFMA, AVX-512 and AVX2 code), except for the shapes of
        _nmod_mat_mul_outer_fp50. C cannot be A or B here.
        TODO handle multithreading
    */
    if (k == 1 && m >= 2 && n >= 2 && flint_num_threads == 1)
    {
        if (_nmod_mat_mul_outer_fp50(m, n, C->mod.n)
                && nmod_mat_mul_fp50(C, A, B))
            return;

#if NMOD_MAT_HAVE_MUL_U52
        /* few columns: the tiles took 0.67-0.86 of the time on average at 31
           and 50 bits (Zen 4 and Ice Lake SP, 8 to 1024 rows), but 1.15 to
           1.3 times as long at 20 bits on Zen 4, and lost at 60 bits */
        if (m >= 32 && n <= (C->mod.n % 2 ? 16 : 8)
                && C->mod.n >= (UWORD(1) << 26)
                && C->mod.n < (UWORD(1) << 52)
                && _nmod_mat_mul_tiles(C->entries, C->stride, NULL, 0,
                                       A->entries, A->stride, m, k, B, 0,
                                       _nmod_mat_mul_tiles_kind(k, C->mod.n),
                                       0))
            return;
#endif

        for (slong i = 0; i < m; i++)
            _nmod_vec_scalar_mul_nmod(nmod_mat_entry_ptr(C, i, 0),
                                      nmod_mat_entry_ptr(B, 0, 0), n,
                                      nmod_mat_entry(A, i, 0), C->mod);
        return;
    }

    /* Todo: optimize nmod_mat_mul_blas. For mod.n >= 17, nmod_mat_mul_blas
       should be faster up to dim about 1000-2000 as nmod_mat_mul_u8 does
       the same sgemm but with an extra uint8 roundtrip. Currently
       mul_blas narrowly loses to mul_u8 due to slow modular reductions. */
    if (C->mod.n <= 255 && min_dim >= 8)
    {
        nmod_mat_mul_u8(C, A, B);
        return;
    }

    /*
        B is a single column: use nmod_mat_mul_nmod_vec, also for a few rows
        (with 2 to 6 rows it was 2.0-7.2x faster than the rows path for
        k = 2m..32m at 20 to 50 bits, 1.2-2.6x at 60 bits). The column of B
        is read in place when it is contiguous, and so is the column of C
        written, otherwise through a copy.
        TODO handle multithreading in mul_nmod_vec
    */
    if (n == 1 && m >= 2 && k >= 1 && flint_num_threads == 1)
    {
        const int b_in_place = (k == 1 || B->stride == 1);
        const int c_in_place = C->stride == 1 && C != A && C != B;
        ulong * t = NULL;
        nn_srcptr b;
        nn_ptr c;
        slong i;
        TMP_INIT;

        TMP_START;
        if (!b_in_place || !c_in_place)
            t = TMP_ARRAY_ALLOC((b_in_place ? 0 : k) + (c_in_place ? 0 : m),
                                ulong);

        if (b_in_place)
            b = B->entries;
        else
        {
            for (i = 0; i < k; i++)
                t[i] = nmod_mat_entry(B, i, 0);
            b = t;
        }

        c = c_in_place ? C->entries : t + (b_in_place ? 0 : k);
        nmod_mat_mul_nmod_vec(c, A, b, k);

        if (!c_in_place)
            for (i = 0; i < m; i++)
                nmod_mat_entry(C, i, 0) = c[i];

        TMP_END;
        return;
    }

    /*
        Products by register tiles, which read B in place and reduce each
        entry once: small and medium shapes, for almost every modulus (see
        mul_tiles.c). From dimension 512 on, Strassen on top, whose products
        come back here.
        TODO handle multithreading
    */
    if (flint_num_threads == 1 && C != A && C != B
            && !_nmod_mat_mul_prefers_blas(k, min_dim, C->mod.n))
    {
        const int route = _nmod_mat_mul_tiles_route(m, k, n, C->mod.n, 0);
        const int kind = (route != 0) ? _nmod_mat_mul_tiles_kind(k, C->mod.n) : 0;

        if (kind != 0 && min_dim >= NMOD_MAT_MUL_TILES_STRASSEN_CUTOFF)
        {
            nmod_mat_mul_strassen(C, A, B);
            return;
        }

        if (kind != 0
                && _nmod_mat_mul_tiles(C->entries, C->stride, NULL, 0,
                                       A->entries, A->stride, m, k, B, 0,
                                       kind, route == 2))
            return;
    }

#if NMOD_MAT_MUL_NEON_SECTION
    /*
        A has a few rows, NEON: 2 to 8 rows (up to 4 for 2^31 < N <= 2^32),
        N < 2^50, by _nmod_mat_mul_neon_route: the u32 kernel, the classical
        code, the rows path for up to NMOD_MAT_MUL_ROWS_MAX rows; the
        few-columns path and the blocks of rows beyond come below (the band
        follows the same rule). Before the generic condition below, which
        would send some of these shapes to the kernels (m = 4, n >= 32,
        small k).
    */
    if (m >= 2 && m <= NMOD_MAT_NEON_ROUTE_MAX_ROWS(C->mod.n) && k >= 2
            && flint_num_threads == 1 && C != A && C != B
            && C->mod.n < (UWORD(1) << 50))
    {
        const int route = _nmod_mat_mul_neon_route(m, k, n, C->mod.n);

        if (route == NMOD_MAT_NEON_U32 && nmod_mat_mul_u32(C, A, B))
            return;

        if (route == NMOD_MAT_NEON_CLASSICAL)
        {
            nmod_mat_mul_classical(C, A, B);
            return;
        }

        if (route == NMOD_MAT_NEON_ROWS && m <= NMOD_MAT_MUL_ROWS_MAX)
        {
            ulong * c[NMOD_MAT_MUL_ROWS_MAX];
            const ulong * a[NMOD_MAT_MUL_ROWS_MAX];

            for (slong i = 0; i < m; i++)
            {
                c[i] = nmod_mat_entry_ptr(C, i, 0);
                a[i] = nmod_mat_entry_ptr(A, i, 0);
            }

            if (_nmod_mat_mul_rows_simd(c, a, m, k, B))
                return;
        }
    }
#endif

    /*
        A has a few rows (up to NMOD_MAT_MUL_ROWS_MAX): _nmod_mat_mul_rows_simd
        streams B once for all of them with delayed reductions where it is vectorized
        This avoids calling the kernels which pad these rows to a whole tile
        of MR rows (MR depends on each kernel and on the ISA, but it can be above
        10).

        Where the rows engine only has its floating point tier for moduli
        below 2^32 (no AVX512-IFMA and no x86 integer tier: NEON), the u32
        kernel is faster whenever it takes the shape (Apple M4: 2.0-2.5x
        at 4 rows), see NMOD_MAT_MUL_ROWS_PREFER_KERNEL.

        Where the few-columns path, the kernels or the classical code are
        faster for these shapes, see _nmod_mat_mul_rows_wanted (one row
        went to nmod_mat_nmod_vec_mul above).

        NOTE It is single-threaded: with several threads it is still used
        for the shapes the threaded kernels do not take (below), which
        would otherwise go to nmod_mat_mul_classical_threaded (observed 2-7x
        slower than it on Ice Lake, Meteor Lake, 4 threads), and for the
        moduli without SIMD kernel (above 2^52), for which the classical
        code is serial with so few rows.
        TODO thread it (split the columns of B).
    */
    if (m >= 2 && m <= NMOD_MAT_MUL_ROWS_MAX && k >= 2 && n >= 1
            && ((flint_num_threads == 1
                 && !NMOD_MAT_MUL_ROWS_PREFER_KERNEL(C->mod.n))
                || !(NMOD_MAT_MUL_HAVE_SIMD_KERNEL(C->mod.n)
                     && ((m >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM
                          && n >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM)
                         || (2 * m >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM
                             && n >= 4 * FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM))))
            && C != A && C != B
            && NMOD_MAT_NMOD_VEC_MUL_IS_SIMD(C->mod.n)
            && _nmod_mat_mul_rows_wanted(m, k, n, C->mod.n, flint_num_threads))
    {
        ulong * c[NMOD_MAT_MUL_ROWS_MAX];
        const ulong * a[NMOD_MAT_MUL_ROWS_MAX];

        for (slong i = 0; i < m; i++)
        {
            c[i] = nmod_mat_entry_ptr(C, i, 0);
            a[i] = nmod_mat_entry_ptr(A, i, 0);
        }

        if (_nmod_mat_mul_rows_simd(c, a, m, k, B))
            return;
    }

    /*
        A has more rows than the rows path takes at once, but few enough that
        blocks of at most NMOD_MAT_MUL_ROWS_MAX rows, each streaming B once,
        beat the kernels (which pack all of B at each call) or, without SIMD
        kernel for this modulus, the classical code: see
        _nmod_mat_mul_rows_band_max. The blocks are balanced (9 rows by
        blocks of 8 go as 5 and 4, not 8 and 1).
        TODO thread it, as the rows path.
    */
    if (m > NMOD_MAT_MUL_ROWS_MAX && k >= 2 && n >= 1 && flint_num_threads == 1
            && C != A && C != B && NMOD_MAT_NMOD_VEC_MUL_IS_SIMD(C->mod.n)
            && !NMOD_MAT_MUL_ROWS_PREFER_KERNEL(C->mod.n)
            && m <= _nmod_mat_mul_rows_band_max(k, n, C->mod.n))
    {
        ulong * c[NMOD_MAT_MUL_ROWS_MAX];
        const ulong * a[NMOD_MAT_MUL_ROWS_MAX];
        const slong nb = (m + NMOD_MAT_MUL_ROWS_MAX - 1)
                           / NMOD_MAT_MUL_ROWS_MAX;
        slong b, i, i0, r;

        for (b = 0, i0 = 0; b < nb; b++, i0 += r)
        {
            r = m / nb + (b < m % nb);

            for (i = 0; i < r; i++)
            {
                c[i] = nmod_mat_entry_ptr(C, i0 + i, 0);
                a[i] = nmod_mat_entry_ptr(A, i0 + i, 0);
            }

            /* the same answer for every block (same modulus): only the
               first one can decline */
            if (!_nmod_mat_mul_rows_simd(c, a, r, k, B))
                break;
        }

        if (b == nb)
            return;
    }

    /* NEON up to 2^31, 4 columns and small k (up to 2 NMOD_MAT_MUL_ROWS_MAX
       rows went above): see _nmod_mat_mul_cols_wanted */
    if (NMOD_MAT_HAVE_VECMAT_NEON && n == 4 && k >= 2 && k <= 4
            && C->mod.n <= (UWORD(1) << 31) && flint_num_threads == 1
            && nmod_mat_mul_fp50(C, A, B))
        return;

    /*
        B has a few columns (up to NMOD_MAT_MUL_COLS_MAX):
        _nmod_mat_mul_cols_simd multiplies each row of A with all of them at
        once, as dot products sharing the loads of the row, on the transposed
        columns. This avoids calling the kernels which would pad them to
        NR = 8-24 columns; this also avoids reading B column by column as in
        the classical code.
    */
    if (n >= 2 && n <= NMOD_MAT_MUL_COLS_MAX && k >= 1
            && flint_num_threads == 1 && C != A && C != B
            && NMOD_MAT_MUL_COLS_IS_SIMD(C->mod.n)
            && _nmod_mat_mul_cols_wanted(k, n, C->mod.n))
    {
        if (_nmod_mat_mul_cols_simd(C, A, B))
            return;
    }

    /*
        Moduli up to 2^52: SIMD kernels with delayed reduction,
        nmod_mat_mul_u32 (any 64-bit target, moduli below 2^32),
        nmod_mat_mul_u52 (AVX512-IFMA, moduli up to 2^52) and, without
        IFMA, nmod_mat_mul_k52 (two-limb integer Karatsuba, moduli up to
        2^52) or nmod_mat_mul_fp50 (all in double precision with the
        mulmod of fft_small, moduli below 2^50). The parameters come from
        flint-mparam.h and were measured with
        src/nmod_mat/profile/p-mul_tune.c; the picture on the machines
        measured so far (Cascade/Ice/Meteor Lake, Zen 4, Apple M4) is:

        - Where nmod_mat_mul_blas needs several dgemm passes and a CRT
          (k*(n/2)^2 >= 2^53, always the case from 25 bits on), the SIMD
          kernels are 2-5x faster than any other method from dimension 8.
        - Where one dgemm pass suffices (up to about 23 bits), u32 wins
          below a dimension of about 100-250 (mul_blas pays O(n^2)
          conversions and thread hand-offs around its gemm) and is
          0.7-1.1x of mul_blas above. The single-IFMA mode of u52 (moduli
          up to 2^26) is 1.1-1.35x faster than u32 and than FLINT's own gemm,
          but an external BLAS can overtake it at large dimensions. Hence
          BLAS_1PASS_CUTOFF(_MT), consulted for u32 always and for u52 only
          with an external BLAS.
        - u52 removes the 31-32 bit cliff of u32 (whose in-kernel folds
          then come every 1-2 products) and extends the single pass to
          52 bits, where the alternative is 4-5 dgemm passes. Its two-IFMA
          mode is slower than u32 between 27 and 30-31 bits (1.5-1.65x on
          Zen 4, up to 1.1x on Ice Lake), hence U52_MIN_BITS.
        - Thin shapes: what the kernels pay for is the padding of the
          last tile of C, of MR rows (4-14) and NR columns (8-24), and
          the packing of A and B, whereas the inner dimension k has no
          such cost. So the kernels are used for any k >= 1 as soon as
          n >= SIMD_MIN_DIM, and m >= SIMD_MIN_DIM or m >= SIMD_MIN_DIM/2
          with n >= 4*SIMD_MIN_DIM (1.1-10x faster than the classical
          code on these shapes on AVX-512, for instance 1000 x 4 times
          4 x 1000 or 4 x 1000 times 1000 x 1000). Below that, notably
          for n < 8 where the padding to NR columns wastes most of the
          tile, the classical code wins.
        - Small inner dimension k on IFMA machines: the per-entry
          reduction of u52 (Barrett through doubles and a Shoup step)
          weighs more than its products, so up to k = 8 u32 (<= 32
          bits) and fp50 (33-50 bits) are 1.15-2.3x faster on Ice Lake
          (1000 x k x 1000); u52 wins from k = 16 on. Hence the
          parameter FLINT_NMOD_MAT_MUL_U52_MIN_K of flint-mparam.h
          TODO measured on one machine so far, could be useful to
          analyze it more thoroughly
        - Tiny inner dimension, moduli up to 2^32: fp50 is 1.1-2x faster
          than u32 at k = 1..3 on AVX2; with AVX-512 and on NEON the range
          depends on the machine (FLINT_NMOD_MAT_MUL_FP50_U32_MIN_K / _MAX_K,
          see impl.h).
        - Single-threaded, Strassen on top (its recursive calls come back
          here) pays from SIMD_STRASSEN_CUTOFF on (e.g. 320-512 on Zen 4).
          TODO with 4 threads it did not pay up to 4096 (which is not that
          large) on several machine, so it is not used with several threads,
          but of course one may handle multi-threading differently within
          Strassen: this requires investigation.
        - Without IFMA, k52 and fp50 are the single-pass options from 33
          bits on, and which of the two wins is a property of the
          instruction set rather than of the modulus (FP50_MAX_BITS).
          On x86 fp50 wins everywhere measured (1.0-2.1x on Cascade Lake
          and Meteor Lake): it keeps one accumulator per tile cell where
          k52 needs three, hence a tile 2.7x wider and fewer operand
          loads per product. On NEON the single-instruction widening
          multiply-add (smlal) reverses this and k52 wins from dimension
          48 on (1.4x on Apple M4). Above 2^50, where fp50 stops, k52 is
          the only single-pass option.
        - These two are 1.4-3.4x faster than blas + CRT up to a
          dimension that grows with the modulus size, and lose beyond it
          (K52_BLAS_CUTOFF, only with an external BLAS): on Apple M4
          that dimension is 320-448 with Accelerate, whose dgemm is far
          out of reach of a NEON kernel; on the x86 machines measured it
          is 768 and beyond, or never. With FLINT's own gemm, blas + CRT
          was 1.3-1.8x slower than k52 on Apple M4 at every dimension.
    */
#if FLINT_BITS == 64
    if (C->mod.n <= (UWORD(1) << 52) && k >= 1
            && n >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM
            && (m >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM
                || (2 * m >= FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM
                    && n >= 4 * FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM)))
    {
        flint_bitcnt_t bits = FLINT_BIT_COUNT(C->mod.n);
        int (* simd_mul)(nmod_mat_t, const nmod_mat_t, const nmod_mat_t);
        int blas_1pass = 0;

        simd_mul = NULL;

        if (bits <= 32)
            blas_1pass = _blas_1pass_wanted(k, min_dim, C->mod.n,
                                            flint_num_threads);

        if (NMOD_MAT_HAVE_MUL_U52
                && (bits >= FLINT_NMOD_MAT_MUL_U52_MIN_BITS
                    || bits <= FLINT_NMOD_MAT_MUL_U52_LO_MAX_BITS)
                && (k >= FLINT_NMOD_MAT_MUL_U52_MIN_K
                    || bits > FLINT_NMOD_MAT_MUL_FP50_MAX_BITS
                    || (bits > 32 && !NMOD_MAT_HAVE_FPV)))
        {
            /* FLINT's own gemm was never measured faster than u52 */
#if FLINT_USES_BLAS
            if (!blas_1pass)
#endif
                simd_mul = nmod_mat_mul_u52;
        }
        else if (bits <= 32)
        {
            /* tiny inner dimension; with IFMA also up to NMOD_MAT_MUL_ROWS_MAX
               rows with k <= 8, the shapes _nmod_mat_mul_rows_wanted sends
               here (fp50 / u32 = 0.57-0.67 on average at 8 rows, n >= 16,
               20 and 31 bits, Zen 4 and Ice Lake SP; at 12 and 24 rows fp50
               lost, 1.3-1.8x, on Sapphire Rapids) */
            if (NMOD_MAT_HAVE_FPV
                    && ((k >= FLINT_NMOD_MAT_MUL_FP50_U32_MIN_K
                         && k <= FLINT_NMOD_MAT_MUL_FP50_U32_MAX_K)
                        || (NMOD_MAT_HAVE_MUL_U52
                            && m <= NMOD_MAT_MUL_ROWS_MAX && k <= 8)))
                simd_mul = nmod_mat_mul_fp50;
            else if (!blas_1pass)
                simd_mul = nmod_mat_mul_u32;
        }
        else if (NMOD_MAT_HAVE_MUL_U52 && NMOD_MAT_HAVE_FPV
                 && bits <= FLINT_NMOD_MAT_MUL_FP50_MAX_BITS)
        {
            /* small inner dimension on an IFMA machine, 33-50 bits */
            simd_mul = nmod_mat_mul_fp50;
        }
        else if (NMOD_MAT_HAVE_FPV
                 && FLINT_NMOD_MAT_MUL_K52_MIN_BITS > 0
                 && bits >= FLINT_NMOD_MAT_MUL_K52_MIN_BITS
#if FLINT_USES_BLAS
                 /* FLINT's own gemm never beats k52 / fp50 with its CRT
                    (1.3-1.8x slower on Apple M4 at 512-2048) */
                 && (FLINT_NMOD_MAT_MUL_K52_BLAS_CUTOFF <= 0
                     || min_dim < FLINT_NMOD_MAT_MUL_K52_BLAS_CUTOFF)
#endif
                )
        {
            /*
                33 to 52 bits without IFMA, where the alternative is
                4-5 dgemm passes and a CRT: the floating point kernel
                where the parameters prefer it (it stops below 2^50),
                the integer two-limb one otherwise. Past
                K52_BLAS_CUTOFF the multimodular route wins after all
                and this falls through to the dispatch below.
            */
            if (bits <= FLINT_NMOD_MAT_MUL_FP50_MAX_BITS)
                simd_mul = nmod_mat_mul_fp50;
            else
                simd_mul = nmod_mat_mul_k52;
        }

        if (simd_mul != NULL)
        {
            /* the cutoff must exceed 4: _nmod_mat_mul_strassen_rec sends
               dimensions <= 4 back to nmod_mat_mul (0: never) */
            if (flint_num_threads == 1
                    && FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF > 4
                    && min_dim >= FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF)
            {
                if (C == A || C == B)
                {
                    nmod_mat_t T;
                    nmod_mat_init(T, m, n, A->mod.n);
                    nmod_mat_mul_strassen(T, A, B);
                    nmod_mat_swap_entrywise(C, T);
                    nmod_mat_clear(T);
                }
                else
                    nmod_mat_mul_strassen(C, A, B);
                return;
            }

            if (simd_mul(C, A, B))
                return;
        }
    }
#endif

    /*
        tuning is based on several assumptions:
        (1) the gemm used by nmod_mat_mul_blas is at least as parallel
            as the rest of FLINT (it uses FLINT's thread pool, or an
            external BLAS with at least flint_num_threads threads).
        (2) nmod_mat_mul_blas (with crt) only beats
            nmod_mat_mul_classical on square multiplications
            of large enough dimension
        (3) if nmod_mat_mul_blas beats nmod_mat_mul_classical on
            square multiplications of size d, then it beats it on
            rectangular multiplications as long as all dimensions are >= d
    */
    if (FLINT_BITS == 64 && min_dim > 100)
    {
        flint_bitcnt_t bits = FLINT_BIT_COUNT(A->mod.n);

        if (FLINT_BIT_COUNT(k) + 2*bits < 53 + 5)
        {
            /* mul_blas definitely avoids the slow crt */
            cutoff = 100;
        }
        else if (flint_num_threads > 1)
        {
            /* mul_blas with crt is competing against mul_classical_threaded */
            bits = FLINT_MAX(bits, 32);
            cutoff = 100 + 5*flint_num_threads*bits/2;
        }
        else
        {
            /* mul_blas with crt is competing against mul_strassen */
            cutoff = 450;
        }

        if (min_dim > cutoff && nmod_mat_mul_blas(C, A, B))
            return;
    }

    if (C == A || C == B)
    {
        nmod_mat_t T;
        nmod_mat_init(T, m, n, A->mod.n);
        nmod_mat_mul(T, A, B);
        nmod_mat_swap_entrywise(C, T);
        nmod_mat_clear(T);
        return;
    }

    if (FLINT_BITS == 64 && C->mod.n < 2048)
        cutoff = 400;
    else
        cutoff = 200;

    if (flint_num_threads > 1)
        nmod_mat_mul_classical_threaded(C, A, B);
    else if (min_dim < cutoff)
        nmod_mat_mul_classical(C, A, B);
    else
        nmod_mat_mul_strassen(C, A, B);
}
