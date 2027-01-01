/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Triangular solves T X = B and X T = B over Z/nZ by register tiles, with the
    arithmetic of the products of mul_tiles.c: no packing, and one reduction
    per entry of X, in vector registers.

    For T lower triangular, the rows of X are found by tiles of a few rows.
    For a tile made of the rows I, after the rows J, the sums

        sum_{j in J} (-R T_ij / T_ii) x_j,    i in I

    are accumulated without reduction for several vectors of columns, the rows
    x_j being read in place in X. Then, for each i in I in turn, the products
    for the previous rows j in I are added, and so is (R / T_ii) b_i; the
    reduction, which divides by R modulo n, gives x_i. If T is unit triangular,
    the multipliers are -R T_ij, and b_i is added after the reduction.

    Thus the preparation of T takes one product per entry, whatever the size of
    a tile (and one inversion): it pays from a few right-hand sides on. The
    number of products is r^2 / 2 per right-hand side.

    T upper triangular: the same from the last row to the first one. X T = B:
    this is T^t X^t = B^t; T is transposed by its preparation, and B, X by
    blocks of SOLVE_TRI_COLS rows.

    The kinds of arithmetic are those of mul_tiles.c, and two others: F2 for
    n = 2 (1.2 to 1.5 times faster than U32), and S32 for 31 and 32 bits without
    AVX512-IFMA. The latter was 1.1 (AVX-512) and 1.2 (AVX2) times faster than
    FP at 32 bits, and 1.1 to 1.2 times faster than U32 at 31 bits for r >= 32.
*/

#include "thread_support.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

#if NMOD_MAT_HAVE_TILES

#include "nmod_mat/tiles_vec.h"

/* most columns in a block, a multiple of VMU_VL */
#define SOLVE_TRI_COLS 48
/* rows of the tile that starts at row p: the first tile takes what does not
   fill one */
#define SOLVE_TRI_TILE_ROWS(p, r, R) \
    ((p) != 0 || (r) % (R) == 0 ? (R) : (r) % (R))
/* products per thread below which the split does not pay for the hand-offs to
   the thread pool, for n < 2^52; an eighth of it above */
#define SOLVE_TRI_MT_MIN_WORK 500000.0

typedef struct
{
    tiles_ctx_struct K;
    ulong R;            /* the constant that multiplies T (FP: 1) */
    slong tail;         /* most products between the last fold of the sums over
                           the solved rows and those of the tile */
    int tight;          /* S32 only: fewer than SOLVE_TRI_R products between
                           folds, fold every two products within the tile */
    nmod_t mod;
}
solve_tri_ctx_struct;

typedef struct
{
    slong r;
    int upper, unit;
    const ulong * at;   /* prepared T: (p + e) e entries for each tile */
    const ulong * g;    /* R / T_ii in the order of the solve (not if unit) */
    const ulong * aux;  /* two words per row, from which the sums start (only
                           read for FP and S32) */
    solve_tri_ctx_struct C;
}
solve_tri_mat_struct;

/* the kinds of arithmetic, see solve_tri_tiles_templ.h ***********************/

/* below 2^63 */
#define solve_tri_add_csub(x, y, n) vmu_csub(vmu_add(x, y), n)

#define solve_tri_u32_W 1
typedef vmu_op solve_tri_u32_x, solve_tri_u32_a;
#define solve_tri_u32_getx(y, C) vmu_narrow(y)
#define solve_tri_u32_geta(p) vmu_op_load1(p)
#define solve_tri_u32_init(s, u, C) ((void) (u), (s)[0] = vmu_zero())
#define solve_tri_u32_mla(s, x, a) (s)[0] = vmu_mla((s)[0], x, a)
#define solve_tri_u32_add solve_tri_add_csub

FLINT_FORCE_INLINE void
solve_tri_u32_fold(vmu_t * s, const solve_tri_ctx_struct * C)
{
    int i;
    for (i = 0; i < C->K.nf; i++)
        s[0] = vmu_min32(s[0], vmu_sub32(s[0], C->K.fs[i]));
}

FLINT_FORCE_INLINE vmu_t
solve_tri_u32_red(vmu_t * s, const solve_tri_ctx_struct * C, int even)
{
    solve_tri_u32_fold(s, C);
    return tiles_u32_red(s[0], &C->K, even);
}

/* n = 2: products by and, sums by exclusive or, no reduction */
#define solve_tri_f2_W 1
typedef vmu_t solve_tri_f2_x, solve_tri_f2_a;
#if VMU_VL == 8
# define solve_tri_f2_xor(s, x, a) _mm512_ternarylogic_epi64(s, x, a, 0x78)
#elif VMU_VL == 4
# define solve_tri_f2_xor(s, x, a) _mm256_xor_si256(s, _mm256_and_si256(x, a))
#else
# define solve_tri_f2_xor(s, x, a) veorq_u64(s, vandq_u64(x, a))
#endif
#define solve_tri_f2_getx(y, C) (y)
#define solve_tri_f2_geta(p) vmu_set1(*(p))
#define solve_tri_f2_init(s, u, C) ((void) (u), (s)[0] = vmu_zero())
#define solve_tri_f2_mla(s, x, a) (s)[0] = solve_tri_f2_xor((s)[0], x, a)
#define solve_tri_f2_fold(s, C) do { } while (0)
#define solve_tri_f2_red(s, C, even) ((void) (even), (s)[0])
#define solve_tri_f2_add(x, y, n) solve_tri_f2_xor(x, y, y)

#if NMOD_MAT_HAVE_MUL_U52

#define solve_tri_lo26_W 1
typedef vmu_op solve_tri_lo26_x, solve_tri_lo26_a;
#define solve_tri_lo26_getx solve_tri_u32_getx
#define solve_tri_lo26_geta solve_tri_u32_geta
#define solve_tri_lo26_init solve_tri_u32_init
#define solve_tri_lo26_mla(s, x, a) (s)[0] = IFMA_LO((s)[0], x, a)
#define solve_tri_lo26_fold solve_tri_u32_fold
#define solve_tri_lo26_red solve_tri_u32_red
#define solve_tri_lo26_add solve_tri_add_csub

#define solve_tri_u52_W 2
typedef vmu_t solve_tri_u52_x, solve_tri_u52_a;
#define solve_tri_u52_getx(y, C) (y)
#define solve_tri_u52_geta(p) vmu_set1(*(p))
#define solve_tri_u52_init(s, u, C) ((void) (u), (s)[0] = (s)[1] = vmu_zero())
#define solve_tri_u52_mla(s, x, a) \
    ((s)[0] = IFMA_LO((s)[0], x, a), (s)[1] = IFMA_HI((s)[1], x, a))
#define solve_tri_u52_fold(s, C) do { } while (0)
#define solve_tri_u52_add solve_tri_add_csub

FLINT_FORCE_INLINE vmu_t
solve_tri_u52_red(vmu_t * s, const solve_tri_ctx_struct * C, int even)
{
    vmu_t x = tiles_u52_red(s[0], s[1], &C->K);
    int i;
    for (i = 0; i < C->K.nc; i++)
        x = vmu_csub(x, C->K.cs[i]);
    return even ? tiles_u52_even(x, s[0], &C->K) : x;
}

#define solve_tri_i64_W 3
typedef struct { vmu_t x0, x1; } solve_tri_i64_x, solve_tri_i64_a;
#define solve_tri_i64_getx(y, C) (solve_tri_i64_x) {y, vmu_srli(y, 52)}
#define solve_tri_i64_geta(p) \
    (solve_tri_i64_a) {vmu_set1((p)[0]), vmu_set1((p)[1])}
#define solve_tri_i64_init(s, u, C) \
    ((void) (u), (s)[0] = (s)[1] = (s)[2] = vmu_zero())
#define solve_tri_i64_mla(s, x, a) \
    tiles_i64_mla((s), (s) + 1, (s) + 2, (x).x0, (x).x1, (a).x0, (a).x1)
#define solve_tri_i64_fold(s, C) do { } while (0)
#define solve_tri_i64_red(s, C, even) \
    ((void) (even), tiles_i64_red((s)[0], (s)[1], (s)[2], &(C)->K))
#define solve_tri_i64_add tiles_addmod

#else

#define solve_tri_s32_W 2
typedef vmu_t solve_tri_s32_x, solve_tri_s32_a;
#define solve_tri_s32_getx(y, C) vmu_sub(y, (C)->K.h)
#define solve_tri_s32_geta(p) vmu_set1(*(p))
#define solve_tri_s32_init(s, u, C) \
    ((s)[0] = vmu_set1((u)[0]), (s)[1] = vmu_set1((u)[1]))
#define solve_tri_s32_mla(s, x, a) (s)[0] = tiles_s32_mla((s)[0], x, a)
#define solve_tri_s32_fold(s, C) tiles_s32_fold((s), (s) + 1)
#define solve_tri_s32_red(s, C, even) \
    tiles_s32_red((s)[0], (s)[1], &(C)->K, even)
#define solve_tri_s32_add solve_tri_add_csub

/* the two sums of doubles are kept as integer vectors */
#define solve_tri_fp_W 2
typedef fpv solve_tri_fp_x, solve_tri_fp_a;
#define solve_tri_fp_getx(y, C) tiles_fp_shift(y, &(C)->K)
#define solve_tri_fp_geta(p) fpv_set1(*(const double *) (p))
#define solve_tri_fp_init(s, u, C) \
    ((s)[0] = TILES_TO_VMU((C)->K.fc0), \
     (s)[1] = TILES_TO_VMU(fpv_set1(*(const double *) (u))))
#define solve_tri_fp_add solve_tri_add_csub

FLINT_FORCE_INLINE void
solve_tri_fp_mla(vmu_t * s, fpv x, fpv a)
{
    fpv S = TILES_TO_FPV(s[0]), L = TILES_TO_FPV(s[1]);
    tiles_fp_mla(&S, &L, a, x);
    s[0] = TILES_TO_VMU(S);
    s[1] = TILES_TO_VMU(L);
}

FLINT_FORCE_INLINE void
solve_tri_fp_fold(vmu_t * s, const solve_tri_ctx_struct * C)
{
    fpv S = TILES_TO_FPV(s[0]), L = TILES_TO_FPV(s[1]);
    tiles_fp_fold(&S, &L, &C->K);
    s[0] = TILES_TO_VMU(S);
    s[1] = TILES_TO_VMU(L);
}

FLINT_FORCE_INLINE vmu_t
solve_tri_fp_red(vmu_t * s, const solve_tri_ctx_struct * C,
                 int FLINT_UNUSED(even))
{
    solve_tri_fp_fold(s, C);
    return tiles_fp_red(TILES_TO_FPV(s[1]), &C->K);
}

#define solve_tri_d2_W 4
typedef struct { vmu_op x0, x1; } solve_tri_d2_x, solve_tri_d2_a;
#define solve_tri_d2_getx(y, C) \
    (solve_tri_d2_x) {vmu_narrow(vmu_and(y, (C)->K.mask)), \
                      vmu_narrow(vmu_srlv(y, (C)->K.s))}
#define solve_tri_d2_geta(p) \
    (solve_tri_d2_a) {vmu_op_load1(p), vmu_op_load1((p) + 1)}
#define solve_tri_d2_init(s, u, C) \
    ((void) (u), (s)[0] = (s)[1] = (s)[2] = (s)[3] = vmu_zero())
#define solve_tri_d2_fold(s, C) \
    tiles_d2_carry((s), (s) + 1, (s) + 2, (s) + 3, &(C)->K)
#define solve_tri_d2_add solve_tri_add_csub

FLINT_FORCE_INLINE void
solve_tri_d2_mla(vmu_t * s, solve_tri_d2_x x, solve_tri_d2_a a)
{
    s[0] = vmu_mla(s[0], x.x0, a.x0);
    s[1] = vmu_mla(vmu_mla(s[1], x.x0, a.x1), x.x1, a.x0);
    s[2] = vmu_mla(s[2], x.x1, a.x1);
}

FLINT_FORCE_INLINE vmu_t
solve_tri_d2_red(vmu_t * s, const solve_tri_ctx_struct * C,
                 int FLINT_UNUSED(even))
{
    const tiles_ctx_struct * K = &C->K;
    vmu_t x = tiles_d2_red(s[0], s[1], s[2], s[3], K);
    int i;
    for (i = 0; i < K->nc; i++)
        x = vmu_csub(x, K->cs[i]);
    if (K->e)
        x = tiles_d2_even(x, vmu_add(s[0], vmu_sllv(s[1], K->s)), K);
    return x;
}

#define solve_tri_d3_W 6
typedef struct { vmu_op x0, x1; } solve_tri_d3_x;
typedef tiles_d3_a solve_tri_d3_a;
#define solve_tri_d3_getx(y, C) \
    (solve_tri_d3_x) {vmu_narrow(y), vmu_narrow_hi(y)}
#define solve_tri_d3_geta(p) TILES_D3_A(p)
#define solve_tri_d3_init(s, u, C) \
    ((void) (u), \
     (s)[0] = (s)[1] = (s)[2] = (s)[3] = (s)[4] = (s)[5] = vmu_zero())
#define solve_tri_d3_mla(s, x, a) \
    TILES_D3_MLA((s), ((s) + 3), (x).x0, (x).x1, a)
#define solve_tri_d3_fold(s, C) do { } while (0)
#define solve_tri_d3_red(s, C, even) \
    ((void) (even), tiles_d3_red((s), (s) + 3, &(C)->K))
#define solve_tri_d3_add tiles_addmod

#endif

/* the kernels ****************************************************************/

/* rows of a tile and vectors of columns in registers, for each kind; those
   next to them were at most 4% faster on the processors listed below */
#if VMU_VL == 8
# define SOLVE_TRI_R_ONE 4
# define SOLVE_TRI_V_ONE 6
# define SOLVE_TRI_R_U52 4
# define SOLVE_TRI_V_U52 3
# define SOLVE_TRI_R_I64 3
# define SOLVE_TRI_V_I64 2
# define SOLVE_TRI_R_S32 4
# define SOLVE_TRI_V_S32 2
# define SOLVE_TRI_R_FP 4
# define SOLVE_TRI_V_FP 2
# define SOLVE_TRI_R_D2 3
# define SOLVE_TRI_V_D2 2
# define SOLVE_TRI_R_D3 3
# define SOLVE_TRI_V_D3 1
#elif VMU_VL == 4
# define SOLVE_TRI_R_ONE 3
# define SOLVE_TRI_V_ONE 3
# define SOLVE_TRI_R_S32 4
# define SOLVE_TRI_V_S32 1
# define SOLVE_TRI_R_FP 3
# define SOLVE_TRI_V_FP 1
# define SOLVE_TRI_R_D2 3
# define SOLVE_TRI_V_D2 1
# define SOLVE_TRI_R_D3 2
# define SOLVE_TRI_V_D3 1
#else
# define SOLVE_TRI_R_ONE 4
# define SOLVE_TRI_V_ONE 5
# define SOLVE_TRI_R_S32 3
# define SOLVE_TRI_V_S32 4
# define SOLVE_TRI_R_FP 4
# define SOLVE_TRI_V_FP 2
# define SOLVE_TRI_R_D2 3
# define SOLVE_TRI_V_D2 2
# define SOLVE_TRI_R_D3 4
# define SOLVE_TRI_V_D3 1
#endif

#define SOLVE_TRI_KIND f2
#define SOLVE_TRI_WD 1
#define SOLVE_TRI_R SOLVE_TRI_R_ONE
#define SOLVE_TRI_V SOLVE_TRI_V_ONE
#define SOLVE_TRI_TIGHT 0
#define SOLVE_TRI_EVEN 0
#include "nmod_mat/solve_tri_tiles_templ.h"

#define SOLVE_TRI_KIND u32
#define SOLVE_TRI_WD 1
#define SOLVE_TRI_R SOLVE_TRI_R_ONE
#define SOLVE_TRI_V SOLVE_TRI_V_ONE
#define SOLVE_TRI_TIGHT 0
#define SOLVE_TRI_EVEN 1
#include "nmod_mat/solve_tri_tiles_templ.h"

#if NMOD_MAT_HAVE_MUL_U52

#define SOLVE_TRI_KIND lo26
#define SOLVE_TRI_WD 1
#define SOLVE_TRI_R SOLVE_TRI_R_ONE
#define SOLVE_TRI_V SOLVE_TRI_V_ONE
#define SOLVE_TRI_TIGHT 0
#define SOLVE_TRI_EVEN 1
#include "nmod_mat/solve_tri_tiles_templ.h"

#define SOLVE_TRI_KIND u52
#define SOLVE_TRI_WD 1
#define SOLVE_TRI_R SOLVE_TRI_R_U52
#define SOLVE_TRI_V SOLVE_TRI_V_U52
#define SOLVE_TRI_TIGHT 0
#define SOLVE_TRI_EVEN 1
#include "nmod_mat/solve_tri_tiles_templ.h"

#define SOLVE_TRI_KIND i64
#define SOLVE_TRI_WD 2
#define SOLVE_TRI_R SOLVE_TRI_R_I64
#define SOLVE_TRI_V SOLVE_TRI_V_I64
#define SOLVE_TRI_TIGHT 0
#define SOLVE_TRI_EVEN 0
#include "nmod_mat/solve_tri_tiles_templ.h"

#else

#define SOLVE_TRI_KIND s32
#define SOLVE_TRI_WD 1
#define SOLVE_TRI_R SOLVE_TRI_R_S32
#define SOLVE_TRI_V SOLVE_TRI_V_S32
#define SOLVE_TRI_TIGHT 1
#define SOLVE_TRI_EVEN 1
#include "nmod_mat/solve_tri_tiles_templ.h"

#define SOLVE_TRI_KIND fp
#define SOLVE_TRI_WD 1
#define SOLVE_TRI_R SOLVE_TRI_R_FP
#define SOLVE_TRI_V SOLVE_TRI_V_FP
#define SOLVE_TRI_TIGHT 0
#define SOLVE_TRI_EVEN 0
#include "nmod_mat/solve_tri_tiles_templ.h"

#define SOLVE_TRI_KIND d2
#define SOLVE_TRI_WD 2
#define SOLVE_TRI_R SOLVE_TRI_R_D2
#define SOLVE_TRI_V SOLVE_TRI_V_D2
#define SOLVE_TRI_TIGHT 0
#define SOLVE_TRI_EVEN 0
#include "nmod_mat/solve_tri_tiles_templ.h"

#define SOLVE_TRI_KIND d3
#define SOLVE_TRI_WD TILES_D3_WORDS
#define SOLVE_TRI_R SOLVE_TRI_R_D3
#define SOLVE_TRI_V SOLVE_TRI_V_D3
#define SOLVE_TRI_TIGHT 0
#define SOLVE_TRI_EVEN 0
#include "nmod_mat/solve_tri_tiles_templ.h"

#endif

typedef void (* solve_tri_block_f)(ulong *, slong, const ulong *, slong, slong,
                                   const solve_tri_mat_struct *);

/* the kernel and the rows of a tile for a kind */
static solve_tri_block_f
solve_tri_kernel(int * R, int kind)
{
    switch (kind)
    {
        case NMOD_MAT_TILES_F2:
            *R = SOLVE_TRI_R_ONE;
            return solve_tri_f2_block;
        case NMOD_MAT_TILES_U32:
            *R = SOLVE_TRI_R_ONE;
            return solve_tri_u32_block;
#if NMOD_MAT_HAVE_MUL_U52
        case NMOD_MAT_TILES_LO26:
            *R = SOLVE_TRI_R_ONE;
            return solve_tri_lo26_block;
        case NMOD_MAT_TILES_U52:
            *R = SOLVE_TRI_R_U52;
            return solve_tri_u52_block;
        case NMOD_MAT_TILES_I64:
            *R = SOLVE_TRI_R_I64;
            return solve_tri_i64_block;
#else
        case NMOD_MAT_TILES_S32:
            *R = SOLVE_TRI_R_S32;
            return solve_tri_s32_block;
        case NMOD_MAT_TILES_FP:
            *R = SOLVE_TRI_R_FP;
            return solve_tri_fp_block;
        case NMOD_MAT_TILES_D2:
            *R = SOLVE_TRI_R_D2;
            return solve_tri_d2_block;
        case NMOD_MAT_TILES_D3:
            *R = SOLVE_TRI_R_D3;
            return solve_tri_d3_block;
#endif
        default: *R = 0; return NULL;
    }
}

/* the preparation of T *******************************************************/

/*
    Sums of at most k <= 256 products. After the last fold, there are at most
    C->tail products for the solved rows, then at most R for a tile of R rows
    (those by b and by the previous rows of the tile). If F < R, the sums over
    the solved rows are folded after every F products and at the end, and again
    before the products by the rows 1, 3, ... of the tile: this requires
    F >= 2, and that the product by b comes first.
*/
static void
solve_tri_ctx_init(solve_tri_ctx_struct * C, slong k, int R, int kind,
                   nmod_t mod)
{
    FLINT_ASSERT(k <= 256);

    C->mod = mod;
    if (kind == NMOD_MAT_TILES_F2)
    {
        C->K.kind = kind;
        C->K.F = k;
        C->R = 1;
        C->tail = WORD_MAX;
        C->tight = 0;
        return;
    }

    C->R = _nmod_mat_tiles_ctx_init(&C->K, k, kind, mod);
    if (kind == NMOD_MAT_TILES_FP)
        C->R = 1;

    C->tight = (C->K.F < k && C->K.F < R);
    FLINT_ASSERT(!C->tight || (kind == NMOD_MAT_TILES_S32 && C->K.F >= 2));
    C->tail = (C->K.F >= k) ? WORD_MAX : C->tight ? 0 : C->K.F - R;
}

/* the start of the sums of the row t of a tile after p solved rows (S32: the
   number of folds matters), from the sum u of its prepared entries modulo n */
static void
solve_tri_aux(ulong * aux, ulong u, slong p, int t,
              const solve_tri_ctx_struct * C)
{
    const ulong h = C->mod.n / 2;

    NMOD_RED(u, u, C->mod);
    u = nmod_mul(u, h, C->mod);

    if (C->K.kind == NMOD_MAT_TILES_FP)
    {
        *(double *) aux = (double) (slong)
                            (u - (C->mod.n & FLINT_SIGN_EXT(h - u)));
    }
    else
    {
        slong folds = C->tight ? t / 2 : 0;
        for ( ; p > C->tail; p -= FLINT_MIN(p, C->K.F))
            folds++;
        aux[0] = (UWORD(1) << 63) + u;
        aux[1] = C->K.hh - ((ulong) folds << 31);
    }
}

/* the prepared entries of the N first ones at at, whose values are at t (t = at
   for one word per entry) */
static void
solve_tri_words(ulong * at, const ulong * t, slong N,
                const solve_tri_ctx_struct * C)
{
    const ulong n = C->mod.n, h = n / 2;
    const int kind = C->K.kind;
    slong i;

    if (kind == NMOD_MAT_TILES_S32)
        for (i = 0; i < N; i++)
            at[i] = t[i] - (n & FLINT_SIGN_EXT(h - t[i]));
    else if (kind == NMOD_MAT_TILES_FP)
        for (i = 0; i < N; i++)
            ((double *) at)[i] = (double) (slong)
                                    (t[i] - (n & FLINT_SIGN_EXT(h - t[i])));
    else
        tiles_split(at, t, N, kind, n);
}

/*
    The values of the prepared entries. A tile of e rows after p solved ones has
    e rows of p + e entries, in the natural order of the entries in the rows of
    T (or of T^t), those of T that are not used being replaced by zeros.
    Then, if not unit, there are the r multipliers of the rows of B. If aux is
    not NULL, it gets the start of the sums.
*/
static void
solve_tri_prepare(ulong * a, ulong * aux, const nmod_mat_t T, int unit,
                  int upper, int right, int R, const solve_tri_ctx_struct * C)
{
    const slong r = T->r, st = T->stride;
    const nmod_t mod = C->mod;
    ulong * const a0 = a;
    ulong * g = a;
    const int f2 = (C->K.kind == NMOD_MAT_TILES_F2);
    slong p, e, t, l;

    for (p = 0; p < r; p += e)
    {
        e = SOLVE_TRI_TILE_ROWS(p, r, R);
        g += e * (p + e);
    }

    if (!unit)
    {
        for (t = 0; t < r; t++)
            g[t] = nmod_mat_entry(T, upper ? r - 1 - t : t,
                                  upper ? r - 1 - t : t);
        _nmod_vec_invert(g, g, r, mod);
        if (C->R != 1)
            _nmod_vec_scalar_mul_nmod(g, g, r, C->R, mod);
    }

    for (p = 0; p < r; p += e)
    {
        slong ld, c0, i0, i;

        /* the rows i0, i0 + 1, ... (lower) or i0, i0 - 1, ... (upper), from
           their entry c0 */
        e = SOLVE_TRI_TILE_ROWS(p, r, R);
        ld = p + e;
        c0 = upper ? r - p - e : 0;
        i0 = upper ? r - 1 - p : p;

        if (right && !upper)
            _nmod_mat_transpose(a, ld, T->entries + i0, st, ld, e);
        else if (right)
            _nmod_mat_transpose(a + (e - 1) * ld, -ld,
                                T->entries + c0 * st + c0, st, ld, e);

        for (t = 0; t < e; t++, a += ld)
        {
            /* the p + t entries used in this row */
            const slong o = upper ? e - t : 0;
            const ulong * z = a + o;

            i = upper ? i0 - t : i0 + t;
            if (!right)
                z = nmod_mat_entry_ptr(T, i, c0 + o);

            if (!unit && !f2)
                _nmod_vec_scalar_mul_nmod(a + o, z, p + t,
                                          nmod_neg(g[p + t], mod), mod);
            else if (!right)
                _nmod_vec_set(a + o, z, p + t);

            for (l = 0; l < o; l++)
                a[l] = 0;
            for (l = o + p + t; l < ld; l++)
                a[l] = 0;
        }
    }

    if (unit && !f2)
        _nmod_vec_scalar_mul_nmod(a0, a0, g - a0, nmod_neg(C->R, mod), mod);

    if (aux != NULL)
        for (p = 0, a = a0; p < r; p += e)
        {
            e = SOLVE_TRI_TILE_ROWS(p, r, R);
            for (t = 0; t < e; t++, a += p + e, aux += 2)
            {
                /* at most 257 terms, n < 2^50 */
                ulong u = unit ? 0 : g[p + t];
                for (l = 0; l < p + e; l++)
                    u += a[l];
                solve_tri_aux(aux, u, p, t, C);
            }
        }
}

/* the solves *****************************************************************/

typedef struct
{
    nmod_mat_struct * X;
    const nmod_mat_struct * B;
    int right, copy;
    slong k, ntasks;
    solve_tri_block_f block;
    solve_tri_mat_struct S;
}
solve_tri_arg_struct;

/* the right-hand sides of task i, by blocks */
static void
solve_tri_worker(slong i, void * varg)
{
    const solve_tri_arg_struct * arg = (const solve_tri_arg_struct *) varg;
    const slong r = arg->S.r, sx = arg->X->stride, sb = arg->B->stride;
    const slong nb = (arg->k + SOLVE_TRI_COLS - 1) / SOLVE_TRI_COLS;
    const slong j1 = FLINT_MIN(arg->k,
                               SOLVE_TRI_COLS * ((i + 1) * nb / arg->ntasks));
    slong j = SOLVE_TRI_COLS * (i * nb / arg->ntasks), w, l;
    ulong * Y = NULL;
    TMP_INIT;

    TMP_START;

    for ( ; j < j1; j += w)
    {
        ulong * x = arg->X->entries + (arg->right ? j * sx : j);
        const ulong * b = arg->B->entries + (arg->right ? j * sb : j);
        slong nv, sy;

        w = j1 - j;
        nv = (w + VMU_VL - 1) / VMU_VL;
        if (w > SOLVE_TRI_COLS)
        {
            /* the last two blocks balanced */
            nv = FLINT_MIN((nv + 1) / 2, SOLVE_TRI_COLS / VMU_VL);
            w = nv * VMU_VL;
        }

        if (!arg->right && !arg->copy && w % VMU_VL == 0)
        {
            arg->block(x, sx, b, sb, nv, &arg->S);
            continue;
        }

        /* X in a contiguous buffer; B too if it is transposed, or for the
           missing columns of the last vector, which are zeros */
        if (Y == NULL)
        {
            Y = TMP_ALLOC(r * FLINT_MIN(SOLVE_TRI_COLS, j1 - j + VMU_VL)
                              * sizeof(ulong)
                          + 64);
            Y = (ulong *) (((ulong) Y + 63) & ~(ulong) 63);
        }

        sy = nv * VMU_VL;
        if (arg->right || w != sy)
        {
            if (w != sy)
                for (l = 0; l < r; l++)
                    vmu_storeu(Y + (l + 1) * sy - VMU_VL, vmu_zero());

            if (arg->right)
                _nmod_mat_transpose(Y, sy, b, sb, w, r);
            else
                for (l = 0; l < r; l++)
                    _nmod_vec_set(Y + l * sy, b + l * sb, w);

            arg->block(Y, sy, Y, sy, nv, &arg->S);
        }
        else
            arg->block(Y, sy, b, sb, nv, &arg->S);

        if (arg->right)
            _nmod_mat_transpose(x, sx, Y, sy, r, w);
        else
            for (l = 0; l < r; l++)
                _nmod_vec_set(x + l * sx, Y + l * sy, w);
    }

    TMP_END;
}

/* the kind for n (0: none) */
static int
solve_tri_kind(ulong n)
{
    if (n == 2)
        return NMOD_MAT_TILES_F2;

#if !NMOD_MAT_HAVE_MUL_U52
    if (_nmod_mat_tiles_kind_suits(NMOD_MAT_TILES_S32, n))
        return NMOD_MAT_TILES_S32;
#endif
    /* as for inner dimensions from 32 on, which excludes D2 when n is so
       large that a carry is needed every few products; U32 likewise */
    int kind = _nmod_mat_mul_tiles_kind(32, n);
#if NMOD_MAT_HAVE_MUL_U52
    if (kind == NMOD_MAT_TILES_U32 && n >= (UWORD(1) << 30))
        kind = NMOD_MAT_TILES_U52;
#endif
    return kind;
}

int
_nmod_mat_solve_tri_tiles(nmod_mat_t X, const nmod_mat_t T, const nmod_mat_t B,
                          int unit, int upper, int right, int copy)
{
    const slong r = T->r, k = right ? B->r : B->c;
    const int kind = solve_tri_kind(T->mod.n);
    const slong wd = TILES_WORDS(kind);
    slong p, e, N, nt;
    ulong * at, * aux, * t;
    solve_tri_arg_struct arg;
    int R;
    TMP_INIT;

    if (kind == 0 || r > NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM)
        return 0;

    if (r == 0 || k == 0)
        return 1;

    arg.block = solve_tri_kernel(&R, kind);
    solve_tri_ctx_init(&arg.S.C, r, R, kind, T->mod);

    /* the entries of the tiles, and the multipliers of B; two words per row to
       start the sums; the values of the entries if they take several words */
    N = r;
    for (p = 0; p < r; p += e)
    {
        e = SOLVE_TRI_TILE_ROWS(p, r, R);
        N += e * (p + e);
    }

    TMP_START;
    at = TMP_ALLOC((N * (wd == 1 ? 1 : wd + 1) + 2 * r) * sizeof(ulong));
    aux = at + N * wd;
    t = (wd == 1) ? at : aux + 2 * r;

    /* T X = B with T upper triangular if either upper or right */
    solve_tri_prepare(t,
                      (kind == NMOD_MAT_TILES_FP || kind == NMOD_MAT_TILES_S32)
                          ? aux : NULL,
                      T, unit, upper != right, right, R, &arg.S.C);
    solve_tri_words(at, t, unit ? N - r : N, &arg.S.C);

    arg.S.r = r;
    arg.S.upper = (upper != right);
    arg.S.unit = unit;
    arg.S.at = at;
    arg.S.g = at + (N - r) * wd;
    arg.S.aux = aux;
    arg.X = X;
    arg.B = B;
    arg.right = right;
    arg.copy = copy;
    arg.k = k;

    /* several blocks and enough products per thread; more tasks than threads,
       in case some threads are slower or not available */
    p = (k + SOLVE_TRI_COLS - 1) / SOLVE_TRI_COLS;
    nt = FLINT_MIN(flint_get_num_threads(), p);
    nt = FLINT_MIN(nt, (slong) (0.5 * r * r * k / SOLVE_TRI_MT_MIN_WORK
                                * (T->mod.n > (UWORD(1) << 52) ? 8 : 1)));

    if (nt <= 1)
    {
        arg.ntasks = 1;
        solve_tri_worker(0, &arg);
    }
    else
    {
        arg.ntasks = FLINT_MIN(4 * nt, p);
        flint_parallel_do(solve_tri_worker, &arg, arg.ntasks, nt,
                          FLINT_PARALLEL_DYNAMIC);
    }

    TMP_END;
    return 1;
}

/*
    When the tiles are used: for k >= kmin, r k >= rkmin, and r >= rleft or
    rright according to the side, by class of machine, for unit = 0 and 1 (the
    substitution of solve_tri_delayed.c has less to do then), and for n < 2^30,
    n < 2^31, n < 2^50 (2^52 with AVX512-IFMA), and above. Fitted on timings on
    Zen 4, Ice Lake, Cascade Lake and Apple M4 (AVX2: code without AVX-512 on
    the first three).
    For n = 2 and unit = 0, r k >= 48 instead: no reduction here, whereas the
    random tests for zeros in the substitution are badly predicted.
*/
static const struct { unsigned char kmin, rkmin, rleft, rright; }
solve_tri_min[2][4] =
#if NMOD_MAT_HAVE_MUL_U52
    {{{4, 64, 0, 0}, {4, 64, 0, 0}, {4, 32, 0, 0}, {5, 48, 0, 0}},
     {{4, 80, 5, 0}, {4, 64, 5, 0}, {4, 32, 3, 0}, {5, 48, 3, 0}}};
#elif NMOD_MAT_HAVE_VECMAT_512
    {{{4, 96, 0, 0}, {5, 160, 0, 0}, {5, 80, 0, 0}, {6, 64, 0, 0}},
     {{4, 96, 6, 0}, {5, 160, 7, 0}, {5, 80, 4, 0}, {5, 96, 4, 0}}};
#elif !NMOD_MAT_HAVE_VECMAT_NEON
    {{{4, 80, 0, 0}, {6, 128, 3, 0}, {6, 80, 0, 0}, {7, 96, 3, 0}},
     {{4, 80, 6, 0}, {6, 128, 10, 0}, {6, 80, 4, 0}, {7, 112, 6, 0}}};
#else
    {{{4, 48, 0, 0}, {4, 96, 10, 0}, {4, 64, 4, 3}, {6, 112, 10, 4}},
     {{4, 64, 6, 0}, {5, 112, 20, 14}, {4, 80, 6, 4}, {8, 32, 24, 20}}};
#endif

/* the largest r without recursion, for n <= 15 and n <= 255, where the products
   are those of nmod_mat_mul_u8; see solve_tri_max_dim */
#if NMOD_MAT_HAVE_MUL_U52
# define SOLVE_TRI_MAX_DIM_4 64
# define SOLVE_TRI_MAX_DIM_8 128
#elif NMOD_MAT_HAVE_VECMAT_512
# define SOLVE_TRI_MAX_DIM_4 64
# define SOLVE_TRI_MAX_DIM_8 64
#else
# define SOLVE_TRI_MAX_DIM_4 32
# define SOLVE_TRI_MAX_DIM_8 64
#endif

/*
    With few right-hand sides (k < 12, or k < 16 for right solves and n <= 255),
    the products of a recursive solve have a side of dimension k. For large r,
    the bounds without tiles do better, by dot products, or axpy for right
    solves, or by recursion as well: the largest r / k with tiles. Fitted as
    above.
*/
static slong
solve_tri_max_ratio(slong k, ulong n, int right)
{
    const int ifma = NMOD_MAT_HAVE_MUL_U52;
    const int v512 = ifma || NMOD_MAT_HAVE_VECMAT_512;
    const int neon = NMOD_MAT_HAVE_VECMAT_NEON;

    if (right)
    {
        if (k <= 4 && n < (UWORD(1) << (ifma ? 30 : 31)))
            return 8;
        if (n > 255 || (ifma && n != 2 && k <= 8))
            return 64;
        return (v512 || (n == 2 && (k <= 8 || !neon))) ? 16 : 8;
    }

    if (k <= (ifma ? 4 : 5) || (n >= (UWORD(1) << 52) && !neon))
        return 16;
    return (n <= 255 || (!ifma && k <= 8)) ? 32 : 64;
}

/* the largest r without recursion, for k right-hand sides. For n <= 255 it is
   larger with few of them, for left solves; for right solves, whose products
   have k rows, the recursion helps later */
static slong
solve_tri_max_dim(slong k, ulong n, int right)
{
    const int neon = NMOD_MAT_HAVE_VECMAT_NEON;
    slong max;

    if (n > 255)
        return NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM;

    if (n == 2 && !neon)
        max = 64;
    else
        max = (n <= 15) ? SOLVE_TRI_MAX_DIM_4 : SOLVE_TRI_MAX_DIM_8;

    if (!right)
        return (k < 32) ? 2 * max : max;
    return (n > 2 || k < 32) ? FLINT_MAX(max, (k < 16) ? 64 : 56) : max;
}

int
_nmod_mat_solve_tri_tiles_route(slong r, slong k, ulong n, int unit, int right)
{
    const int e = NMOD_MAT_HAVE_MUL_U52 ? 52 : 50;
    const int i = (n < (UWORD(1) << 30)) ? 0 : (n < (UWORD(1) << 31)) ? 1
                    : (n < (UWORD(1) << e)) ? 2 : 3;

    if (k < solve_tri_min[unit != 0][i].kmin
            || r * k < ((n == 2 && !unit) ? 48
                            : solve_tri_min[unit != 0][i].rkmin)
            || r < (right ? solve_tri_min[unit != 0][i].rright
                          : solve_tri_min[unit != 0][i].rleft)
            || solve_tri_kind(n) == 0)
        return NMOD_MAT_SOLVE_TRI_OTHER;

    if (k < ((right && n <= 255) ? 16 : 12)
            && r > k * solve_tri_max_ratio(k, n, right))
        return NMOD_MAT_SOLVE_TRI_OTHER;

    /* the preparation takes time in r^2: with few right-hand sides, it is less
       than that of the products of a recursive solve only up to r = 8 k */
    return (r <= 8 * k && r <= solve_tri_max_dim(k, n, right))
                ? NMOD_MAT_SOLVE_TRI_TILES : NMOD_MAT_SOLVE_TRI_RECURSIVE;
}

#else

int
_nmod_mat_solve_tri_tiles(nmod_mat_t FLINT_UNUSED(X),
                          const nmod_mat_t FLINT_UNUSED(T),
                          const nmod_mat_t FLINT_UNUSED(B),
                          int FLINT_UNUSED(unit), int FLINT_UNUSED(upper),
                          int FLINT_UNUSED(right), int FLINT_UNUSED(copy))
{
    return 0;
}

int
_nmod_mat_solve_tri_tiles_route(slong FLINT_UNUSED(r), slong FLINT_UNUSED(k),
                                ulong FLINT_UNUSED(n), int FLINT_UNUSED(unit),
                                int FLINT_UNUSED(right))
{
    return NMOD_MAT_SOLVE_TRI_OTHER;
}

#endif
