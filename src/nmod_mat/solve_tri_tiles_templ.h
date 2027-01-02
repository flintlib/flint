/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    The triangular solves of solve_tri_tiles.c for one kind of arithmetic,
    which has to define

        SOLVE_TRI_KIND   its name: u32, ...
        SOLVE_TRI_WD     words per prepared entry
        SOLVE_TRI_R      rows of a tile, from 2 to 4
        SOLVE_TRI_V      vectors of columns with sums in registers, at most 6
        SOLVE_TRI_TIGHT  whether C->tight may be set, see solve_tri_tiles.c
        SOLVE_TRI_EVEN   whether red takes the parity of n as an argument

    and the macros or functions solve_tri_KIND_*, for a sum made of W vectors s:

        W, x, a             the number W, the types of a vector of entries of X
                            and of a prepared entry of T
        getx(y, C)          from a vector y of entries of X, below n
        geta(p)             from the SOLVE_TRI_WD words at p
        init(s, aux, C)     s = 0, or the constant required by the kind
        mla(s, x, a)        s += a x
        fold(s, C)          makes room in s for C->K.F products
        red(s, C, even)     s / R modulo n, below n; if SOLVE_TRI_EVEN, even is
                            C->K.e != 0, tested outside of the loops, where
                            it took up to 10% of the time
        add(x, y, n)        x + y modulo n
*/

#define SOLVE_TRI_CAT_(a, b, c) a##b##c
#define SOLVE_TRI_CAT(a, b, c) SOLVE_TRI_CAT_(a, b, c)
#define SOLVE_TRI_(f) SOLVE_TRI_CAT(solve_tri_, SOLVE_TRI_KIND, f)
#define SOLVE_TRI_W SOLVE_TRI_(_W)

/*
    For the SOLVE_TRI_R rows t of a tile and nv vectors of columns v,

        s[t][v] = init + sum_{l < p} a[t][l] y[l][v],

    the entries a[t][l] being at at + SOLVE_TRI_WD (t ld + l), the vectors
    y[l][v] at y + l sy, and the W words of s[t][v] at s + W (t lds + v). At
    most C->tail products follow the last fold.
*/
FLINT_FORCE_INLINE void
SOLVE_TRI_(_acc)(vmu_t * s, slong lds, const ulong * y, slong sy,
                 const ulong * at, slong ld, const ulong * aux, slong p,
                 const solve_tri_ctx_struct * C, const int nv)
{
    vmu_t c[SOLVE_TRI_R][8][SOLVE_TRI_W];
    slong l = 0;
    int t, v, i;

    TILES_UNROLL for (t = 0; t < SOLVE_TRI_R; t++)
        TILES_UNROLL for (v = 0; v < nv; v++)
            SOLVE_TRI_(_init)(c[t][v], aux + 2 * t, C);

#define SOLVE_TRI_ADD_ROW \
    { \
        SOLVE_TRI_(_a) a[SOLVE_TRI_R]; \
        TILES_UNROLL for (t = 0; t < SOLVE_TRI_R; t++) \
            a[t] = SOLVE_TRI_(_geta)(at + SOLVE_TRI_WD * (t * ld + l)); \
        TILES_UNROLL for (v = 0; v < nv; v++) \
        { \
            const vmu_t yv = vmu_loadu(y + l * sy + VMU_VL * v); \
            const SOLVE_TRI_(_x) x = SOLVE_TRI_(_getx)(yv, C); \
            TILES_UNROLL for (t = 0; t < SOLVE_TRI_R; t++) \
                SOLVE_TRI_(_mla)(c[t][v], x, a[t]); \
        } \
    }

    while (p - l > C->tail)
    {
        const slong l1 = FLINT_MIN(p, l + C->K.F);
        do
            SOLVE_TRI_ADD_ROW
        while (++l < l1);

        TILES_UNROLL for (t = 0; t < SOLVE_TRI_R; t++)
            TILES_UNROLL for (v = 0; v < nv; v++)
                SOLVE_TRI_(_fold)(c[t][v], C);
    }
    for (; l < p; l++)
        SOLVE_TRI_ADD_ROW

#undef SOLVE_TRI_ADD_ROW

    TILES_UNROLL for (t = 0; t < SOLVE_TRI_R; t++)
        TILES_UNROLL for (v = 0; v < nv; v++)
            TILES_UNROLL for (i = 0; i < SOLVE_TRI_W; i++)
                s[SOLVE_TRI_W * (t * lds + v) + i] = c[t][v][i];
}

/*
    The row t of a tile, at x + t sx, for nv vectors: the sums s get the
    products by the row b (coefficient at g; if unit, b is added to the result
    instead) and by the previous rows u < t of the tile (coefficients at
    a + SOLVE_TRI_WD u da). If C->tight, there is only room for two products
    between folds.
*/
FLINT_FORCE_INLINE void
SOLVE_TRI_(_row)(ulong * x, slong sx, const ulong * b, const vmu_t * s,
                 const ulong * a, slong da, const ulong * g, slong nv,
                 const solve_tri_ctx_struct * C, const int unit, const int even,
                 const int t)
{
    const SOLVE_TRI_(_a) d = SOLVE_TRI_(_geta)(g);
    SOLVE_TRI_(_a) c[SOLVE_TRI_R];
    slong v;
    int u, i;

    TILES_UNROLL for (u = 0; u < t; u++)
        c[u] = SOLVE_TRI_(_geta)(a + SOLVE_TRI_WD * u * da);

    for (v = 0; v < nv; v++, x += VMU_VL, b += VMU_VL, s += SOLVE_TRI_W)
    {
        const vmu_t y = vmu_loadu(b);
        vmu_t z[SOLVE_TRI_W], w;

        TILES_UNROLL for (i = 0; i < SOLVE_TRI_W; i++)
            z[i] = s[i];

        /* first: see the bound for tight sums in solve_tri_tiles.c */
        if (!unit)
            SOLVE_TRI_(_mla)(z, SOLVE_TRI_(_getx)(y, C), d);

        TILES_UNROLL for (u = 0; u < t; u++)
        {
            if (SOLVE_TRI_TIGHT && C->tight && (u & 1))
                SOLVE_TRI_(_fold)(z, C);
            SOLVE_TRI_(_mla)(z, SOLVE_TRI_(_getx)(vmu_loadu(x + u * sx), C),
                             c[u]);
        }

        w = SOLVE_TRI_(_red)(z, C, even);
        if (unit)
            w = SOLVE_TRI_(_add)(w, y, C->K.n);
        vmu_storeu(x + t * sx, w);
    }
}

/*
    T X = B for a block of nv <= SOLVE_TRI_COLS / VMU_VL vectors of columns;
    the first rows of X and B are at x and b. The sums of a tile are written
    for the whole block of columns before its rows are solved one after the
    other: the latency of the reductions, each row depending on the previous
    ones, is hidden by the number of vectors.
*/
static void
SOLVE_TRI_(_block)(ulong * x, slong sx, const ulong * b, slong sb, slong nv,
                   const solve_tri_mat_struct * S)
{
    const solve_tri_ctx_struct * C = &S->C;
    const slong r = S->r;
    const int upper = S->upper;
    /* from a row of a tile to the next one */
    const slong dx = upper ? -sx : sx, db = upper ? -sb : sb;
    const slong da = upper ? -1 : 1;
    const ulong * at = S->at, * aux = S->aux, * g = S->g;
    vmu_t s[SOLVE_TRI_R * (SOLVE_TRI_COLS / VMU_VL) * SOLVE_TRI_W];
    slong p, e, v;
    int t;

    for (p = 0; p < r; p += e)
    {
        /* the p solved rows (at y below, in their natural order) and the e rows
           of the tile; ld entries per row of the prepared T: for the p solved
           rows from at + SOLVE_TRI_WD i0, for the tile from
           at + SOLVE_TRI_WD i1 by steps of da */
        const slong i = upper ? r - 1 - p : p;
        const ulong * bi = b + i * sb;
        ulong * xi = x + i * sx;
        slong ld, i0, i1;

        e = SOLVE_TRI_TILE_ROWS(p, r, SOLVE_TRI_R);
        ld = p + e;
        i0 = upper ? e : 0;
        i1 = upper ? e - 1 : p;

        if (p == 0)
        {
            for (t = 0; t < e; t++)
                for (v = 0; v < nv; v++)
                    SOLVE_TRI_(_init)(s + SOLVE_TRI_W * (t * nv + v),
                                      aux + 2 * t, C);
        }
        else
        {
            const ulong * y = upper ? x + (i + 1) * sx : x;
#define SOLVE_TRI_ACC(N) \
            SOLVE_TRI_(_acc)(s + SOLVE_TRI_W * v, nv, y + VMU_VL * v, sx, \
                             at + SOLVE_TRI_WD * i0, ld, aux, p, C, N);
            for (v = 0; v + SOLVE_TRI_V <= nv; v += SOLVE_TRI_V)
                SOLVE_TRI_ACC(SOLVE_TRI_V)
            switch (nv - v)
            {
#if SOLVE_TRI_V > 5
                case 5: SOLVE_TRI_ACC(5) break;
#endif
#if SOLVE_TRI_V > 4
                case 4: SOLVE_TRI_ACC(4) break;
#endif
#if SOLVE_TRI_V > 3
                case 3: SOLVE_TRI_ACC(3) break;
#endif
#if SOLVE_TRI_V > 2
                case 2: SOLVE_TRI_ACC(2) break;
#endif
#if SOLVE_TRI_V > 1
                case 1: SOLVE_TRI_ACC(1) break;
#endif
                default: break;
            }
#undef SOLVE_TRI_ACC
        }

#define SOLVE_TRI_ROW(UNIT, EVEN, N) \
        if (e > (N)) \
            SOLVE_TRI_(_row)(xi, dx, bi + (N) * db, \
                             s + SOLVE_TRI_W * nv * (N), \
                             at + SOLVE_TRI_WD * ((N) * ld + i1), da, \
                             g + SOLVE_TRI_WD * (N), nv, C, UNIT, EVEN, N);
#if SOLVE_TRI_R == 4
# define SOLVE_TRI_ROWS(UNIT, EVEN) \
        { \
            SOLVE_TRI_ROW(UNIT, EVEN, 0) SOLVE_TRI_ROW(UNIT, EVEN, 1) \
            SOLVE_TRI_ROW(UNIT, EVEN, 2) SOLVE_TRI_ROW(UNIT, EVEN, 3) \
        }
#elif SOLVE_TRI_R == 3
# define SOLVE_TRI_ROWS(UNIT, EVEN) \
        { \
            SOLVE_TRI_ROW(UNIT, EVEN, 0) SOLVE_TRI_ROW(UNIT, EVEN, 1) \
            SOLVE_TRI_ROW(UNIT, EVEN, 2) \
        }
#else
# define SOLVE_TRI_ROWS(UNIT, EVEN) \
        { \
            SOLVE_TRI_ROW(UNIT, EVEN, 0) SOLVE_TRI_ROW(UNIT, EVEN, 1) \
        }
#endif
        if (SOLVE_TRI_EVEN && C->K.e)
        {
            if (S->unit)
                SOLVE_TRI_ROWS(1, 1)
            else
                SOLVE_TRI_ROWS(0, 1)
        }
        else
        {
            if (S->unit)
                SOLVE_TRI_ROWS(1, 0)
            else
                SOLVE_TRI_ROWS(0, 0)
        }
#undef SOLVE_TRI_ROWS
#undef SOLVE_TRI_ROW

        at += SOLVE_TRI_WD * e * ld;
        aux += 2 * e;
        g += SOLVE_TRI_WD * e;
    }
}

#undef SOLVE_TRI_KIND
#undef SOLVE_TRI_WD
#undef SOLVE_TRI_R
#undef SOLVE_TRI_V
#undef SOLVE_TRI_TIGHT
#undef SOLVE_TRI_EVEN
#undef SOLVE_TRI_CAT_
#undef SOLVE_TRI_CAT
#undef SOLVE_TRI_
#undef SOLVE_TRI_W
