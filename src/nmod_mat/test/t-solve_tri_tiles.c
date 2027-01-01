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
#include "nmod.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

/* algo 0: tiles, 1: tiles with copies, 2: the functions that choose the
   algorithm, which never decline */
static int
_tri_tiles_solve(nmod_mat_t X, const nmod_mat_t T, const nmod_mat_t B,
                 int unit, int upper, int right, int algo)
{
    if (algo < 2)
        return _nmod_mat_solve_tri_tiles(X, T, B, unit, upper, right, algo);

    if (right && upper)
        nmod_mat_solve_triu_right(X, T, B, unit);
    else if (right)
        nmod_mat_solve_tril_right(X, T, B, unit);
    else if (upper)
        nmod_mat_solve_triu(X, T, B, unit);
    else
        nmod_mat_solve_tril(X, T, B, unit);

    return 1;
}

/* whether the tiles have to accept this modulus */
static int
_tri_tiles_available(ulong n)
{
#if NMOD_MAT_HAVE_TILES
    if (n == 1)
        return 0;
    if (NMOD_MAT_HAVE_MUL_U52)
        return (n << 12) != 0;
    return n < (UWORD(1) << 50) || (n << 32) != 0;
#else
    (void) n;
    return 0;
#endif
}

/* a modulus often tiny or close to a bound of the kinds of arithmetic */
static ulong
_tri_tiles_modulus(flint_rand_t state)
{
#if FLINT_BITS == 64
    static const int e[9] = {26, 30, 31, 32, 50, 52, 60, 61, 63};
    const int b = e[n_randint(state, 9)];

    switch (n_randint(state, 8))
    {
        case 0:
            /* n = 2 has its own arithmetic */
            return n_randint(state, 2) ? 2 : 1 + n_randint(state, 20);
        case 1:
        case 2:
            return (UWORD(1) << b) - n_randint(state, 5);
        case 3:
            return (UWORD(1) << b) + n_randint(state, 5);
        case 4:
            return -(1 + n_randint(state, 5));
        case 5:
            /* a multiple of a power of 2 */
            return n_randtest_not_zero(state) << n_randint(state, 33) | (UWORD(1) << 63);
        default:
            return n_randtest_not_zero(state);
    }
#else
    return n_randtest_not_zero(state);
#endif
}

/* an entry which is often 0, 1, n - 1 or next to n / 2: the largest
   accumulations for the lifts to [0, n) and to [-n/2, n/2] */
static ulong
_tri_tiles_entry(flint_rand_t state, int kind, ulong n)
{
    switch (kind)
    {
        case 0:
            return n / 2;
        case 1:
            return (n / 2 + 1) % n;
        case 2:
            return n - 1;
        case 3:
            return 1 % n;
        case 4:
            return n_randint(state, 4) ? 0 : n_randint(state, n);
        case 5:
            return n_randint(state, 2) ? n / 2 : (n / 2 + 1) % n;
        default:
            return n_randint(state, n);
    }
}

/*
    The solves multiply the entries of T by -2^e for some e, and divide them by
    the diagonal: multiplying them beforehand by the diagonal and by -2^(-e) for
    the right e, the numbers that are accumulated are the chosen ones. Returns
    -2^(-e) modulo n, n odd, for the candidate i < 7.
*/
static ulong
_tri_tiles_constant(int i, nmod_t mod)
{
    /* 2 s or 3 s for two digits of s bits */
    const int s = (FLINT_BIT_COUNT(mod.n) + 1) / 2;
    const int e[7] = {32, 52, 64, 74, 104, 2 * s, 3 * s};

    return nmod_neg(n_invmod(nmod_pow_ui(2 % mod.n, e[i], mod), mod.n), mod);
}

#if FLINT_BITS == 64
/*
    The longest sums, with the largest entries, for moduli close to the bounds
    of the kinds of arithmetic or of their reductions; returns 0 if correct.
*/
static int
_tri_tiles_check_largest(slong r, ulong n, int e, int unit, int upper, int right)
{
    const slong k = 9;
    ulong c;
    nmod_mat_t T, X, B;
    slong i, j;
    int res;

    nmod_mat_init(T, r, r, n);
    nmod_mat_init(X, right ? k : r, right ? r : k, n);
    nmod_mat_init(B, X->r, X->c, n);

    /* the diagonal is 1 or -1 */
    c = nmod_neg(n % 2 ? _tri_tiles_constant(e, T->mod) : 1, T->mod);
    for (i = 0; i < r; i++)
        for (j = 0; j < r; j++)
            if (i == j)
                nmod_mat_entry(T, i, j) = unit ? 1 : n - 1;
            else if (upper ? (j > i) : (j < i))
                nmod_mat_entry(T, i, j) = unit ? c : nmod_neg(c, T->mod);

    for (i = 0; i < X->r; i++)
        for (j = 0; j < X->c; j++)
            nmod_mat_entry(X, i, j) = n - 1;

    if (right)
        nmod_mat_mul_classical(B, X, T);
    else
        nmod_mat_mul_classical(B, T, X);

    res = !_nmod_mat_solve_tri_tiles(B, T, B, unit, upper, right, 0)
            || !nmod_mat_equal(B, X);

    nmod_mat_clear(T);
    nmod_mat_clear(X);
    nmod_mat_clear(B);

    return res;
}

#endif

/*
    T X = B or X T = B for B = T X0 or X0 T, in windows and with aliasing, T
    having entries that must not be read; returns 0 if correct. Sometimes
    large enough for several threads (large nonzero).
*/
static int
_tri_tiles_check(flint_rand_t state, int algo, int large)
{
    const ulong n = _tri_tiles_modulus(state);
    const int unit = n_randint(state, 2), upper = n_randint(state, 2);
    const int right = n_randint(state, 2);
    const int kt = n_randint(state, 8), kx = n_randint(state, 8);
    nmod_mat_t T, Tc, X0, B, Y, Y0, YY, WY, WT, ZZ;
    ulong c = 1 % n;
    slong r, k, i, j, br, bc;
    int res = 0;

    r = n_randint(state, 40);
    k = n_randint(state, 40);
    if (n_randint(state, 8) == 0)
        r = n_randint(state, NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM);
    if (n_randint(state, 32) == 0)
        r = NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM + n_randint(state, 2);
    if (n_randint(state, 8) == 0)
        k = n_randint(state, 200);
    if (large)
    {
        r = 80 + n_randint(state, 60);
        k = 400 + n_randint(state, 200);
    }

    br = right ? k : r;
    bc = right ? r : k;

    nmod_mat_init(Tc, r, r, n);
    nmod_mat_init(T, r + 3, r + 2, n);
    nmod_mat_init(X0, br, bc, n);
    nmod_mat_init(B, br, bc, n);
    nmod_mat_init(Y, br, bc, n);
    /* sometimes with rows at a distance multiple of 4096 bytes */
    nmod_mat_init(YY, br + 2,
                  n_randint(state, 4) ? bc + 3 : 512 * ((bc + 3) / 512 + 1), n);

    if (n % 2 == 1 && n_randint(state, 2))
        c = _tri_tiles_constant(n_randint(state, 7), T->mod);

    /* Tc: the triangular matrix, WT: a window of T with the same relevant
       entries */
    nmod_mat_randtest(T, state);
    nmod_mat_window_init(WT, T, 1, 2, r + 1, r + 2);

    for (i = 0; i < r; i++)
    {
        ulong d = 1 % n;

        if (!unit)
        {
            do
                d = n_randint(state, n);
            while (n_gcd(d, n) != 1);
            nmod_mat_entry(WT, i, i) = d;
        }
        nmod_mat_entry(Tc, i, i) = d;
    }

    for (i = 0; i < r; i++)
    {
        for (j = 0; j < r; j++)
        {
            if (upper ? (j > i) : (j < i))
            {
                ulong x = _tri_tiles_entry(state, kt, n);

                x = nmod_mul(x, c, T->mod);
                x = nmod_mul(x, right ? nmod_mat_entry(Tc, j, j)
                                      : nmod_mat_entry(Tc, i, i), T->mod);
                nmod_mat_entry(Tc, i, j) = x;
                nmod_mat_entry(WT, i, j) = x;
            }
        }
    }

    for (i = 0; i < br; i++)
        for (j = 0; j < bc; j++)
            nmod_mat_entry(X0, i, j) = _tri_tiles_entry(state, kx, n);

    if (right)
        nmod_mat_mul_classical(B, X0, Tc);
    else
        nmod_mat_mul_classical(B, Tc, X0);

    nmod_mat_randtest(Y, state);
    nmod_mat_init_set(Y0, Y);

    if (!_tri_tiles_solve(Y, WT, B, unit, upper, right, algo))
    {
        /* nothing written; declined only for these reasons */
        if (!nmod_mat_equal(Y, Y0))
            res = 1;
        if (_tri_tiles_available(n) && r <= NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM)
            res = 2;
    }
    else
    {
        if (algo < 2 && (!_tri_tiles_available(n)
                             || r > NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM))
            res = 3;
        if (!nmod_mat_equal(Y, X0))
            res = 4;

        /* in a window, with aliasing or not; the rest of the matrix is
           unchanged */
        nmod_mat_randtest(YY, state);
        nmod_mat_window_init(WY, YY, 1, 2, br + 1, bc + 2);
        nmod_mat_set(WY, B);
        nmod_mat_init_set(ZZ, YY);
        if (!_tri_tiles_solve(WY, WT, n_randint(state, 2) ? WY : B, unit,
                              upper, right, algo))
            res = 5;
        if (!nmod_mat_equal(WY, X0))
            res = 6;
        nmod_mat_set(WY, B);
        if (!nmod_mat_equal(YY, ZZ))
            res = 7;
        nmod_mat_window_clear(WY);
        nmod_mat_clear(ZZ);
    }

    nmod_mat_window_clear(WT);
    nmod_mat_clear(T);
    nmod_mat_clear(Tc);
    nmod_mat_clear(X0);
    nmod_mat_clear(B);
    nmod_mat_clear(Y);
    nmod_mat_clear(Y0);
    nmod_mat_clear(YY);

    if (res != 0)
        flint_printf("n = %wu, r = %wd, k = %wd, unit %d, upper %d, right %d\n",
                     n, r, k, unit, upper, right);

    return res;
}

/* the choice of the algorithm; returns 0 if correct */
static int
_tri_tiles_check_route(flint_rand_t state)
{
    const ulong n = _tri_tiles_modulus(state);
    const slong r = n_randint(state, n_randint(state, 2) ? 40 : 600);
    const slong k = n_randint(state, n_randint(state, 2) ? 40 : 600);
    const int unit = n_randint(state, 2), right = n_randint(state, 2);
    const int route = _nmod_mat_solve_tri_route(r, k, n, unit, right);
    int res = 0;

    /* the tiles accept these systems, and the recursion ends */
    if (route == NMOD_MAT_SOLVE_TRI_TILES
            && (!_tri_tiles_available(n)
                || r > NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM))
        res = 1;
    if (route == NMOD_MAT_SOLVE_TRI_RECURSIVE && r < 32)
        res = 2;

    /* they are used where they are much faster */
    if (_tri_tiles_available(n) && r >= 32 && r <= 64 && k >= 32
            && route != NMOD_MAT_SOLVE_TRI_TILES && (n > 15 || r == 32))
        res = 3;

    if (res != 0)
        flint_printf("n = %wu, r = %wd, k = %wd, unit %d, right %d, route %d\n",
                     n, r, k, unit, right, route);

    return res;
}

TEST_FUNCTION_START(nmod_mat_solve_tri_tiles, state)
{
    slong iter;
    int algo, res, nt;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        nt = n_randint(state, 4) ? 1 : 1 + n_randint(state, 4);
        flint_set_num_threads(nt);

        for (algo = 0; algo < 3; algo++)
        {
            res = _tri_tiles_check(state, algo,
                                   nt > 1 && n_randint(state, 20) == 0);
            if (res != 0)
                TEST_FUNCTION_FAIL("algorithm %d, error %d\n", algo, res);
        }

        res = _tri_tiles_check_route(state);
        if (res != 0)
            TEST_FUNCTION_FAIL("choice of the algorithm, error %d\n", res);
    }

    flint_set_num_threads(1);

#if FLINT_BITS == 64
    {
        static const ulong n[14] = {(UWORD(1) << 26) - 1, (UWORD(1) << 30) - 1,
            UWORD(1) << 31, (UWORD(1) << 32) - 1, (UWORD(1) << 46) + 3,
            (UWORD(1) << 49) + 1, (UWORD(1) << 50) - 1, (UWORD(1) << 50) + 1,
            (UWORD(1) << 52) - 1, (UWORD(1) << 52) + 1, (UWORD(1) << 60) - 1,
            (UWORD(1) << 60) + 1, UWORD(1) << 63 | 1, -UWORD(1)};
        slong i, j;

        for (i = 0; i < 14; i++)
            for (j = 0; j < 14; j++)
                if (_tri_tiles_available(n[i])
                        && _tri_tiles_check_largest(
                               NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM
                                   - n_randint(state, 2), n[i], j / 2, j % 2,
                               n_randint(state, 2), n_randint(state, 2)))
                    TEST_FUNCTION_FAIL("largest entries, n = %wu, case %wd\n",
                                       n[i], j);
    }
#endif

    TEST_FUNCTION_END(state);
}
