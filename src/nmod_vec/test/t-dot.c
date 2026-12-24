/*
    Copyright (C) 2011 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gmpcompat.h"
#include "nmod.h"
#include "nmod_vec.h"

TEST_FUNCTION_START(nmod_vec_dot, state)
{
    int i;

    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        slong len;
        nmod_t mod;
        ulong m, res;
        nn_ptr x, y;
        mpz_t s, t;
        slong j;

        len = n_randint(state, 1000) + 1;
        m = n_randtest_not_zero(state);

        nmod_init(&mod, m);

        x = _nmod_vec_init(len);
        y = _nmod_vec_init(len);

        _nmod_vec_randtest(x, state, len, mod);
        _nmod_vec_randtest(y, state, len, mod);

        const dot_params_t params = _nmod_vec_dot_params(len, mod);

        res = _nmod_vec_dot(x, y, len, mod, params);

        mpz_init(s);
        mpz_init(t);

        for (j = 0; j < len; j++)
        {
            flint_mpz_set_ui(t, x[j]);
            flint_mpz_addmul_ui(s, t, y[j]);
        }

        flint_mpz_mod_ui(s, s, m);

        if (flint_mpz_get_ui(s) != res)
            TEST_FUNCTION_FAIL(
                    "m = %wu\n"
                    "len = %wd\n"
                    "limbs1 = %d\n",
                    m, len, params);

        mpz_clear(s);
        mpz_clear(t);

        _nmod_vec_clear(x);
        _nmod_vec_clear(y);
    }

    /*
        Two-limb sums at the largest value, all entries n - 1, at the lengths
        where the final reduction changes (nu + bitcount(len - 1) =
        FLINT_BITS - 2 and FLINT_BITS, see _NMOD_VEC_DOT2_RED) and around them;
        the expected value is len * (n-1)^2 = len mod n. Through the short
        inline code and the kernels (_nmod_vec_dot, _nmod_vec_dot_rev) for
        short lengths, and through NMOD_VEC_DOT (no memory needed) for all.
    */
    {
        flint_bitcnt_t nu;
        nn_ptr x = _nmod_vec_init(32);

        for (nu = FLINT_BITS / 2 + 1; nu <= FLINT_BITS; nu++)
        {
            int k;

            for (k = 0; k < 3; k++)
            {
                nmod_t mod;
                ulong n, res;
                slong len, j, t;
                slong lens[24];
                int nlens = 0;

                /* n of nu bits, not a power of two */
                if (k == 0)
                    n = (UWORD(1) << (nu - 1)) + 1;
                else if (k == 1)
                    n = (nu == FLINT_BITS) ? UWORD_MAX : (UWORD(1) << nu) - 1;
                else
                    n = n_randbits(state, nu) | 1;

                nmod_init(&mod, n);

                for (len = 1; len <= 12; len++)
                    lens[nlens++] = len;
                for (t = FLINT_BITS - 2; t <= FLINT_BITS; t += 2)
                {
                    /* the largest length with nu + bitcount(len - 1) <= t,
                       and the next two */
                    if ((slong) t - (slong) nu >= 4 && (slong) t - (slong) nu <= 16)
                    {
                        len = WORD(1) << (t - nu);
                        lens[nlens++] = len;
                        lens[nlens++] = len + 1;
                        lens[nlens++] = len + 2;
                    }
                }

                for (j = 0; j < 32; j++)
                    x[j] = n - 1;

                for (t = 0; t < nlens; t++)
                {
                    volatile ulong a = n - 1;
                    slong i;
                    dot_params_t params;

                    len = lens[t];
                    params = _nmod_vec_dot_params(len, mod);

                    NMOD_VEC_DOT(res, i, len, a, a, mod, params);
                    if (res != (ulong) len % n)
                        TEST_FUNCTION_FAIL("NMOD_VEC_DOT, all entries n - 1\n"
                                "n = %wu, len = %wd, method %d: got %wu, expected %wu\n",
                                n, len, (int) params.method, res, (ulong) len % n);

                    if (len <= 32)
                    {
                        res = _nmod_vec_dot(x, x, len, mod, params);
                        if (res != (ulong) len % n)
                            TEST_FUNCTION_FAIL("_nmod_vec_dot, all entries n - 1\n"
                                    "n = %wu, len = %wd, method %d: got %wu, expected %wu\n",
                                    n, len, (int) params.method, res, (ulong) len % n);

                        res = _nmod_vec_dot_rev(x, x, len, mod, params);
                        if (res != (ulong) len % n)
                            TEST_FUNCTION_FAIL("_nmod_vec_dot_rev, all entries n - 1\n"
                                    "n = %wu, len = %wd, method %d: got %wu, expected %wu\n",
                                    n, len, (int) params.method, res, (ulong) len % n);
                    }
                }
            }
        }

        _nmod_vec_clear(x);
    }

    /*
        The two-limb code called directly for n <= 3, which
        _nmod_vec_dot_params never does (one limb suffices there): the
        kernels _nmod_vec_dot2 and _nmod_vec_dot2_rev, and the short inline
        code through _nmod_vec_dot with the method _DOT2
    */
    {
        ulong n;
        nn_ptr x = _nmod_vec_init(20);
        nn_ptr y = _nmod_vec_init(20);

        for (n = 1; n <= 3; n++)
        {
            nmod_t mod;
            slong len, j;

            nmod_init(&mod, n);

            for (len = 1; len <= 20; len++)
            {
                ulong res, s1 = 0, s2 = 0;
                dot_params_t params = {_DOT2, UWORD(0)};

                for (j = 0; j < len; j++)
                {
                    x[j] = n_randint(state, n);
                    y[j] = n_randint(state, n);
                }
                for (j = 0; j < len; j++)
                {
                    s1 += x[j] * y[j];
                    s2 += x[j] * y[len - 1 - j];
                }
                s1 %= n;
                s2 %= n;

                res = _nmod_vec_dot2(x, y, len, mod);
                if (res != s1)
                    TEST_FUNCTION_FAIL("_nmod_vec_dot2, n = %wu, len = %wd: got %wu, expected %wu\n",
                                       n, len, res, s1);

                res = _nmod_vec_dot2_rev(x, y, len, mod);
                if (res != s2)
                    TEST_FUNCTION_FAIL("_nmod_vec_dot2_rev, n = %wu, len = %wd: got %wu, expected %wu\n",
                                       n, len, res, s2);

                if (len <= 11)
                {
                    res = _nmod_vec_dot(x, y, len, mod, params);
                    if (res != s1)
                        TEST_FUNCTION_FAIL("_nmod_vec_dot with _DOT2, n = %wu, len = %wd: got %wu, expected %wu\n",
                                           n, len, res, s1);
                }
            }
        }

        _nmod_vec_clear(x);
        _nmod_vec_clear(y);
    }

#if FLINT_BITS == 64
    /*
        One long dot product through the split code (_DOT2_SPLIT), which has
        no length bound: all entries n - 1, with n close to the largest
        modulus of _DOT2_SPLIT and 2^56 mod n large, through the macro of
        the split loop (no memory needed); the expected value is
        len * (n-1)^2 = len mod n. Computing the final value
        pow2_precomp * hi + lo in a single word would overflow here. The
        macro is called directly, since NMOD_VEC_DOT takes _DOT2 for such
        lengths on AArch64 (NMOD_VEC_DOT2_SPLIT_MAX_LEN).
    */
    {
        nmod_t mod;
        dot_params_t params;
        volatile ulong a;
        ulong res, n = UWORD(1515531501);
        slong k, len = WORD(300000007);

        nmod_init(&mod, n);
        params = _nmod_vec_dot_params(len, mod);
        if (params.method != _DOT2_SPLIT)
            TEST_FUNCTION_FAIL("n = %wu, len = %wd: method %d, expected _DOT2_SPLIT\n",
                               n, len, (int) params.method);

        a = n - 1;
        _NMOD_VEC_DOT2_SPLIT(res, k, len, a, a, mod, params.pow2_precomp)

        if (res != (ulong) len % n)
            TEST_FUNCTION_FAIL("long split dot product, n = %wu, len = %wd: got %wu, expected %wu\n",
                               n, len, res, (ulong) len % n);
    }

    /*
        The kernels for n <= 2^32 (dot1, fold, h32 in nmod_vec/dot.c):
        moduli at the edges of the bands (_DOT1 for these lengths,
        _DOT2_SPLIT up to 1515531528, the folds up to 2^31, _DOT2_HALF up to
        2^32), entries random or all n - 1, lengths around the minimal
        lengths of the kernels and their vectors, and long enough for
        several blocks of folds at the smallest F; through _nmod_vec_dot,
        _nmod_vec_dot_rev, NMOD_VEC_DOT (through _nmod_vec_dot_strided) and
        the functions of the bands called directly, against GMP.
    */
    {
        const ulong ns[] = { UWORD(3), UWORD(1) << 20 | 1, UWORD(1) << 26 | 1,
            UWORD(1515531528), UWORD(1515531529), (UWORD(1) << 31) - 1,
            UWORD(1) << 31 | 1, UWORD(4294967291), UWORD(1) << 32 };
        const slong lens[] = { 12, 15, 16, 17, 31, 32, 33, 39, 40, 41, 63, 64,
            65, 127, 128, 129, 191, 255, 256, 257, 263, 264, 300, 383, 384,
            385, 1023, 1031, 4100 };
        const slong maxlen = 4100;
        nn_ptr x = _nmod_vec_init(maxlen), y = _nmod_vec_init(maxlen);
        mpz_t s, t, u;
        int a, b, c, rep;

        mpz_init(s);
        mpz_init(t);
        mpz_init(u);

        for (a = 0; a < (int) (sizeof(ns) / sizeof(ns[0])); a++)
        for (b = 0; b < (int) (sizeof(lens) / sizeof(lens[0])); b++)
        for (rep = 0; rep < 2; rep++)
        {
            const ulong n = ns[a];
            const slong len = lens[b];
            nmod_t mod;
            dot_params_t params;
            ulong r1, r2, res;
            slong j;

            nmod_init(&mod, n);
            for (j = 0; j < len; j++)
            {
                x[j] = rep ? n - 1 : n_randint(state, n);
                y[j] = rep ? n - 1 : n_randint(state, n);
            }
            mpz_set_ui(s, 0);
            mpz_set_ui(u, 0);
            for (j = 0; j < len; j++)
            {
                flint_mpz_set_ui(t, x[j]);
                flint_mpz_addmul_ui(s, t, y[j]);
                flint_mpz_addmul_ui(u, t, y[len - 1 - j]);
            }
            r1 = flint_mpz_fdiv_ui(s, n);
            r2 = flint_mpz_fdiv_ui(u, n);

            params = _nmod_vec_dot_params(len, mod);
            res = _nmod_vec_dot(x, y, len, mod, params);
            if (res != r1)
                TEST_FUNCTION_FAIL("_nmod_vec_dot, n = %wu, len = %wd, method %d: got %wu, expected %wu\n",
                                   n, len, (int) params.method, res, r1);
            res = _nmod_vec_dot_rev(x, y, len, mod, params);
            if (res != r2)
                TEST_FUNCTION_FAIL("_nmod_vec_dot_rev, n = %wu, len = %wd, method %d: got %wu, expected %wu\n",
                                   n, len, (int) params.method, res, r2);
            /* NMOD_VEC_DOT */
            res = _nmod_vec_dot_strided(x, 1, y + len - 1, -1, len, mod, params);
            if (res != r2)
                TEST_FUNCTION_FAIL("_nmod_vec_dot_strided, n = %wu, len = %wd, method %d: got %wu, expected %wu\n",
                                   n, len, (int) params.method, res, r2);

            for (c = 0; c < 2; c++)
            {
                ulong pow2_precomp;

                NMOD_RED(pow2_precomp, UWORD(1) << DOT_SPLIT_BITS, mod);
                if (n <= UWORD(1515531528))
                {
                    res = c ? _nmod_vec_dot2_split_rev(x, y, len, mod, pow2_precomp)
                            : _nmod_vec_dot2_split(x, y, len, mod, pow2_precomp);
                    if (res != (c ? r2 : r1))
                        TEST_FUNCTION_FAIL("_nmod_vec_dot2_split%s, n = %wu, len = %wd: got %wu, expected %wu\n",
                                           c ? "_rev" : "", n, len, res, c ? r2 : r1);
                }
                res = c ? _nmod_vec_dot2_half_rev(x, y, len, mod)
                        : _nmod_vec_dot2_half(x, y, len, mod, pow2_precomp);
                if (res != (c ? r2 : r1))
                    TEST_FUNCTION_FAIL("_nmod_vec_dot2_half%s, n = %wu, len = %wd: got %wu, expected %wu\n",
                                       c ? "_rev" : "", n, len, res, c ? r2 : r1);
            }
        }

        mpz_clear(s);
        mpz_clear(t);
        mpz_clear(u);
        _nmod_vec_clear(x);
        _nmod_vec_clear(y);
    }

    /*
        The aligned loads of the 512-bit kernels (from 256 terms, unless
        both vectors are on 64-byte boundaries): every pair of offsets of
        vec1 and vec2 from a 64-byte boundary, lengths around 256 and with
        every tail, entries all n - 1 or random, for dot1, fold, h32 and u52
        (called directly), against the scalar loop of _DOT2 (NMOD_VEC_DOT:
        _nmod_vec_dot2 itself runs u52 for the last modulus).
    */
    {
        const ulong ns[] = { UWORD(1) << 20 | 1, UWORD(1515531528),
                             UWORD(4294967291), (UWORD(1) << 50) - 27 };
        const slong lens[] = { 255, 256, 257, 259, 262, 263, 264, 271, 300, 520 };
        nn_ptr xa = flint_aligned_alloc(64, 600 * sizeof(ulong));
        nn_ptr ya = flint_aligned_alloc(64, 600 * sizeof(ulong));
        int a, b, o1, o2;

        for (a = 0; a < (int) (sizeof(ns) / sizeof(ns[0])); a++)
        for (b = 0; b < (int) (sizeof(lens) / sizeof(lens[0])); b++)
        for (o1 = 0; o1 < 8; o1++)
        for (o2 = 0; o2 < 8; o2++)
        {
            const ulong n = ns[a];
            const slong len = lens[b];
            nn_ptr x = xa + o1, y = ya + o2;
            nmod_t mod;
            ulong want, res, pow2_precomp;
            const dot_params_t ref = {_DOT2, UWORD(0)};
            slong j;

            nmod_init(&mod, n);
            NMOD_RED(pow2_precomp, UWORD(1) << DOT_SPLIT_BITS, mod);
            for (j = 0; j < len; j++)
            {
                x[j] = (o1 + o2) % 2 ? n - 1 : n_randint(state, n);
                y[j] = (o1 + o2) % 2 ? n - 1 : n_randint(state, n);
            }
            NMOD_VEC_DOT(want, j, len, x[j], y[j], mod, ref);

            if (a == 0)
                res = _nmod_vec_dot1(x, y, len, mod);
            else if (a == 1)
                res = _nmod_vec_dot2_split(x, y, len, mod, pow2_precomp);
            else if (a == 2)
                res = _nmod_vec_dot2_half(x, y, len, mod, pow2_precomp);
            else
                res = _nmod_vec_dot_u52(x, y, len, mod);

            if (res != want)
                TEST_FUNCTION_FAIL("aligned loads, n = %wu, len = %wd, offsets %d, %d: got %wu, expected %wu\n",
                                   n, len, o1, o2, res, want);
        }

        flint_aligned_free(xa);
        flint_aligned_free(ya);
    }

    /*
        The 512-bit kernels that run on vectors at 64-byte boundaries only
        below 256 terms (dot1), or at every length (the rev forms of dot1
        and fold, where the boundary of vec2 is that of vec2 + len): lengths
        1 to 300, vec1 and vec2 (vec2 + len for the rev forms) on 64-byte
        boundaries and one word off, entries random or all n - 1, against
        the scalar loop of _DOT2 (NMOD_VEC_DOT).
    */
    {
        const ulong ns[] = { UWORD(1) << 20 | 1, UWORD(1515531528),
                             UWORD(4294967291) };
        nn_ptr xa = flint_aligned_alloc(64, 640 * sizeof(ulong));
        nn_ptr ya = flint_aligned_alloc(64, 640 * sizeof(ulong));
        int a, off;
        slong len;

        for (a = 0; a < (int) (sizeof(ns) / sizeof(ns[0])); a++)
        for (len = 1; len <= 300; len++)
        for (off = 0; off < 2; off++)
        {
            const ulong n = ns[a];
            nn_ptr x = xa + off, y = ya + off;
            nn_ptr yr = ya + (8 - len % 8) % 8 + off;
            nmod_t mod;
            ulong want, res, pow2_precomp;
            const dot_params_t ref = {_DOT2, UWORD(0)};
            slong j;

            nmod_init(&mod, n);
            NMOD_RED(pow2_precomp, UWORD(1) << DOT_SPLIT_BITS, mod);
            for (j = 0; j < len; j++)
            {
                x[j] = (len + off) % 2 ? n - 1 : n_randint(state, n);
                y[j] = (len + off) % 2 ? n - 1 : n_randint(state, n);
            }
            NMOD_VEC_DOT(want, j, len, x[j], y[j], mod, ref);
            if (a == 0)
                res = _nmod_vec_dot1(x, y, len, mod);
            else if (a == 1)
                res = _nmod_vec_dot2_split(x, y, len, mod, pow2_precomp);
            else
                res = _nmod_vec_dot2_half(x, y, len, mod, pow2_precomp);
            if (res != want)
                TEST_FUNCTION_FAIL("aligned vectors, n = %wu, len = %wd, offset %d: got %wu, expected %wu\n",
                                   n, len, off, res, want);

            for (j = 0; j < len; j++)
                yr[j] = (len + off) % 2 ? n - 1 : n_randint(state, n);
            NMOD_VEC_DOT(want, j, len, x[j], yr[len - 1 - j], mod, ref);
            if (a == 0)
                res = _nmod_vec_dot1_rev(x, yr, len, mod);
            else if (a == 1)
                res = _nmod_vec_dot2_split_rev(x, yr, len, mod, pow2_precomp);
            else
                res = _nmod_vec_dot2_half_rev(x, yr, len, mod);
            if (res != want)
                TEST_FUNCTION_FAIL("aligned vectors, rev, n = %wu, len = %wd, offset %d: got %wu, expected %wu\n",
                                   n, len, off, res, want);
        }

        flint_aligned_free(xa);
        flint_aligned_free(ya);
    }
#endif

    TEST_FUNCTION_END(state);
}
