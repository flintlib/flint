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
#include "nmod_poly.h"
#include "nmod_poly/impl.h"

/* the number of levels of the recursion on blocks of 16 for len
   coefficients */
static slong
_kt_depth16(slong len)
{
    slong d = 0, m = (len + 15) / 16;

    while (m > 1)
    {
        m = (m + 1) / 2;
        d++;
    }

    return d;
}

/* a modulus, often at the limits of the one-word code for blocks of len
   coefficients and terms products (n below 2^(32 - d), 2^(31 - d) for
   middle products, and terms (n - 1)^2 < 2^64), or a power of 2, or any */
static ulong
_kt_modulus(flint_rand_t state, slong len, slong terms, int mid)
{
    ulong n, b1, b2;
    slong d = _kt_depth16(len);

    switch (n_randint(state, 4))
    {
        case 0:
            /* the largest n the one-word code takes, or a little less */
#if FLINT_BITS == 64
            b1 = (UWORD(1) << (mid ? 31 : 32)) >> d;
            b2 = n_sqrt(UWORD_MAX / (ulong) terms) + 1;
            n = FLINT_MIN(b1, b2);
            if (n > 2 && n_randint(state, 2))
                n -= n_randint(state, FLINT_MIN(n - 1, 100));
#else
            (void) b1;
            (void) b2;
            (void) d;
            n = n_randtest_not_zero(state);
#endif
            break;
        case 1:
            n = UWORD(1) << n_randint(state, 31);
            break;
        case 2:
            n = n_randtest_bits(state, 1 + n_randint(state, 30));
            break;
        default:
            n = n_randtest_bits(state, 1 + n_randint(state, FLINT_BITS));
    }

    return FLINT_MAX(n, 1);
}

/* a modulus with at most maxbits bits, often one where a rule changes:
   powers of 2 (including 2^52), 2^k + 1 and 2^k - 1, the bound 1515531528
   of the doubles, a prime of fft_small, or a prime p with a large power
   of 2 dividing p - 1 */
static ulong
_kt_rule_modulus(flint_rand_t state, slong maxbits)
{
    ulong n;
    slong k = 1 + n_randint(state, maxbits);

    switch (n_randint(state, 8))
    {
        case 0:
            n = UWORD(1) << (k - 1);
            break;
        case 1:
            n = (k >= 2) ? (UWORD(1) << (k - 1)) + 1 : 1;
            break;
        case 2:
            n = (k == FLINT_BITS) ? UWORD_MAX : (UWORD(1) << k) - 1;
            break;
#if FLINT_BITS == 64
        case 3:
            n = UWORD(1515531528) + n_randint(state, 2);
            break;
        case 4:
            n = (maxbits >= 50) ? UWORD(1108307720798209) : UWORD(167772161);
            break;
        case 5:
            n = (maxbits >= 30) ? UWORD(998244353) : UWORD(36175873);
            break;
#endif
        default:
            n = n_randtest_bits(state, k);
    }

    return FLINT_MAX(n, 1);
}

/* random residues, many n - 1 */
static void
_kt_randvec(nn_ptr v, slong len, flint_rand_t state, ulong n)
{
    slong i;
    int all_max = (n_randint(state, 4) == 0);

    for (i = 0; i < len; i++)
        v[i] = (all_max || n_randint(state, 4) == 0) ? n - 1 : n_randint(state, n);
}

/* a length, often a multiple of 16 or next to one */
static slong
_kt_len(flint_rand_t state, slong max)
{
    slong l = 1 + n_randint(state, max);

    if (n_randint(state, 2))
    {
        l = 16 * (l / 16) + (slong) n_randint(state, 3) - 1;
        l = FLINT_MAX(l, 1);
    }

    return FLINT_MIN(l, max);
}

/* the block length and the number of terms of the one-word code for a
   window of a product of la and lb coefficients, after the truncation of
   the operands to nhi and the trimming of a middle product, as in
   _nmod_poly_mulmid_karatsuba; returns whether it is a middle product */
static int
_kt_blocks(slong * s, slong * terms, slong la, slong lb, slong nlo, slong nhi)
{
    slong len1 = FLINT_MIN(la, nhi), len2 = FLINT_MIN(lb, nhi), t;

    if (nlo == 0)
    {
        *s = *terms = FLINT_MIN(len1, len2);
        return 0;
    }

    t = nlo - (len2 - 1);
    if (t > 0)
    {
        len1 -= t;
        nlo -= t;
        nhi -= t;
    }
    t = nlo - (len1 - 1);
    if (t > 0)
    {
        len2 -= t;
        nlo -= t;
        nhi -= t;
    }
    if (len1 < len2)
        FLINT_SWAP(slong, len1, len2);

    *s = FLINT_MIN(len2, nhi - nlo);
    *terms = len2;
    return 1;
}

TEST_FUNCTION_START(nmod_poly_mulmid_karatsuba, state)
{
    slong iter;

    /* any window, against the classical algorithm; the operands are
       followed by words >= n, which must not be read, and the coefficients
       after the window are not written */
    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        nn_ptr a, b, c, d;
        slong la, lb, len, nlo, nhi, s, terms, i, max;
        int square, mid;

        max = n_randint(state, 4) ? 80 : n_randint(state, 4) ? 300 : 2100;
        la = _kt_len(state, max);
        lb = n_randint(state, 4) ? _kt_len(state, max) : la + _kt_len(state, 3 * max);
        if (n_randint(state, 2))
            FLINT_SWAP(slong, la, lb);
        /* operands of the same length 16 b + r, b a power of 2 (the peel
           of the last r coefficients, _kara_peel) */
        if (n_randint(state, 8) == 0)
            la = lb = 16 * (WORD(1) << n_randint(state, 4))
                    + (slong) n_randint(state, 17);
        len = la + lb - 1;

        switch (n_randint(state, 6))
        {
            case 0: nlo = 0; nhi = len; break;
            case 1: nlo = 0; nhi = 1 + n_randint(state, len); break;
            case 2: nlo = FLINT_MIN(la, lb) - 1; nhi = FLINT_MAX(la, lb); break;
            case 3: nlo = n_randint(state, len); nhi = len; break;
            case 4:
                /* a middle product of one or two blocks of outputs */
                nlo = n_randint(state, len);
                nhi = nlo + 1 + _kt_len(state, 48);
                nhi = FLINT_MIN(nhi, len);
                break;
            default:
                nlo = n_randint(state, len);
                nhi = nlo + 1 + n_randint(state, len - nlo);
        }

        /* at the limits of the one-word code for the blocks it uses */
        mid = _kt_blocks(&s, &terms, la, lb, nlo, nhi);
        nmod_init(&mod, _kt_modulus(state, s, terms, mid));

        square = (la == lb && nlo == 0 && n_randint(state, 4) == 0);

        a = _nmod_vec_init(la + 16);
        b = _nmod_vec_init(lb + 16);
        c = _nmod_vec_init(nhi - nlo + 1);
        d = _nmod_vec_init(nhi - nlo);

        _kt_randvec(a, la, state, mod.n);
        _kt_randvec(b, lb, state, mod.n);
        for (i = 0; i < 16; i++)
        {
            a[la + i] = UWORD_MAX - i;
            b[lb + i] = UWORD_MAX - i;
        }
        c[nhi - nlo] = 12345;

        if (square)
        {
            _nmod_poly_mulmid_karatsuba(c, a, la, a, la, nlo, nhi, mod);
            _nmod_poly_mulmid_classical(d, a, la, a, la, nlo, nhi, mod);
        }
        else
        {
            _nmod_poly_mulmid_karatsuba(c, a, la, b, lb, nlo, nhi, mod);
            _nmod_poly_mulmid_classical(d, a, la, b, lb, nlo, nhi, mod);
        }

        if (!_nmod_vec_equal(c, d, nhi - nlo) || c[nhi - nlo] != 12345)
        {
            for (i = 0; i < nhi - nlo && c[i] == d[i]; i++) ;
            flint_printf("FAIL (window):\n");
            flint_printf("n = %wu, la = %wd, lb = %wd, nlo = %wd, nhi = %wd, square = %d, first difference at %wd\n",
                         mod.n, la, lb, nlo, nhi, square, i);
            fflush(stdout);
            flint_abort();
        }

        _nmod_vec_clear(a);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
        _nmod_vec_clear(d);
    }

    /* middle products (2n - 1) x n -> n of one block of 16 or 32 (and
       around), the operands in place in longer vectors, as the dispatcher
       of middle products calls them */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        static const slong ns[] = {15, 16, 17, 31, 32, 33};
        nmod_t mod;
        nn_ptr a, b, c, d;
        slong n, la, off, nlo, nhi, i;

        n = ns[n_randint(state, 6)];
        off = n_randint(state, 4) ? 0 : n_randint(state, 20);
        la = 2 * n - 1 + off + (n_randint(state, 2) ? 0 : n_randint(state, 20));
        nlo = n - 1 + off;
        nhi = nlo + n;
        nmod_init(&mod, _kt_modulus(state, n, n, 1));

        a = _nmod_vec_init(la + 16);
        b = _nmod_vec_init(n + 16);
        c = _nmod_vec_init(n + 1);
        d = _nmod_vec_init(n);
        _kt_randvec(a, la, state, mod.n);
        _kt_randvec(b, n, state, mod.n);
        for (i = 0; i < 16; i++)
        {
            a[la + i] = UWORD_MAX - i;
            b[n + i] = UWORD_MAX - i;
        }
        c[n] = 12345;

        _nmod_poly_mulmid_karatsuba(c, a, la, b, n, nlo, nhi, mod);
        _nmod_poly_mulmid_classical(d, a, la, b, n, nlo, nhi, mod);

        if (!_nmod_vec_equal(c, d, n) || c[n] != 12345)
        {
            for (i = 0; i < n && c[i] == d[i]; i++) ;
            flint_printf("FAIL (one block):\n");
            flint_printf("n = %wu, la = %wd, lb = %wd, nlo = %wd, nhi = %wd, first difference at %wd\n",
                         mod.n, la, n, nlo, nhi, i);
            fflush(stdout);
            flint_abort();
        }

        _nmod_vec_clear(a);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
        _nmod_vec_clear(d);
    }

    /* middle products by blocks of 16 or 32 with few outputs (m < len2) or
       many (m > len2), windows partly outside the first operand, n at the
       bound of one block or of the whole sum */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        nn_ptr a, b, c, d;
        slong s, l, la, lb, m, nlo, nhi, i;

        s = 9 + n_randint(state, 24);
        l = s + n_randint(state, 7 * s + 1);
        if (n_randint(state, 2))
        {
            lb = l;
            m = s;
        }
        else
        {
            lb = s;
            m = l;
        }
        la = lb + n_randint(state, 3 * l + 1);
        la = FLINT_MAX(la, m);
        switch (n_randint(state, 4))
        {
            case 0:
                nlo = 0;
                break;
            case 1:
                nlo = la + lb - 1 - m;
                break;
            default:
                nlo = n_randint(state, la + lb - m);
        }
        nhi = nlo + m;
        nmod_init(&mod, _kt_modulus(state, s,
                    n_randint(state, 2) ? ((s + 15) / 16) * 16 : lb, 1));

        a = _nmod_vec_init(la + 16);
        b = _nmod_vec_init(lb + 16);
        c = _nmod_vec_init(m + 1);
        d = _nmod_vec_init(m);
        _kt_randvec(a, la, state, mod.n);
        _kt_randvec(b, lb, state, mod.n);
        for (i = 0; i < 16; i++)
        {
            a[la + i] = UWORD_MAX - i;
            b[lb + i] = UWORD_MAX - i;
        }
        c[m] = 12345;

        _nmod_poly_mulmid_karatsuba(c, a, la, b, lb, nlo, nhi, mod);
        _nmod_poly_mulmid_classical(d, a, la, b, lb, nlo, nhi, mod);

        if (!_nmod_vec_equal(c, d, m) || c[m] != 12345)
        {
            for (i = 0; i < m && c[i] == d[i]; i++) ;
            flint_printf("FAIL (blocks of 16 or 32):\n");
            flint_printf("n = %wu, la = %wd, lb = %wd, nlo = %wd, nhi = %wd, first difference at %wd\n",
                         mod.n, la, lb, nlo, nhi, i);
            fflush(stdout);
            flint_abort();
        }

        _nmod_vec_clear(a);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
        _nmod_vec_clear(d);
    }

    /* the doubles (fp50), forced for any n < 2^50, any window */
    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        nn_ptr a, b, c, d;
        slong la, lb, len, nlo, nhi, i, max;
        ulong n;

        max = n_randint(state, 4) ? 80 : n_randint(state, 4) ? 300 : 1100;
        la = _kt_len(state, max);
        lb = n_randint(state, 4) ? _kt_len(state, max) : la + _kt_len(state, 3 * max);
        if (n_randint(state, 2))
            FLINT_SWAP(slong, la, lb);
        /* operands of the same length 16 b + r, b a power of 2 (the peel
           of the last r coefficients, _kara_peel) */
        if (n_randint(state, 8) == 0)
            la = lb = 16 * (WORD(1) << n_randint(state, 4))
                    + (slong) n_randint(state, 17);
        len = la + lb - 1;

        switch (n_randint(state, 4))
        {
            case 0: nlo = 0; nhi = len; break;
            case 1: nlo = 0; nhi = 1 + n_randint(state, len); break;
            case 2: nlo = FLINT_MIN(la, lb) - 1; nhi = FLINT_MAX(la, lb); break;
            default:
                nlo = n_randint(state, len);
                nhi = nlo + 1 + n_randint(state, len - nlo);
        }

#if FLINT_BITS == 64
        switch (n_randint(state, 4))
        {
            case 0:
                n = (UWORD(1) << 50) - 1 - n_randint(state, 100);
                break;
            case 1:
                n = UWORD(1) << n_randint(state, 50);
                break;
            case 2:
                n = n_randtest_bits(state, 45 + n_randint(state, 6));
                break;
            default:
                n = n_randtest_bits(state, 1 + n_randint(state, 50));
        }
#else
        n = n_randtest_not_zero(state);
#endif
        nmod_init(&mod, FLINT_MAX(n, 1));

        a = _nmod_vec_init(la + 16);
        b = _nmod_vec_init(lb + 16);
        c = _nmod_vec_init(nhi - nlo + 1);
        d = _nmod_vec_init(nhi - nlo);

        _kt_randvec(a, la, state, mod.n);
        _kt_randvec(b, lb, state, mod.n);
        for (i = 0; i < 16; i++)
        {
            a[la + i] = UWORD_MAX - i;
            b[lb + i] = UWORD_MAX - i;
        }
        c[nhi - nlo] = 12345;

        _nmod_poly_mulmid_karatsuba_fp50(c, a, la, b, lb, nlo, nhi, mod);
        _nmod_poly_mulmid_classical(d, a, la, b, lb, nlo, nhi, mod);

        if (!_nmod_vec_equal(c, d, nhi - nlo) || c[nhi - nlo] != 12345)
        {
            for (i = 0; i < nhi - nlo && c[i] == d[i]; i++) ;
            flint_printf("FAIL (fp50):\n");
            flint_printf("n = %wu, la = %wd, lb = %wd, nlo = %wd, nhi = %wd, first difference at %wd\n",
                         mod.n, la, lb, nlo, nhi, i);
            fflush(stdout);
            flint_abort();
        }

        _nmod_vec_clear(a);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
        _nmod_vec_clear(d);
    }

    /* the reduced levels, forced for any n <= 2^30 (n < 2^32 with the
       limbs, where the others run otherwise), any window: n near 2^30, at
       the bound of one word for nodes of 16 to 1024 coefficients (middle
       products: a bit less), a power of 2, any, or for the limbs above
       2^30, near 2^31 (nodes of 32, middle products) and below 2^32 */
    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        nn_ptr a, b, c, d;
        slong la, lb, len, nlo, nhi, i, max;
        ulong n;
        int square;

        max = n_randint(state, 4) ? 80 : n_randint(state, 4) ? 300 : 2100;
        la = _kt_len(state, max);
        lb = n_randint(state, 4) ? _kt_len(state, max) : la + _kt_len(state, 3 * max);
        if (n_randint(state, 2))
            FLINT_SWAP(slong, la, lb);
        /* operands of the same length 16 b + r, b a power of 2 (the peel
           of the last r coefficients, _kara_peel) */
        if (n_randint(state, 8) == 0)
            la = lb = 16 * (WORD(1) << n_randint(state, 4))
                    + (slong) n_randint(state, 17);
        len = la + lb - 1;

        switch (n_randint(state, 5))
        {
            case 0: nlo = 0; nhi = len; break;
            case 1: nlo = 0; nhi = 1 + n_randint(state, len); break;
            case 2: nlo = FLINT_MIN(la, lb) - 1; nhi = FLINT_MAX(la, lb); break;
            case 3:
                nlo = n_randint(state, len);
                nhi = nlo + 1 + _kt_len(state, 48);
                nhi = FLINT_MIN(nhi, len);
                break;
            default:
                nlo = n_randint(state, len);
                nhi = nlo + 1 + n_randint(state, len - nlo);
        }

#if FLINT_BITS == 64
        switch (n_randint(state, 5))
        {
            case 0:
                n = (UWORD(1) << 30) - n_randint(state, 4);
                break;
            case 1:
            {
                slong k = n_randint(state, 7);
                int mid = n_randint(state, 2);

                n = FLINT_MIN((UWORD(1) << (mid ? 31 : 32)) >> k,
                              n_sqrt(UWORD_MAX >> (4 + k)) + 1);
                n = FLINT_MIN(n + n_randint(state, 3) - 1, UWORD(1) << 30);
                break;
            }
            case 2:
                n = UWORD(1) << n_randint(state, 31);
                break;
            case 3:
                switch (n_randint(state, 4))
                {
                    case 0:
                        n = (UWORD(1) << 30) + 1 + n_randint(state, 4);
                        break;
                    case 1:
                        n = (UWORD(1) << 31) - 2 + n_randint(state, 5);
                        break;
                    case 2:
                        n = (UWORD(1) << 32) - 1 - n_randint(state, 4);
                        break;
                    default:
                        n = n_randtest_bits(state, 31 + n_randint(state, 2));
                }
                break;
            default:
                n = n_randtest_bits(state, 1 + n_randint(state, 30));
        }
#else
        n = n_randtest_not_zero(state);
#endif
        nmod_init(&mod, FLINT_MAX(n, 1));

        square = (la == lb && nlo == 0 && n_randint(state, 4) == 0);

        a = _nmod_vec_init(la + 16);
        b = _nmod_vec_init(lb + 16);
        c = _nmod_vec_init(nhi - nlo + 1);
        d = _nmod_vec_init(nhi - nlo);

        _kt_randvec(a, la, state, mod.n);
        _kt_randvec(b, lb, state, mod.n);
        for (i = 0; i < 16; i++)
        {
            a[la + i] = UWORD_MAX - i;
            b[lb + i] = UWORD_MAX - i;
        }
        c[nhi - nlo] = 12345;

        if (square)
        {
            _nmod_poly_mulmid_karatsuba_reduced(c, a, la, a, la, nlo, nhi, mod);
            _nmod_poly_mulmid_classical(d, a, la, a, la, nlo, nhi, mod);
        }
        else
        {
            _nmod_poly_mulmid_karatsuba_reduced(c, a, la, b, lb, nlo, nhi, mod);
            _nmod_poly_mulmid_classical(d, a, la, b, lb, nlo, nhi, mod);
        }

        if (!_nmod_vec_equal(c, d, nhi - nlo) || c[nhi - nlo] != 12345)
        {
            for (i = 0; i < nhi - nlo && c[i] == d[i]; i++) ;
            flint_printf("FAIL (reduced):\n");
            flint_printf("n = %wu, la = %wd, lb = %wd, nlo = %wd, nhi = %wd, square = %d, first difference at %wd\n",
                         mod.n, la, lb, nlo, nhi, square, i);
            fflush(stdout);
            flint_abort();
        }

        _nmod_vec_clear(a);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
        _nmod_vec_clear(d);
    }

    /* IFMA, forced for odd n with 2^11 <= n < 2^52 (else the other
       engines), any window: n near 2^52, near the bounds 2^(53.5 - d) of
       its nodes of 32 2^d coefficients, near 2^26 (leaves in IFMA lo only)
       and 2^11, odd n of 12 to 52 bits, or any n; up to 6 levels above
       the nodes (the outputs reduced again above 8 nodes) */
    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        nn_ptr a, b, c, d;
        slong la, lb, len, nlo, nhi, i, max;
        ulong n;
        int square;

        max = n_randint(state, 4) ? 80 : n_randint(state, 4) ? 300
            : n_randint(state, 4) ? 2100 : 4200;
        la = _kt_len(state, max);
        lb = n_randint(state, 4) ? _kt_len(state, max) : la + _kt_len(state, 3 * max);
        if (n_randint(state, 2))
            FLINT_SWAP(slong, la, lb);
        /* operands of the same length 16 b + r, b a power of 2 (the peel
           of the last r coefficients, _kara_peel) */
        if (n_randint(state, 8) == 0)
            la = lb = 16 * (WORD(1) << n_randint(state, 4))
                    + (slong) n_randint(state, 17);
        len = la + lb - 1;

        switch (n_randint(state, 5))
        {
            case 0: nlo = 0; nhi = len; break;
            case 1: nlo = 0; nhi = 1 + n_randint(state, len); break;
            case 2: nlo = FLINT_MIN(la, lb) - 1; nhi = FLINT_MAX(la, lb); break;
            case 3:
                nlo = n_randint(state, len);
                nhi = nlo + 1 + _kt_len(state, 48);
                nhi = FLINT_MIN(nhi, len);
                break;
            default:
                nlo = n_randint(state, len);
                nhi = nlo + 1 + n_randint(state, len - nlo);
        }

#if FLINT_BITS == 64
        switch (n_randint(state, 6))
        {
            case 0:
                n = (UWORD(1) << 52) - 1 - 2 * n_randint(state, 50);
                break;
            case 1:
                /* 2^31.5 2^(22 - d), d >= 2 */
                n = n_sqrt(UWORD(1) << 63) << (20 - n_randint(state, 11));
                n = (n + n_randint(state, 5) - 2) | 1;
                break;
            case 2:
                n = (UWORD(1) << 26) + 2 * n_randint(state, 8) - 7;
                break;
            case 3:
                n = (UWORD(1) << 11) - 1 + 2 * n_randint(state, 3);
                break;
            case 4:
                n = n_randtest_bits(state, 12 + n_randint(state, 41)) | 1;
                break;
            default:
                n = n_randtest_not_zero(state);
        }
#else
        n = n_randtest_not_zero(state);
#endif
        nmod_init(&mod, n);

        square = (la == lb && nlo == 0 && n_randint(state, 4) == 0);

        a = _nmod_vec_init(la + 16);
        b = _nmod_vec_init(lb + 16);
        c = _nmod_vec_init(nhi - nlo + 1);
        d = _nmod_vec_init(nhi - nlo);

        _kt_randvec(a, la, state, mod.n);
        _kt_randvec(b, lb, state, mod.n);
        for (i = 0; i < 16; i++)
        {
            a[la + i] = UWORD_MAX - i;
            b[lb + i] = UWORD_MAX - i;
        }
        c[nhi - nlo] = 12345;

        if (square)
        {
            _nmod_poly_mulmid_karatsuba_ifma(c, a, la, a, la, nlo, nhi, mod);
            _nmod_poly_mulmid_classical(d, a, la, a, la, nlo, nhi, mod);
        }
        else
        {
            _nmod_poly_mulmid_karatsuba_ifma(c, a, la, b, lb, nlo, nhi, mod);
            _nmod_poly_mulmid_classical(d, a, la, b, lb, nlo, nhi, mod);
        }

        if (!_nmod_vec_equal(c, d, nhi - nlo) || c[nhi - nlo] != 12345)
        {
            for (i = 0; i < nhi - nlo && c[i] == d[i]; i++) ;
            flint_printf("FAIL (ifma):\n");
            flint_printf("n = %wu, la = %wd, lb = %wd, nlo = %wd, nhi = %wd, square = %d, first difference at %wd\n",
                         mod.n, la, lb, nlo, nhi, square, i);
            fflush(stdout);
            flint_abort();
        }

        _nmod_vec_clear(a);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
        _nmod_vec_clear(d);
    }

#if FLINT_BITS == 64
    /* IFMA, deterministic: a middle product of 33 blocks of 32 at the
       largest prime below 2^52 (nodes of 64): one-plane levels, with a row
       of 16 leaves and the reduction above 8 nodes, at any multiplier */
    {
        nmod_t mod;
        slong L = 33 * 32;
        nn_ptr a, b, c, d;

        nmod_init(&mod, UWORD(4503599627370449));
        a = _nmod_vec_init(2 * L - 1);
        b = _nmod_vec_init(L);
        c = _nmod_vec_init(L);
        d = _nmod_vec_init(L);
        _kt_randvec(a, 2 * L - 1, state, mod.n);
        _kt_randvec(b, L, state, mod.n);

        _nmod_poly_mulmid_karatsuba_ifma(c, a, 2 * L - 1, b, L, L - 1,
                                         2 * L - 1, mod);
        _nmod_poly_mulmid_classical(d, a, 2 * L - 1, b, L, L - 1, 2 * L - 1,
                                    mod);

        if (!_nmod_vec_equal(c, d, L))
        {
            flint_printf("FAIL (ifma, 33 blocks below 2^52)\n");
            fflush(stdout);
            flint_abort();
        }

        _nmod_vec_clear(a);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
        _nmod_vec_clear(d);
    }
#endif

#if NMOD_POLY_HAVE_IFMA
    /* the bounds of flint-mparam.h that _nmod_poly_dispatch relies on to
       skip tests for short shapes */
    {
        slong bits;

        for (bits = 1; bits <= 52; bits++)
        {
            if (FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN(bits) < 511
                    || FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_DIRECT(bits) < 256
                    || FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN(bits) < 25
                    || FLINT_NMOD_POLY_IFMA_KARA_MID_MIN_LEN(bits) < 25
                    || (FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN(bits) != 0
                        && FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN(bits) < 64))
            {
                flint_printf("FAIL (flint-mparam.h bounds at %wd bits)\n",
                             bits);
                fflush(stdout);
                flint_abort();
            }
        }
    }
#endif

    /* the dispatchers, against the classical algorithm, for every bit size
       (the IFMA kernel above 50 bits), often at the moduli where the rules
       change */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        nn_ptr a, b, c, d;
        slong la, lb, n, nlo, nhi, kind;

        if (n_randint(state, 2))
            nmod_init(&mod, _kt_rule_modulus(state, FLINT_BITS));
        else
            nmod_init(&mod, n_randtest_bits(state,
                                    2 + n_randint(state, FLINT_BITS - 1)));

        lb = 4 + n_randint(state, n_randint(state, 2) ? 60 : 600);
        la = lb + (n_randint(state, 2) ? n_randint(state, 4) : n_randint(state, 3 * lb));
        kind = n_randint(state, 4);

        a = _nmod_vec_init(la);
        b = _nmod_vec_init(lb);
        c = _nmod_vec_init(la + lb);
        d = _nmod_vec_init(la + lb);

        _kt_randvec(a, la, state, mod.n);
        _kt_randvec(b, lb, state, mod.n);

        if (kind == 0)
        {
            _nmod_poly_mul(c, a, la, b, lb, mod);
            _nmod_poly_mul_classical(d, a, la, b, lb, mod);
            n = la + lb - 1;
        }
        else if (kind == 1)
        {
            n = 1 + n_randint(state, la + lb - 1);
            _nmod_poly_mullow(c, a, la, b, lb, n, mod);
            _nmod_poly_mullow_classical(d, a, la, b, lb, n, mod);
        }
        else if (kind == 2)
        {
            _nmod_poly_mul(c, b, lb, b, lb, mod);
            _nmod_poly_mul_classical(d, b, lb, b, lb, mod);
            n = 2 * lb - 1;
        }
        else
        {
            nlo = n_randint(state, la + lb - 1);
            nhi = nlo + 1 + n_randint(state, la + lb - 1 - nlo);
            _nmod_poly_mulmid(c, a, la, b, lb, nlo, nhi, mod);
            _nmod_poly_mulmid_classical(d, a, la, b, lb, nlo, nhi, mod);
            n = nhi - nlo;
        }

        if (!_nmod_vec_equal(c, d, n))
        {
            flint_printf("FAIL (dispatch):\n");
            flint_printf("n = %wu, la = %wd, lb = %wd, kind = %wd\n", mod.n, la, lb, kind);
            fflush(stdout);
            flint_abort();
        }

        _nmod_vec_clear(a);
        _nmod_vec_clear(b);
        _nmod_vec_clear(c);
        _nmod_vec_clear(d);
    }

#if NMOD_POLY_HAVE_KARATSUBA
    /* _nmod_poly_karatsuba_in_range, checked before the rule, never declines
       what the rule takes */
    for (iter = 0; iter < 10000 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        slong len1, len2, m;
        int kind = n_randint(state, 4);

        nmod_init(&mod, _kt_rule_modulus(state,
                                         NMOD_POLY_HAVE_IFMA ? 52 : 50));
        len2 = 8 + n_randint(state, n_randint(state, 2) ? 40 : 600);
        len1 = (kind == _NMOD_POLY_KIND_SQR) ? len2
             : len2 + (slong) n_randint(state, 4 * len2);
        if (kind == _NMOD_POLY_KIND_MUL || kind == _NMOD_POLY_KIND_SQR)
            m = len1 + len2 - 1;
        else if (kind == _NMOD_POLY_KIND_LOW)
            m = 8 + n_randint(state, len1 + len2 - 9);
        else
            m = 8 + n_randint(state, 4 * len2);

        if (_nmod_poly_want_karatsuba(len1, len2, m, kind, mod.n)
                && !_nmod_poly_karatsuba_in_range(len2, m, kind, NMOD_BITS(mod)))
        {
            flint_printf("FAIL (in range):\n");
            flint_printf("n = %wu, len1 = %wd, len2 = %wd, m = %wd, kind = %d\n",
                         mod.n, len1, len2, m, kind);
            fflush(stdout);
            flint_abort();
        }
    }
#endif

    /* _nmod_poly_dispatch, from the bit size of n, agrees with the choice
       from n of the functions out of line where it decides */
    for (iter = 0; iter < 20000 * flint_test_multiplier(); iter++)
    {
        nmod_t mod;
        slong len1, len2, m, bits;
        int kind = n_randint(state, 4), d, e;

        nmod_init(&mod, _kt_rule_modulus(state, FLINT_BITS));
        bits = NMOD_BITS(mod);
        len2 = 1 + n_randint(state, n_randint(state, 2) ? 64 : 1100);
        len1 = (kind == _NMOD_POLY_KIND_SQR) ? len2
             : len2 + (slong) (n_randint(state, 2) ? n_randint(state, 4)
                                           : n_randint(state, 4 * len2));
        if (kind == _NMOD_POLY_KIND_LOW && len2 < 2)
            kind = _NMOD_POLY_KIND_MUL;
        if (kind == _NMOD_POLY_KIND_MUL || kind == _NMOD_POLY_KIND_SQR)
            m = len1 + len2 - 1;
        else if (kind == _NMOD_POLY_KIND_LOW)
            m = len1 + n_randint(state, len2 - 1);
        else
            m = 6 + n_randint(state, FLINT_MAX(1, len1 + len2 - 7));

        d = _nmod_poly_dispatch(len1, len2, m, kind, bits);

        e = _nmod_poly_dispatch_n(len1, len2, m, kind, mod);

        if (d != _NMOD_POLY_DISPATCH_BY_N && d != e)
        {
            flint_printf("FAIL (dispatch from the bit size):\n");
            flint_printf("n = %wu, len1 = %wd, len2 = %wd, m = %wd, kind = %d, %d instead of %d\n",
                         mod.n, len1, len2, m, kind, d, e);
            fflush(stdout);
            flint_abort();
        }
    }

    /* the same, exhaustively for short lengths at the moduli where the
       rules change */
    {
        ulong ns[20];
        slong nn = 0, in, len1, len2, m, j;
        int kind, d, e;

        ns[nn++] = 2;
        ns[nn++] = UWORD(1) << 20;
        ns[nn++] = (UWORD(1) << 30) - 1;
        ns[nn++] = UWORD(1) << 30;
#if FLINT_BITS == 64
        /* one word for 32 and 64 coefficients */
        ns[nn++] = UWORD(759250125);
        ns[nn++] = UWORD(759250126);
        ns[nn++] = UWORD(1) << 29;
        ns[nn++] = (UWORD(1) << 29) + 1;
        ns[nn++] = UWORD(1515531528);
        ns[nn++] = UWORD(1515531529);
        /* the limbs: nodes of 32 up to 2^31, middle products below */
        ns[nn++] = (UWORD(1) << 31) - 1;
        ns[nn++] = UWORD(1) << 31;
        ns[nn++] = (UWORD(1) << 32) - 1;
        ns[nn++] = (UWORD(1) << 32) + 1;
        ns[nn++] = UWORD(1108307720798209);
        ns[nn++] = (UWORD(1) << 50) - 1;
        ns[nn++] = UWORD(1) << 52;
        ns[nn++] = (UWORD(1) << 52) + 1;
        ns[nn++] = UWORD_MAX;
#endif

        for (in = 0; in < nn; in++)
        {
            nmod_t mod;

            nmod_init(&mod, ns[in]);

            for (len2 = 1; len2 <= 40; len2++)
            for (j = 0; j < 4; j++)
            for (kind = 0; kind < 4; kind++)
            {
                len1 = (kind == _NMOD_POLY_KIND_SQR) ? len2
                     : (j == 0) ? len2 : (j == 1) ? len2 + 3
                     : (j == 2) ? 2 * len2 + 1 : 4 * len2;

                for (m = 1; m <= len1 + len2 - 1; m++)
                {
                    if ((kind == _NMOD_POLY_KIND_MUL
                            || kind == _NMOD_POLY_KIND_SQR)
                            && m != len1 + len2 - 1)
                        continue;
                    if (kind == _NMOD_POLY_KIND_LOW
                            && (m < len1 || m == len1 + len2 - 1))
                        continue;

                    d = _nmod_poly_dispatch(len1, len2, m, kind, NMOD_BITS(mod));
                    e = _nmod_poly_dispatch_n(len1, len2, m, kind, mod);

                    if (d != _NMOD_POLY_DISPATCH_BY_N && d != e)
                    {
                        flint_printf("FAIL (dispatch from the bit size, boundary moduli):\n");
                        flint_printf("n = %wu, len1 = %wd, len2 = %wd, m = %wd, kind = %d, %d instead of %d\n",
                                     mod.n, len1, len2, m, kind, d, e);
                        fflush(stdout);
                        flint_abort();
                    }
                }
            }
        }
    }

    /* the same for the lengths where the rules of IFMA's Karatsuba switch
       (blocks of 25 to 300 coefficients), on a sample of shapes: balanced,
       with a short or a long last block, unbalanced; low products of three
       lengths; middle products of four output counts, trimmed
       (len1 = len2 + m - 1) */
    {
        const ulong ns[] = { UWORD(2049), UWORD(67108859), UWORD(268435459),
                             UWORD(536870923), UWORD(1) << 28,
#if FLINT_BITS == 64
                             UWORD(1515531529), UWORD(1108307720798209),
                             UWORD(4503599627370449)
#else
                             UWORD(1) << 30
#endif
                           };
        slong in, l, len1, len2, m, i, j;
        int kind, d, e;

        for (in = 0; in < (slong) (sizeof(ns) / sizeof(ulong)); in++)
        {
            nmod_t mod;

            nmod_init(&mod, ns[in]);

            for (len2 = 25; len2 <= 300; len2++)
            for (kind = 0; kind < 4; kind++)
            for (i = 0; i < 5; i++)
            for (j = 0; j < 4; j++)
            {
                /* the longer operand, or the outputs of a middle product */
                l = (i == 0) ? len2 : (i == 1) ? len2 + 3
                  : (i == 2) ? len2 + len2 / 2 : (i == 3) ? 2 * len2 + 1
                  : 4 * len2 + 5;

                if (kind == _NMOD_POLY_KIND_MUL || kind == _NMOD_POLY_KIND_SQR)
                {
                    if (j > 0 || (kind == _NMOD_POLY_KIND_SQR && i > 0))
                        continue;
                    len1 = l;
                    m = len1 + len2 - 1;
                }
                else if (kind == _NMOD_POLY_KIND_LOW)
                {
                    if (j > 2)
                        continue;
                    len1 = l;
                    m = (j == 0) ? len1 : (j == 1) ? len1 + len2 / 2
                      : len1 + len2 - 2;
                }
                else
                {
                    if (i > 0 && j < 3)
                        continue;
                    m = (j == 0) ? len2 / 4 : (j == 1) ? len2 / 2
                      : (j == 2) ? len2 - 1 : l;
                    len1 = len2 + m - 1;
                }

                d = _nmod_poly_dispatch(len1, len2, m, kind, NMOD_BITS(mod));
                e = _nmod_poly_dispatch_n(len1, len2, m, kind, mod);

                if (d != _NMOD_POLY_DISPATCH_BY_N && d != e)
                {
                    flint_printf("FAIL (dispatch from the bit size, IFMA's rules):\n");
                    flint_printf("n = %wu, len1 = %wd, len2 = %wd, m = %wd, kind = %d, %d instead of %d\n",
                                 mod.n, len1, len2, m, kind, d, e);
                    fflush(stdout);
                    flint_abort();
                }
            }
        }
    }

    TEST_FUNCTION_END(state);
}
