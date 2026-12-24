/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "flint.h"
#include "mpn_extras.h"
#include "thread_support.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "fmpz_poly/impl.h"
#if FLINT_HAVE_FFT_SMALL
#include "fft_small.h"
#endif

/*
    Middle products of polynomials whose coefficient sizes differ greatly:
    a "small" operand S with coefficients of sb bits and a "large" operand
    L with coefficients of lb >> sb bits.

    Kronecker substitution pads every coefficient of both operands to the
    size of an output coefficient, about lb bits, and computes one huge
    integer product. Instead, the coefficients of L are split into chunks
    of Bl limbs, L = sum_c L_c 2^(64 Bl c), and S L = sum_c 2^(64 Bl c) S L_c,
    where each S L_c is a Kronecker product with fields of about
    64 Bl + sb + log2(len) bits. S is packed and transformed once for all
    chunks. The number of limbs through the FFT is about the same as for
    one Kronecker product, but the products are of a size at which
    fft_small runs about twice as fast per limb, and one forward transform
    in three is saved.

    Signs are handled by offsets, so that all fields are unsigned and
    exact and the chunk products can be added into the output with plain
    limb additions: S' = S + D with D = 2^sb (only if S has a negative
    coefficient) and L' = L + E with E = 2^(64 nl - 1) (only if L has a
    negative coefficient; L' is then the two's complement of L in nl limbs
    with the top bit flipped). The offsets are removed at the end:

        (S'L')_k = (SL)_k + D WL_k + E WS_k + D E N_k

    where WL_k and WS_k are the sums of the coefficients of L and S that
    meet in output k, and N_k is the number of such pairs.
*/

/* number of pairs a + b = k with 0 <= a < lenS, 0 <= b < lenL */
static slong
_split_count(slong k, slong lenS, slong lenL)
{
    slong lo = FLINT_MAX(0, k - lenL + 1), hi = FLINT_MIN(k, lenS - 1);
    return hi - lo + 1;
}

typedef struct
{
    nn_srcptr x;            /* packed S' */
    nn_srcptr Lp;           /* limbs of L', nl per coefficient */
    slong lenS, lenL, nl, Bl, bs, xn, yn, nlo, nhi, accn, nch, nworkers;
    nn_ptr * accs;          /* accumulators of each worker */
#if FLINT_HAVE_FFT_SMALL
    const fft_small_mpn_mul_precomp_struct * P;
#endif
}
_split_arg_struct;

/* the chunk products of one worker (a contiguous range of chunks) */
static void
_split_worker(slong w, void * varg)
{
    _split_arg_struct * A = (_split_arg_struct *) varg;
    slong c0 = (A->nch * w) / A->nworkers;
    slong c1 = (A->nch * (w + 1)) / A->nworkers;
    slong i, c, k, bs = A->bs, Bl = A->Bl, nl = A->nl, accn = A->accn;
    nn_ptr y, z, acc;

    acc = A->accs[w] = flint_calloc((A->nhi - A->nlo) * accn, sizeof(ulong));
    y = flint_malloc(A->yn * sizeof(ulong));
    z = flint_malloc((A->xn + A->yn) * sizeof(ulong));

    for (c = c0; c < c1; c++)
    {
        slong cl = FLINT_MIN(Bl, nl - c * Bl);

        for (i = 0; i < A->lenL; i++)
        {
            flint_mpn_copyi(y + i * bs, A->Lp + i * nl + c * Bl, cl);
            flint_mpn_zero(y + i * bs + cl, bs - cl);
        }

#if FLINT_HAVE_FFT_SMALL
        if (A->P != NULL)
            _fft_small_mpn_mul_precomp(z, A->P, y, A->yn);
        else
#endif
        if (A->xn >= A->yn)
            flint_mpn_mul(z, A->x, A->xn, y, A->yn);
        else
            flint_mpn_mul(z, y, A->yn, A->x, A->xn);

        /* the fields are exact and unsigned: add slot k at limb c Bl */
        for (k = A->nlo; k < A->nhi; k++)
        {
            nn_ptr d = acc + (k - A->nlo) * accn + c * Bl;
            slong rem = accn - c * Bl - bs;
            ulong cy = mpn_add_n(d, d, z + k * bs, bs);

            if (cy && rem > 0)
                mpn_add_1(d + bs, d + bs, rem, cy);
        }
    }

    flint_free(y);
    flint_free(z);
}

void
_fmpz_poly_mulmid_split_bits(fmpz * res,
    const fmpz * S, slong lenS, slong sbits,
    const fmpz * L, slong lenL, slong lbits,
    slong nlo, slong nhi, slong chunk_limbs)
{
    int sneg = sbits < 0, lneg = lbits < 0;
    slong sb0 = FLINT_ABS(sbits), lb = FLINT_ABS(lbits);
    slong sb, nl, nch, Bl, lgm, bs, xn, yn, m, accn, i, k, w, nworkers;
    fmpz * Sp;
    nn_ptr Lp, x, acc;
    fmpz_t t;
    _split_arg_struct A;
#if FLINT_HAVE_FFT_SMALL
    fft_small_mpn_mul_precomp_t P;
#endif

    FLINT_ASSERT(lenS >= 1 && lenL >= 1);
    FLINT_ASSERT(0 <= nlo && nlo < nhi && nhi <= lenS + lenL - 1);

    m = nhi - nlo;

    if (sb0 == 0 || lb == 0)
    {
        _fmpz_vec_zero(res, m);
        return;
    }

    /* S' = S + D, D = 2^sb0 if S has a negative coefficient */
    sb = sb0 + sneg;
    Sp = _fmpz_vec_init(lenS);
    if (sneg)
    {
        fmpz_init(t);
        fmpz_one(t);
        fmpz_mul_2exp(t, t, sb0);
        for (i = 0; i < lenS; i++)
            fmpz_add(Sp + i, S + i, t);
        fmpz_clear(t);
    }
    else
    {
        _fmpz_vec_set(Sp, S, lenS);
    }

    /* L' = L + E in nl limbs, E = 2^(64 nl - 1) if L has a negative
       coefficient (|L_b| < 2^lb <= E) */
    nl = (lb + lneg + FLINT_BITS - 1) / FLINT_BITS;
    Lp = flint_malloc(lenL * nl * sizeof(ulong));
    for (i = 0; i < lenL; i++)
    {
        if (lneg)
        {
            fmpz_get_signed_ui_array(Lp + i * nl, nl, L + i);
            Lp[i * nl + nl - 1] ^= UWORD(1) << (FLINT_BITS - 1);
        }
        else
        {
            fmpz_get_ui_array(Lp + i * nl, nl, L + i);
        }
    }

    /* balanced chunks of at most chunk_limbs limbs */
    Bl = FLINT_MAX(chunk_limbs, 1);
    nch = (nl + Bl - 1) / Bl;
    Bl = (nl + nch - 1) / nch;

    /* fields: S'_a (L'_c)_b summed over at most min(lenS, lenL) pairs,
       below 2^(64 Bl + sb + lgm) */
    lgm = FLINT_BIT_COUNT(FLINT_MIN(lenS, lenL));
    bs = (FLINT_BITS * Bl + sb + lgm + FLINT_BITS - 1) / FLINT_BITS;
    xn = lenS * bs;
    yn = lenL * bs;

    x = flint_calloc(xn, sizeof(ulong));
    _fmpz_poly_bit_pack(x, Sp, lenS, FLINT_BITS * bs, 0);

    /* the accumulated values are below 2^(64 nl + sb + lgm) */
    accn = (nch - 1) * Bl + bs + 1;

    /* The chunk products are independent: with several threads each
       worker takes a contiguous range of chunks with its own accumulators.
       Products of 2^17 limbs or more are threaded inside fft_small, which
       measured better than threads over the chunks; tiny problems stay
       serial. */
    nworkers = FLINT_MIN(flint_get_num_threads(), nch);
    if (xn + yn >= (WORD(1) << 17) || (double) (xn + yn) * nch < 50000.0)
        nworkers = 1;

    A.x = x;
    A.Lp = Lp;
    A.lenS = lenS;
    A.lenL = lenL;
    A.nl = nl;
    A.Bl = Bl;
    A.bs = bs;
    A.xn = xn;
    A.yn = yn;
    A.nlo = nlo;
    A.nhi = nhi;
    A.accn = accn;
    A.nch = nch;
    A.nworkers = nworkers;
    A.accs = flint_calloc(nworkers, sizeof(nn_ptr));
#if FLINT_HAVE_FFT_SMALL
    A.P = NULL;
    if (nch > 1)
    {
        _fft_small_mpn_mul_precomp_init(P, x, xn, yn, NULL);
        A.P = P;
    }
#endif

    if (nworkers == 1)
        _split_worker(0, &A);
    else
        flint_parallel_do(_split_worker, &A, nworkers, nworkers,
                          FLINT_PARALLEL_UNIFORM);

#if FLINT_HAVE_FFT_SMALL
    if (nch > 1)
        _fft_small_mpn_mul_precomp_clear(P);
#endif

    /* partial sums are nonnegative and bounded by the total: no overflow */
    acc = A.accs[0];
    for (w = 1; w < nworkers; w++)
    {
        for (k = 0; k < m; k++)
            mpn_add_n(acc + k * accn, acc + k * accn, A.accs[w] + k * accn, accn);
        flint_free(A.accs[w]);
    }
    flint_free(A.accs);
    flint_free(x);
    flint_free(Lp);
    _fmpz_vec_clear(Sp, lenS);

    if (!sneg && !lneg)
    {
        for (k = 0; k < m; k++)
            fmpz_set_ui_array(res + k, acc + k * accn, accn);
    }
    else
    {
        /* C_k = (S'L')_k - D WL_k - E WS_k - D E N_k, with prefix sums
           PS[j] = sum_(a < j) S_a and PL[j - b0] = sum_(b0 <= b < j) L_b;
           the outputs [nlo, nhi) involve L_b for b in [b0, b1) only */
        fmpz * PS = NULL, * PL = NULL;
        slong eL = FLINT_BITS * nl - 1;
        slong b0 = FLINT_MAX(0, nlo - lenS + 1), b1 = FLINT_MIN(nhi, lenL);

        fmpz_init(t);

        if (lneg)
        {
            PS = _fmpz_vec_init(lenS + 1);
            for (i = 0; i < lenS; i++)
                fmpz_add(PS + i + 1, PS + i, S + i);
        }

        if (sneg)
        {
            PL = _fmpz_vec_init(b1 - b0 + 1);
            for (i = b0; i < b1; i++)
                fmpz_add(PL + i - b0 + 1, PL + i - b0, L + i);
        }

        for (k = nlo; k < nhi; k++)
        {
            slong alo = FLINT_MAX(0, k - lenL + 1), ahi = FLINT_MIN(k, lenS - 1);
            slong blo = FLINT_MAX(0, k - lenS + 1), bhi = FLINT_MIN(k, lenL - 1);
            fmpz * r = res + k - nlo;

            fmpz_set_ui_array(r, acc + (k - nlo) * accn, accn);

            if (sneg)
            {
                fmpz_sub(t, PL + bhi + 1 - b0, PL + blo - b0);
                fmpz_mul_2exp(t, t, sb0);
                fmpz_sub(r, r, t);
            }

            if (lneg)
            {
                fmpz_sub(t, PS + ahi + 1, PS + alo);
                fmpz_mul_2exp(t, t, eL);
                fmpz_sub(r, r, t);
            }

            if (sneg && lneg)
            {
                fmpz_set_si(t, _split_count(k, lenS, lenL));
                fmpz_mul_2exp(t, t, sb0 + eL);
                fmpz_sub(r, r, t);
            }
        }

        if (PS != NULL)
            _fmpz_vec_clear(PS, lenS + 1);
        if (PL != NULL)
            _fmpz_vec_clear(PL, b1 - b0 + 1);
        fmpz_clear(t);
    }

    flint_free(acc);
}

/*
    Fitted to sweeps of about 2000 shapes on two x86-64 machines (lengths
    8 to 2048, coefficients of 32 to 4000 against 10^4 to 10^6 bits, full
    products, low products and middle windows, one and two threads). The
    branches follow what _fmpz_poly_mulmid would do otherwise:

    - Windows of at least half the product pass. Windows of a quarter to
      a half need lbits >= 60000, sbits <= 500 and lmin >= 12, since the
      chunk products are full products. Narrower windows decline.

    - Kronecker-type methods (SS, fft_small, KS), used for lmin >= 80 or
      for balanced lengths (lmax <= 2 lmin) with sbits > 320: the split
      wins once lbits spans four chunks. Partial windows of short
      operands with sbits > 1000 stay with the transform-space classical
      multiplication.

    - Classical or packed-limb products otherwise: their cost grows like
      lmin (sbits + 128) times the window, the split's does not.
      Threshold on lmin (sbits + 128) (nhi - nlo) / (lenS + lenL - 1):
      10000 when the operand with the short coefficients is the longer one
      (its transform is shared by the chunks), 12000 when it is the shorter
      one, 24000 for balanced lengths.
*/
int
_fmpz_poly_mulmid_split_use(slong lenS, slong lenL, slong sbits, slong lbits,
    slong nlo, slong nhi)
{
    slong cb, lmin, lmax, m, n;
    double T;

    lmin = FLINT_MIN(lenS, lenL);
    lmax = FLINT_MAX(lenS, lenL);
    m = nhi - nlo;
    n = lenS + lenL - 1;

    if (lmin < 8)
        return 0;

    if (2 * m < n && (4 * m < n || lbits < 60000 || sbits > 500 || lmin < 12))
        return 0;

    cb = _fmpz_poly_mulmid_split_chunk_bits(sbits);

    if (lmin >= 80 || (sbits > 320 && lmax <= 2 * lmin))
    {
        if (lmin < 80 && m < n && sbits > 1000)
            return 0;
        return lbits >= 4 * cb;
    }

    if (lmax <= 2 * lmin)
        T = 24000.0;
    else
        T = (lenS > lenL) ? 10000.0 : 12000.0;

    return lbits >= cb && (double) lmin * (sbits + 128) * m >= T * n;
}

void
_fmpz_poly_mulmid_split(fmpz * res, const fmpz * poly1, slong len1,
    const fmpz * poly2, slong len2, slong nlo, slong nhi)
{
    slong sbits1, sbits2, nlo2;

    FLINT_ASSERT(len1 >= 1 && len2 >= 1);
    FLINT_ASSERT(0 <= nlo && nlo < nhi && nhi <= len1 + len2 - 1);

    /* low and high truncation of the inputs */
    len1 = FLINT_MIN(len1, nhi);
    len2 = FLINT_MIN(len2, nhi);
    nlo2 = (len1 + len2 - 1) - nlo;
    if (len1 > nlo2)
    {
        slong trunc = len1 - nlo2;
        poly1 += trunc; len1 -= trunc; nlo -= trunc; nhi -= trunc;
    }
    if (len2 > nlo2)
    {
        slong trunc = len2 - nlo2;
        poly2 += trunc; len2 -= trunc; nlo -= trunc; nhi -= trunc;
    }

    sbits1 = _fmpz_vec_max_bits(poly1, len1);
    sbits2 = _fmpz_vec_max_bits(poly2, len2);

    /* split the operand with the larger coefficients */
    if (FLINT_ABS(sbits1) > FLINT_ABS(sbits2))
    {
        FLINT_SWAP(const fmpz *, poly1, poly2);
        FLINT_SWAP(slong, len1, len2);
        FLINT_SWAP(slong, sbits1, sbits2);
    }

    _fmpz_poly_mulmid_split_bits(res, poly1, len1, sbits1, poly2, len2, sbits2,
        nlo, nhi, _fmpz_poly_mulmid_split_chunk_limbs(FLINT_ABS(sbits1)));
}

void
fmpz_poly_mulmid_split(fmpz_poly_t res, const fmpz_poly_t poly1,
    const fmpz_poly_t poly2, slong nlo, slong nhi)
{
    slong len1 = poly1->length, len2 = poly2->length;

    FLINT_ASSERT(nlo >= 0);
    FLINT_ASSERT(nhi >= 0);

    if (len1 == 0 || len2 == 0 || nlo >= FLINT_MIN(nhi, len1 + len2 - 1))
    {
        fmpz_poly_zero(res);
        return;
    }

    nhi = FLINT_MIN(nhi, len1 + len2 - 1);

    if (res == poly1 || res == poly2)
    {
        fmpz_poly_t t;
        fmpz_poly_init2(t, nhi - nlo);
        fmpz_poly_mulmid_split(t, poly1, poly2, nlo, nhi);
        fmpz_poly_swap(res, t);
        fmpz_poly_clear(t);
        return;
    }

    fmpz_poly_fit_length(res, nhi - nlo);
    _fmpz_poly_mulmid_split(res->coeffs, poly1->coeffs, len1,
                            poly2->coeffs, len2, nlo, nhi);
    _fmpz_poly_set_length(res, nhi - nlo);
    _fmpz_poly_normalise(res);
}
