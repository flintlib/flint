/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdint.h>
#include "fmpz.h"
//#include "fmpq.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "gr.h"
#include "gr_generic.h"
#include "gr_poly.h"
#include "gr_mat.h"

#define NMOD8_CTX_REF(ring_ctx) (((nmod_t *)((ring_ctx))))
#define NMOD8_CTX(ring_ctx) (*NMOD8_CTX_REF(ring_ctx))

typedef uint8_t nmod8_t[1];

static int
nmod8_ctx_write(gr_stream_t out, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    status |= gr_stream_write(out, "Integers mod ");
    status |= gr_stream_write_ui(out, NMOD8_CTX(ctx).n);
    status |= gr_stream_write(out, " (nmod8)");
    return status;
}

/* the context has the layout of _gr_nmod_ctx_struct (see nmod.h): as for
   nmod, a primality flag set with gr_ctx_set_is_field is used if known;
   otherwise the modulus is tested with n_is_prime on each call */
#define NMOD8_IS_PRIME(ring_ctx) NMOD_IS_PRIME(ring_ctx)

static truth_t
nmod8_ctx_is_field(const gr_ctx_t ctx)
{
    if (NMOD8_IS_PRIME(ctx) != T_UNKNOWN)
        return NMOD8_IS_PRIME(ctx);

    return n_is_prime(NMOD8_CTX(ctx).n) ? T_TRUE : T_FALSE;
}

static int
nmod8_ctx_set_is_field(gr_ctx_t ctx, truth_t is_field)
{
    NMOD8_IS_PRIME(ctx) = is_field;
    return GR_SUCCESS;
}

static void
nmod8_init(nmod8_t x, const gr_ctx_t ctx)
{
    x[0] = 0;
}

static void
nmod8_clear(nmod8_t x, const gr_ctx_t ctx)
{
}

static void
nmod8_swap(nmod8_t x, nmod8_t y, const gr_ctx_t ctx)
{
    nmod8_t t;
    *t = *x;
    *x = *y;
    *y = *t;
}

static void
nmod8_set_shallow(nmod8_t res, const nmod8_t x, const gr_ctx_t ctx)
{
    *res = *x;
}

static int
nmod8_randtest(nmod8_t res, flint_rand_t state, const gr_ctx_t ctx)
{
    res[0] = n_randtest(state) % NMOD8_CTX(ctx).n;
    return GR_SUCCESS;
}

static int
nmod8_write(gr_stream_t out, const nmod8_t x, const gr_ctx_t ctx)
{
    return gr_stream_write_ui(out, x[0]);
}

static int
nmod8_zero(nmod8_t x, const gr_ctx_t ctx)
{
    x[0] = 0;
    return GR_SUCCESS;
}

static int
nmod8_one(nmod8_t x, const gr_ctx_t ctx)
{
    x[0] = (NMOD8_CTX(ctx).n != 1);
    return GR_SUCCESS;
}

static int
nmod8_set_si(nmod8_t res, slong v, const gr_ctx_t ctx)
{
    ulong t;
    nmod_t mod = NMOD8_CTX(ctx);
    t = FLINT_UABS(v);
    NMOD_RED(t, t, mod);
    if (v < 0)
        t = nmod_neg(t, mod);
    res[0] = t;
    return GR_SUCCESS;
}

static int
nmod8_set_ui(nmod8_t res, ulong v, const gr_ctx_t ctx)
{
    ulong t;
    nmod_t mod = NMOD8_CTX(ctx);
    NMOD_RED(t, v, mod);
    res[0] = t;
    return GR_SUCCESS;
}

static int
nmod8_set_fmpz(nmod8_t res, const fmpz_t v, const gr_ctx_t ctx)
{
    nmod_t mod = NMOD8_CTX(ctx);
    res[0] = fmpz_get_nmod(v, mod);
    return GR_SUCCESS;
}

static truth_t
nmod8_is_zero(const nmod8_t x, const gr_ctx_t ctx)
{
    return (x[0] == 0) ? T_TRUE : T_FALSE;
}

static truth_t
nmod8_is_one(const nmod8_t x, const gr_ctx_t ctx)
{
    return (x[0] == (NMOD8_CTX(ctx).n != 1)) ? T_TRUE : T_FALSE;
}

static truth_t
nmod8_is_neg_one(const nmod8_t x, const gr_ctx_t ctx)
{
    return (x[0] == NMOD8_CTX(ctx).n - 1) ? T_TRUE : T_FALSE;
}

static truth_t
nmod8_equal(const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    return (x[0] == y[0]) ? T_TRUE : T_FALSE;
}

static int
nmod8_set(nmod8_t res, const nmod8_t x, const gr_ctx_t ctx)
{
    res[0] = x[0];
    return GR_SUCCESS;
}

static int
nmod8_neg(nmod8_t res, const nmod8_t x, const gr_ctx_t ctx)
{
    res[0] = nmod_neg(x[0], NMOD8_CTX(ctx));
    return GR_SUCCESS;
}

static int
nmod8_add(nmod8_t res, const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    res[0] = nmod_add(x[0], y[0], NMOD8_CTX(ctx));
    return GR_SUCCESS;
}

static int
nmod8_add_si(nmod8_t res, const nmod8_t x, slong y, const gr_ctx_t ctx)
{
    nmod8_t t;
    nmod8_set_si(t, y, ctx);
    return nmod8_add(res, x, t, ctx);
}

static int
nmod8_sub(nmod8_t res, const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    res[0] = nmod_sub(x[0], y[0], NMOD8_CTX(ctx));
    return GR_SUCCESS;
}

static int
nmod8_mul(nmod8_t res, const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    res[0] = nmod_mul(x[0], y[0], NMOD8_CTX(ctx));
    return GR_SUCCESS;
}

static int
nmod8_mul_si(nmod8_t res, const nmod8_t x, slong y, const gr_ctx_t ctx)
{
    nmod8_t t;
    nmod8_set_si(t, y, ctx);
    return nmod8_mul(res, x, t, ctx);
}

static int
nmod8_addmul(nmod8_t res, const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    ulong r = res[0];
    NMOD_ADDMUL(r, x[0], y[0], NMOD8_CTX(ctx));
    res[0] = r;
    return GR_SUCCESS;
}

static int
nmod8_submul(nmod8_t res, const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    ulong r = res[0];
    ulong t = nmod_neg(y[0], NMOD8_CTX(ctx));
    NMOD_ADDMUL(r, x[0], t, NMOD8_CTX(ctx));
    res[0] = r;
    return GR_SUCCESS;
}

static int
nmod8_mul_two(nmod8_t res, const nmod8_t x, const gr_ctx_t ctx)
{
    return nmod8_add(res, x, x, ctx);
}

static int
nmod8_sqr(nmod8_t res, const nmod8_t x, const gr_ctx_t ctx)
{
    return nmod8_mul(res, x, x, ctx);
}

static int
nmod8_inv(nmod8_t res, const nmod8_t x, const gr_ctx_t ctx)
{
    ulong r, g;

    /* todo: also handle -1 fast? */
    if (x[0] == 1)
    {
        res[0] = x[0];
        return GR_SUCCESS;
    }

    g = n_gcdinv(&r, x[0], NMOD8_CTX(ctx).n);
    if (g == 1)
    {
        res[0] = r;
        return GR_SUCCESS;
    }
    else
    {
        res[0] = 0;
        return GR_DOMAIN;
    }
}

static int
nmod8_div(nmod8_t res, const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    nmod8_t t;
    int status;

    status = nmod8_inv(t, y, ctx);

    if (status == GR_SUCCESS)
        nmod8_mul(res, x, t, ctx);

    return status;
}

static int
nmod8_div_si(nmod8_t res, const nmod8_t x, slong y, const gr_ctx_t ctx)
{
    nmod8_t t;
    nmod8_set_si(t, y, ctx);
    return nmod8_div(res, x, t, ctx);
}

static int
nmod8_div_ui(nmod8_t res, const nmod8_t x, ulong y, const gr_ctx_t ctx)
{
    nmod8_t t;
    nmod8_set_ui(t, y, ctx);
    return nmod8_div(res, x, t, ctx);
}

static int
nmod8_div_fmpz(nmod8_t res, const nmod8_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    nmod8_t t;
    nmod8_set_fmpz(t, y, ctx);
    return nmod8_div(res, x, t, ctx);
}

static truth_t
nmod8_is_invertible(const nmod8_t x, const gr_ctx_t ctx)
{
    ulong r, g;
    g = n_gcdinv(&r, x[0], NMOD8_CTX(ctx).n);
    return (g == 1) ? T_TRUE : T_FALSE;
}

static truth_t
nmod8_divides(const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    ulong t;
    return nmod_divides(&t, y[0], x[0], NMOD8_CTX(ctx)) ? T_TRUE : T_FALSE;
}

static int
nmod8_div_nonunique(nmod8_t res, const nmod8_t x, const nmod8_t y, const gr_ctx_t ctx)
{
    nmod8_t t;
    int status;

    status = nmod8_inv(t, y, ctx);

    if (status == GR_SUCCESS)
    {
        nmod8_mul(res, x, t, ctx);
    }
    else
    {
        ulong t2;
        status = nmod_divides(&t2, x[0], y[0], NMOD8_CTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
        res[0] = t2;
    }

    return status;
}

static int
nmod8_ctx_fq_prime(fmpz_t res, gr_ctx_t ctx)
{
    fmpz_set_ui(res, NMOD8_CTX(ctx).n);
    return GR_SUCCESS;
}

/* Z/nZ has n elements, whether or not n is prime */
static int
nmod8_ctx_cardinality_fmpz(fmpz_t res, gr_ctx_t ctx)
{
    fmpz_set_ui(res, NMOD8_CTX(ctx).n);
    return GR_SUCCESS;
}

static void
_nmod8_vec_init(uint8_t * res, slong len, gr_ctx_t ctx)
{
    slong i;

    for (i = 0; i < len; i++)
        res[i] = 0;
}

static void
_nmod8_vec_clear(uint8_t * res, slong len, gr_ctx_t ctx)
{
}

/* Shallow element storage: truncated coefficients need not be cleared. */
static void
_nmod8_poly_set_length_normalise(gr_poly_struct * poly, slong len, gr_ctx_t FLINT_UNUSED(ctx))
{
    uint8_t * coeffs = poly->coeffs;

    while (len > 0 && (coeffs[len - 1] == 0))
        len--;

    poly->length = len;
}

static int
_nmod8_vec_zero(uint8_t * res, slong len, gr_ctx_t ctx)
{
    slong i;

    for (i = 0; i < len; i++)
        res[i] = 0;

    return GR_SUCCESS;
}

static int
_nmod8_vec_set(uint8_t * res, const uint8_t * vec, slong len, gr_ctx_t ctx)
{
    slong i;

    for (i = 0; i < len; i++)
        res[i] = vec[i];

    return GR_SUCCESS;
}

static uint8_t _nmod8_add(uint8_t a, uint8_t b, uint8_t n)
{
   const uint8_t sum = a + b;
   return sum - n + ((((int8_t)(sum - n))>>7) & n);
}

static uint8_t _nmod8_sub(uint8_t a, uint8_t b, uint8_t n)
{
   const uint8_t diff = a - b;
   return  ((((int8_t)diff)>>7) & n) + diff;
}

static uint16_t _nmod16_add(uint16_t a, uint16_t b, uint16_t n)
{
   const uint16_t sum = a + b;
   return sum - n + ((((int16_t)(sum - n))>>15) & n);
}

static uint16_t _nmod16_sub(uint16_t a, uint16_t b, uint16_t n)
{
   const uint16_t diff = a - b;
   return  ((((int16_t)diff)>>15) & n) + diff;
}

static int
_nmod8_vec_neg(uint8_t * res, const uint8_t * vec, slong len, gr_ctx_t ctx)
{
    slong i;
    nmod_t mod = NMOD8_CTX(ctx);

    if (NMOD_BITS(mod) == 8)
    {
        for (i = 0; i < len; i++)
            res[i] = _nmod16_sub(0, vec[i], mod.n);
    }
    else
    {
        for (i = 0; i < len; i++)
            res[i] = _nmod8_sub(0, vec[i], mod.n);
    }

    return GR_SUCCESS;
}

static int
_nmod8_vec_add(uint8_t * res, const uint8_t * vec1, const uint8_t * vec2, slong len, gr_ctx_t ctx)
{
    slong i;
    nmod_t mod = NMOD8_CTX(ctx);

    if (NMOD_BITS(mod) == 8)
    {
        for (i = 0; i < len; i++)
            res[i] = _nmod16_add(vec1[i], vec2[i], mod.n);
    }
    else
    {
        for (i = 0; i < len; i++)
            res[i] = _nmod8_add(vec1[i], vec2[i], mod.n);
    }

    return GR_SUCCESS;
}

static int
_nmod8_vec_sub(uint8_t * res, const uint8_t * vec1, const uint8_t * vec2, slong len, gr_ctx_t ctx)
{
    slong i;
    nmod_t mod = NMOD8_CTX(ctx);

    if (NMOD_BITS(mod) == 8)
    {
        for (i = 0; i < len; i++)
            res[i] = _nmod16_sub(vec1[i], vec2[i], mod.n);
    }
    else
    {
        for (i = 0; i < len; i++)
            res[i] = _nmod8_sub(vec1[i], vec2[i], mod.n);
    }

    return GR_SUCCESS;
}

static int
_nmod8_vec_mul(uint8_t * res, const uint8_t * vec1, const uint8_t * vec2, slong len, gr_ctx_t ctx)
{
    slong i;
    nmod_t mod = NMOD8_CTX(ctx);

    for (i = 0; i < len; i++)
        res[i] = nmod_mul(vec1[i], vec2[i], mod);

    return GR_SUCCESS;
}

static int
_nmod8_vec_dot(nmod8_t res, const nmod8_t initial, int subtract, const uint8_t * vec1, const uint8_t * vec2, slong len, gr_ctx_t ctx)
{
    slong i;
    ulong n, s;

    if (len <= 0)
    {
        if (initial == NULL)
            nmod8_zero(res, ctx);
        else
            nmod8_set(res, initial, ctx);
        return GR_SUCCESS;
    }

    n = NMOD8_CTX(ctx).n;

    if (initial == NULL)
    {
        s = 0;
    }
    else
    {
        if (subtract)
            s = n_negmod(initial[0], n);
        else
            s = initial[0];
    }

    if (len < 65536)
    {
        unsigned int ss = 0;

        for (i = 0; i + 4 < len; i += 4)
        {
            ss += (unsigned int) vec1[i + 0] * (unsigned int) vec2[i + 0];
            ss += (unsigned int) vec1[i + 1] * (unsigned int) vec2[i + 1];
            ss += (unsigned int) vec1[i + 2] * (unsigned int) vec2[i + 2];
            ss += (unsigned int) vec1[i + 3] * (unsigned int) vec2[i + 3];
        }

        for ( ; i < len; i++)
            ss += (unsigned int) vec1[i] * (unsigned int) vec2[i];

        s += ss;
    }
    else
    {
        ulong ss;

        const dot_params_t params = _nmod_vec_dot_params(len, NMOD8_CTX(ctx));
        NMOD_VEC_DOT(ss, i, len, (ulong) vec1[i], (ulong) vec2[i], NMOD8_CTX(ctx), params);
        s = n_addmod(s, ss, n);
    }

    nmod8_set_ui(res, s, ctx);

    if (subtract && res[0] != 0)
        res[0] = (n - res[0]);

    return GR_SUCCESS;
}

static int
_nmod8_vec_dot_rev(nmod8_t res, const nmod8_t initial, int subtract, const uint8_t * vec1, const uint8_t * vec2, slong len, gr_ctx_t ctx)
{
    slong i;
    ulong n, s;

    if (len <= 0)
    {
        if (initial == NULL)
            nmod8_zero(res, ctx);
        else
            nmod8_set(res, initial, ctx);
        return GR_SUCCESS;
    }

    n = NMOD8_CTX(ctx).n;

    if (initial == NULL)
    {
        s = 0;
    }
    else
    {
        if (subtract)
            s = n_negmod(initial[0], n);
        else
            s = initial[0];
    }

    if (len < 65536)
    {
        unsigned int ss = 0;

        for (i = 0; i + 4 < len; i += 4)
        {
            ss += (unsigned int) vec1[i + 0] * (unsigned int) vec2[len - 1 - i - 0];
            ss += (unsigned int) vec1[i + 1] * (unsigned int) vec2[len - 1 - i - 1];
            ss += (unsigned int) vec1[i + 2] * (unsigned int) vec2[len - 1 - i - 2];
            ss += (unsigned int) vec1[i + 3] * (unsigned int) vec2[len - 1 - i - 3];
        }

        for ( ; i < len; i++)
            ss += (unsigned int) vec1[i] * (unsigned int) vec2[len - 1 - i];

        s += ss;
    }
    else
    {
        ulong ss;

        const dot_params_t params = _nmod_vec_dot_params(len, NMOD8_CTX(ctx));
        NMOD_VEC_DOT(ss, i, len, (ulong) vec1[i], (ulong) vec2[len - 1 - i], NMOD8_CTX(ctx), params);
        s = n_addmod(s, ss, n);
    }

    nmod8_set_ui(res, s, ctx);

    if (subtract && res[0] != 0)
        res[0] = (n - res[0]);

    return GR_SUCCESS;
}

static int
_nmod8_vec_dot_strided(nmod8_t res, const nmod8_t initial, int subtract, const uint8_t * vec1, slong stride1, const uint8_t * vec2, slong stride2, slong len, gr_ctx_t ctx)
{
    slong i;
    ulong n, s;

    if (len <= 0)
    {
        if (initial == NULL)
            nmod8_zero(res, ctx);
        else
            nmod8_set(res, initial, ctx);
        return GR_SUCCESS;
    }

    n = NMOD8_CTX(ctx).n;

    if (initial == NULL)
    {
        s = 0;
    }
    else
    {
        if (subtract)
            s = n_negmod(initial[0], n);
        else
            s = initial[0];
    }

    if (len < 65536)
    {
        unsigned int ss = 0;

        for (i = 0; i + 4 < len; i += 4)
        {
            ss += (unsigned int) vec1[(i + 0) * stride1] * (unsigned int) vec2[(i + 0) * stride2];
            ss += (unsigned int) vec1[(i + 1) * stride1] * (unsigned int) vec2[(i + 1) * stride2];
            ss += (unsigned int) vec1[(i + 2) * stride1] * (unsigned int) vec2[(i + 2) * stride2];
            ss += (unsigned int) vec1[(i + 3) * stride1] * (unsigned int) vec2[(i + 3) * stride2];
        }

        for ( ; i < len; i++)
            ss += (unsigned int) vec1[i * stride1] * (unsigned int) vec2[i * stride2];

        s += ss;
    }
    else
    {
        ulong ss;

        const dot_params_t params = _nmod_vec_dot_params(len, NMOD8_CTX(ctx));
        NMOD_VEC_DOT(ss, i, len, (ulong) vec1[i * stride1], (ulong) vec2[i * stride2], NMOD8_CTX(ctx), params);
        s = n_addmod(s, ss, n);
    }

    nmod8_set_ui(res, s, ctx);

    if (subtract && res[0] != 0)
        res[0] = (n - res[0]);

    return GR_SUCCESS;
}

static uint32_t _mod1_preinvert(uint32_t n)
{
    return (~((uint32_t) 0)) / n + 1;
}

static uint32_t _mod1(uint32_t x, uint32_t n, uint32_t ninv)
{
    uint32_t l = ninv * x;
    return (((uint64_t) l) * n) >> 32;
}

static uint32_t _mulmod1(uint32_t a, uint32_t b, uint32_t n, uint32_t ninv)
{
    return _mod1(a * b, n, ninv);
}

static uint32_t _addmulmod1(uint32_t s, uint32_t a, uint32_t b, uint32_t n, uint32_t ninv)
{
    return _mod1(s + a * b, n, ninv);
}

static int
_nmod8_vec_mul_scalar(uint8_t * res, const uint8_t * vec, slong len, const uint8_t * c, gr_ctx_t ctx)
{
    ulong d = *c;
    slong i;

    if (len > 5)
    {
        uint32_t n = NMOD8_CTX(ctx).n, ninv = _mod1_preinvert(NMOD8_CTX(ctx).n);

        for (i = 0; i < len; i++)
            res[i] = _mulmod1(vec[i], d, n, ninv);
    }
    else
    {
        for (i = 0; i < len; i++)
            res[i] = nmod_mul(vec[i], d, NMOD8_CTX(ctx));
    }

    return GR_SUCCESS;
}

static int
_nmod8_vec_addmul_scalar(uint8_t * res, const uint8_t * vec, slong len, const uint8_t * c, gr_ctx_t ctx)
{
    ulong d = *c;
    slong i;

    if (len > 5)
    {
        uint32_t n = NMOD8_CTX(ctx).n, ninv = _mod1_preinvert(NMOD8_CTX(ctx).n);

        for (i = 0; i < len; i++)
            res[i] = _addmulmod1(res[i], vec[i], d, n, ninv);
    }
    else
    {
        for (i = 0; i < len; i++)
            res[i] = nmod_addmul(res[i], vec[i], d, NMOD8_CTX(ctx));
    }

    return GR_SUCCESS;
}

static int
_nmod8_vec_submul_scalar(uint8_t * res, const uint8_t * vec, slong len, const uint8_t * c, gr_ctx_t ctx)
{
    uint8_t d;
    d = nmod_neg(*c, NMOD8_CTX(ctx));
    return _nmod8_vec_addmul_scalar(res, vec, len, &d, ctx);
}

static int
_nmod8_poly_mulmid(uint8_t * res, const uint8_t * A, slong Alen, const uint8_t * B, slong Blen, slong nlo, slong nhi, gr_ctx_t ctx)
{
    nn_ptr TR, TA, TB;
    slong i, alloc, len;
    int squaring;

    Alen = FLINT_MIN(Alen, nhi);
    Blen = FLINT_MIN(Blen, nhi);

    if (nlo != 0)
    {
        slong nlo2 = (Alen + Blen - 1) - nlo;

        if (Alen > nlo2)
        {
            slong trunc = Alen - nlo2;
            A += trunc;
            Alen -= trunc;
            nlo -= trunc;
            nhi -= trunc;
        }

        if (Blen > nlo2)
        {
            slong trunc = Blen - nlo2;
            B += trunc;
            Blen -= trunc;
            nlo -= trunc;
            nhi -= trunc;
        }
    }

    len = nhi - nlo;

    /* todo: tune this */
    if (Alen < 10 || Blen < 10 || len < 10)
        return _gr_poly_mulmid_classical(res, A, Alen, B, Blen, nlo, nhi, ctx);

    squaring = (A == B) && (Alen == Blen);

    alloc = squaring ? (Alen + len) : (Alen + Blen + len);
    alloc *= sizeof(ulong);
    TR = GR_TMP_ALLOC(alloc);
    TA = TR + len;
    TB = TA + Alen;

    for (i = 0; i < Alen; i++)
        TA[i] = A[i];

    if (squaring)
    {
        _nmod_poly_mulmid(TR, TA, Alen, TA, Alen, nlo, nhi, NMOD8_CTX(ctx));
    }
    else
    {
        for (i = 0; i < Blen; i++)
            TB[i] = B[i];

        _nmod_poly_mulmid(TR, TA, Alen, TB, Blen, nlo, nhi, NMOD8_CTX(ctx));
    }

    for (i = 0; i < len; i++)
        res[i] = TR[i];

    GR_TMP_FREE(TR, alloc);
    return GR_SUCCESS;
}

static int
_nmod8_poly_mullow(uint8_t * res, const uint8_t * A, slong Alen, const uint8_t * B, slong Blen, slong len, gr_ctx_t ctx)
{
    return _nmod8_poly_mulmid(res, A, Alen, B, Blen, 0, len, ctx);
}

#include "nmod_mat.h"

static int
_nmod8_mat_mul(gr_mat_t C, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx)
{
    slong ar, ac, bc;

    if (A->c != B->r || C->r != A->r || C->c != B->c)
        return GR_DOMAIN;

    ar = gr_mat_nrows(A, ctx);
    ac = gr_mat_ncols(A, ctx);
    bc = gr_mat_ncols(B, ctx);

    if (ar >= 8 && ac >= 8 && bc >= 8)
    {
        _nmod_mat_mul_u8(C->entries, C->stride, A->entries, A->stride, B->entries, B->stride,
            ar, ac, bc, NMOD8_CTX(ctx));

        return GR_SUCCESS;
    }
    else
        return gr_mat_mul_classical(C, A, B, ctx);
}

static int
_nmod8_mat_charpoly(gr_ptr res, const gr_mat_t mat, gr_ctx_t ctx)
{
    slong n = mat->r;

    /* Danilevsky has a high chance of failing over small non-fields, so
       only use it over fields */
    /* todo: tune cutoff */
    if (n > 8 && nmod8_ctx_is_field(ctx) == T_TRUE)
        return _gr_mat_charpoly_danilevsky(res, mat, ctx);

    return _gr_mat_charpoly_berkowitz(res, mat, ctx);
}

static int
_nmod8_mat_det(gr_ptr res, const gr_mat_t mat, gr_ctx_t ctx)
{
    if (mat->r <= 4)
        return gr_mat_det_cofactor(res, mat, ctx);

    if (gr_mat_det_lu(res, mat, ctx) == GR_SUCCESS)
        return GR_SUCCESS;

    /* fall back on a division-free algorithm if a pivot was not
       invertible (composite modulus) */
    return gr_mat_det_berkowitz(res, mat, ctx);
}

int _nmod8_methods_initialized = 0;

gr_static_method_table _nmod8_methods;

gr_method_tab_input _nmod8_methods_input[] =
{
    {GR_METHOD_CTX_WRITE,       (gr_funcptr) nmod8_ctx_write},
    {GR_METHOD_CTX_IS_RING,     (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_COMMUTATIVE_RING, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_INTEGRAL_DOMAIN,  (gr_funcptr) nmod8_ctx_is_field},
    {GR_METHOD_CTX_IS_FIELD,            (gr_funcptr) nmod8_ctx_is_field},
    {GR_METHOD_CTX_SET_IS_FIELD,        (gr_funcptr) nmod8_ctx_set_is_field},
    {GR_METHOD_CTX_IS_UNIQUE_FACTORIZATION_DOMAIN,
                                        (gr_funcptr) nmod8_ctx_is_field},
    {GR_METHOD_CTX_IS_FINITE,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_FINITE_CHARACTERISTIC,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_EXACT,    (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_CANONICAL,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_INIT,            (gr_funcptr) nmod8_init},
    {GR_METHOD_CLEAR,           (gr_funcptr) nmod8_clear},
    {GR_METHOD_SWAP,            (gr_funcptr) nmod8_swap},
    {GR_METHOD_SET_SHALLOW,     (gr_funcptr) nmod8_set_shallow},
    {GR_METHOD_RANDTEST,        (gr_funcptr) nmod8_randtest},
    {GR_METHOD_WRITE,           (gr_funcptr) nmod8_write},
    {GR_METHOD_ZERO,            (gr_funcptr) nmod8_zero},
    {GR_METHOD_ONE,             (gr_funcptr) nmod8_one},
    {GR_METHOD_IS_ZERO,         (gr_funcptr) nmod8_is_zero},
    {GR_METHOD_IS_ONE,          (gr_funcptr) nmod8_is_one},
    {GR_METHOD_IS_NEG_ONE,      (gr_funcptr) nmod8_is_neg_one},
    {GR_METHOD_EQUAL,           (gr_funcptr) nmod8_equal},
    {GR_METHOD_SET,             (gr_funcptr) nmod8_set},
    {GR_METHOD_SET_SI,          (gr_funcptr) nmod8_set_si},
    {GR_METHOD_SET_UI,          (gr_funcptr) nmod8_set_ui},
    {GR_METHOD_SET_FMPZ,        (gr_funcptr) nmod8_set_fmpz},
    {GR_METHOD_NEG,             (gr_funcptr) nmod8_neg},
    {GR_METHOD_ADD,             (gr_funcptr) nmod8_add},
    {GR_METHOD_ADD_SI,          (gr_funcptr) nmod8_add_si},
    {GR_METHOD_SUB,             (gr_funcptr) nmod8_sub},
    {GR_METHOD_MUL,             (gr_funcptr) nmod8_mul},
    {GR_METHOD_MUL_SI,          (gr_funcptr) nmod8_mul_si},
    {GR_METHOD_ADDMUL,          (gr_funcptr) nmod8_addmul},
    {GR_METHOD_SUBMUL,          (gr_funcptr) nmod8_submul},
    {GR_METHOD_MUL_TWO,         (gr_funcptr) nmod8_mul_two},
    {GR_METHOD_SQR,             (gr_funcptr) nmod8_sqr},
    {GR_METHOD_DIV,             (gr_funcptr) nmod8_div},
    {GR_METHOD_DIV_SI,          (gr_funcptr) nmod8_div_si},
    {GR_METHOD_DIV_UI,          (gr_funcptr) nmod8_div_ui},
    {GR_METHOD_DIV_FMPZ,        (gr_funcptr) nmod8_div_fmpz},
    {GR_METHOD_DIV_NONUNIQUE,   (gr_funcptr) nmod8_div_nonunique},
    {GR_METHOD_DIVIDES,         (gr_funcptr) nmod8_divides},
    {GR_METHOD_IS_INVERTIBLE,   (gr_funcptr) nmod8_is_invertible},
    {GR_METHOD_INV,             (gr_funcptr) nmod8_inv},
    {GR_METHOD_FQ_PTH_ROOT,     (gr_funcptr) nmod8_set},
    {GR_METHOD_CTX_FQ_PRIME,    (gr_funcptr) nmod8_ctx_fq_prime},
    {GR_METHOD_CTX_CARDINALITY_FMPZ, (gr_funcptr) nmod8_ctx_cardinality_fmpz},
    {GR_METHOD_POLY_SET_LENGTH_NORMALISE, (gr_funcptr) _nmod8_poly_set_length_normalise},
    {GR_METHOD_CTX_FQ_DEGREE,   (gr_funcptr) gr_generic_ctx_fq_degree_prime_field},
    {GR_METHOD_CTX_FQ_ORDER,    (gr_funcptr) gr_generic_ctx_fq_order_prime_field},
    {GR_METHOD_VEC_INIT,        (gr_funcptr) _nmod8_vec_init},
    {GR_METHOD_VEC_CLEAR,       (gr_funcptr) _nmod8_vec_clear},
    {GR_METHOD_VEC_SET,         (gr_funcptr) _nmod8_vec_set},
    {GR_METHOD_VEC_ZERO,        (gr_funcptr) _nmod8_vec_zero},
    {GR_METHOD_VEC_NEG,         (gr_funcptr) _nmod8_vec_neg},
    {GR_METHOD_VEC_ADD,         (gr_funcptr) _nmod8_vec_add},
    {GR_METHOD_VEC_SUB,         (gr_funcptr) _nmod8_vec_sub},
    {GR_METHOD_VEC_MUL,         (gr_funcptr) _nmod8_vec_mul},
    {GR_METHOD_VEC_MUL_SCALAR,     (gr_funcptr) _nmod8_vec_mul_scalar},
    {GR_METHOD_VEC_ADDMUL_SCALAR,  (gr_funcptr) _nmod8_vec_addmul_scalar},
    {GR_METHOD_VEC_SUBMUL_SCALAR,  (gr_funcptr) _nmod8_vec_submul_scalar},
    {GR_METHOD_VEC_DOT,         (gr_funcptr) _nmod8_vec_dot},
    {GR_METHOD_VEC_DOT_REV,     (gr_funcptr) _nmod8_vec_dot_rev},
    {GR_METHOD_VEC_DOT_STRIDED, (gr_funcptr) _nmod8_vec_dot_strided},
    {GR_METHOD_POLY_MULLOW,     (gr_funcptr) _nmod8_poly_mullow},
    {GR_METHOD_POLY_FACTOR,     (gr_funcptr) _gr_poly_factor_finite_field_method},
    {GR_METHOD_POLY_MULMID,     (gr_funcptr) _nmod8_poly_mulmid},
    {GR_METHOD_MAT_MUL,         (gr_funcptr) _nmod8_mat_mul},
    {GR_METHOD_MAT_CHARPOLY,    (gr_funcptr) _nmod8_mat_charpoly},
    {GR_METHOD_MAT_DET,         (gr_funcptr) _nmod8_mat_det},
    {0,                         (gr_funcptr) NULL},
};

int
gr_ctx_init_nmod8(gr_ctx_t ctx, ulong n)
{
    if (n == 0)
        return GR_DOMAIN;

    if (n > 255)
        return GR_UNABLE;

    ctx->which_ring = GR_CTX_NMOD8;
    ctx->sizeof_elem = sizeof(uint8_t);
    ctx->size_limit = WORD_MAX;

    nmod_init(NMOD8_CTX_REF(ctx), n);
    NMOD8_IS_PRIME(ctx) = T_UNKNOWN;

    ctx->methods = _nmod8_methods;

    if (!_nmod8_methods_initialized)
    {
        gr_method_tab_init(_nmod8_methods, _nmod8_methods_input);
        _nmod8_methods_initialized = 1;
    }

    return GR_SUCCESS;
}
