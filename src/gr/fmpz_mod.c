/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include <gmp.h>
#include "mpn_extras.h"
#include "fmpz.h"
#include "fmpz_factor.h"
#include "fmpz_vec.h"
#include "fmpz_mod.h"
#include "fmpz_mod_vec.h"
#include "fmpz_mod_mat.h"
#include "fmpz_mod_poly.h"
#include "fmpz_mod_poly_factor.h"
#include "gr.h"
#include "gr_generic.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mat.h"

typedef struct
{
    fmpz_mod_ctx_struct * ctx;
    truth_t is_prime;
    int pretend;   /* pretending to be a field */
    fmpz a;    /* when used as finite field with defining polynomial x - a */
    fmpz * factor;   /* a factor of the modulus found while pretending (NULL: none) */
}
_gr_fmpz_mod_ctx_struct;

#define FMPZ_MOD_CTX(ring_ctx) ((((_gr_fmpz_mod_ctx_struct *)(ring_ctx))->ctx))
#define FMPZ_MOD_IS_PRIME(ring_ctx) (((_gr_fmpz_mod_ctx_struct *)(ring_ctx))->is_prime)
#define FMPZ_MOD_CTX_A(ring_ctx) (&((((_gr_fmpz_mod_ctx_struct *)(ring_ctx))->a)))
#define FMPZ_MOD_PRETEND(ring_ctx) (((_gr_fmpz_mod_ctx_struct *)(ring_ctx))->pretend)
#define FMPZ_MOD_FACTOR(ring_ctx) (((_gr_fmpz_mod_ctx_struct *)(ring_ctx))->factor)

static int
_gr_fmpz_mod_ctx_write(gr_stream_t out, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    status |= gr_stream_write(out, "Integers mod ");
    status |= gr_stream_write_fmpz(out, FMPZ_MOD_CTX(ctx)->n);
    status |= gr_stream_write(out, " (fmpz)");
    return status;
}

static void
_gr_fmpz_mod_ctx_clear(gr_ctx_t ctx)
{
    fmpz_mod_ctx_clear(FMPZ_MOD_CTX(ctx));
    flint_free(FMPZ_MOD_CTX(ctx));
    fmpz_clear(FMPZ_MOD_CTX_A(ctx));
    if (FMPZ_MOD_FACTOR(ctx) != NULL)
    {
        fmpz_clear(FMPZ_MOD_FACTOR(ctx));
        flint_free(FMPZ_MOD_FACTOR(ctx));
    }
}

/*
    Pretending to be a field: an operation which needs the inverse of a
    nonzero non-unit x records the factor gcd(x, n) of the modulus (the
    first one found, allocated once under the zero divisor lock) and fails
    with GR_UNABLE instead of GR_DOMAIN.
*/
static truth_t _gr_fmpz_mod_ctx_is_field(gr_ctx_t ctx);

static truth_t
_gr_fmpz_mod_ctx_is_pretend_field(gr_ctx_t ctx)
{
    int p;
    _gr_ctx_zero_divisor_lock();
    p = FMPZ_MOD_PRETEND(ctx);
    _gr_ctx_zero_divisor_unlock();
    if (p)
        return T_TRUE;
    return (_gr_fmpz_mod_ctx_is_field(ctx) == T_TRUE) ? T_TRUE : T_FALSE;
}

static int
_gr_fmpz_mod_ctx_set_is_pretend_field(gr_ctx_t ctx, truth_t is_pretend_field)
{
    _gr_ctx_zero_divisor_lock();
    FMPZ_MOD_PRETEND(ctx) = (is_pretend_field == T_TRUE);
    /* (turning the pretense off forgets the zero divisor) */
    if (!FMPZ_MOD_PRETEND(ctx) && FMPZ_MOD_FACTOR(ctx) != NULL)
    {
        fmpz_clear(FMPZ_MOD_FACTOR(ctx));
        flint_free(FMPZ_MOD_FACTOR(ctx));
        FMPZ_MOD_FACTOR(ctx) = NULL;
    }
    _gr_ctx_zero_divisor_unlock();
    return GR_SUCCESS;
}

/* the status for a failed inversion of x (d = gcd(x, n), or NULL to
   compute it): GR_DOMAIN for zero (or when not pretending), otherwise
   GR_UNABLE with a factor recorded */
static int
_gr_fmpz_mod_nonunit(const fmpz_t x, const fmpz_t d, const gr_ctx_t ctx)
{
    int status = GR_DOMAIN;

    if (fmpz_is_zero(x))
        return GR_DOMAIN;

    _gr_ctx_zero_divisor_lock();
    if (FMPZ_MOD_PRETEND(ctx))
    {
        if (FMPZ_MOD_FACTOR(ctx) == NULL)
        {
            fmpz_t g;
            fmpz_init(g);
            if (d != NULL)
                fmpz_set(g, d);
            else
                fmpz_gcd(g, x, FMPZ_MOD_CTX(ctx)->n);
            if (!fmpz_is_one(g) && !fmpz_equal(g, FMPZ_MOD_CTX(ctx)->n))
            {
                fmpz * f = flint_malloc(sizeof(fmpz));
                fmpz_init(f);
                fmpz_swap(f, g);
                FMPZ_MOD_FACTOR((gr_ctx_struct *) ctx) = f;
            }
            fmpz_clear(g);
        }
        status = GR_UNABLE;
    }
    _gr_ctx_zero_divisor_unlock();
    return status;
}

static int
_gr_fmpz_mod_ctx_recover_zero_divisor(fmpz_t res, gr_ctx_t ctx)
{
    int status = GR_UNABLE;
    _gr_ctx_zero_divisor_lock();
    if (FMPZ_MOD_FACTOR(ctx) != NULL)
    {
        fmpz_set(res, FMPZ_MOD_FACTOR(ctx));
        status = GR_SUCCESS;
    }
    else
        fmpz_zero(res);
    _gr_ctx_zero_divisor_unlock();
    return status;
}

static int
_gr_fmpz_mod_ctx_set_is_field(gr_ctx_t ctx, truth_t is_field)
{
    FMPZ_MOD_IS_PRIME(ctx) = is_field;
    return GR_SUCCESS;
}

static truth_t
_gr_fmpz_mod_ctx_is_field(gr_ctx_t ctx)
{
/*
    if (FMPZ_MOD_IS_PRIME(ctx) == T_UNKNOWN)
        FMPZ_MOD_IS_PRIME(ctx) = fmpz_is_prime(FMPZ_MOD_CTX(ctx)->n) ? T_TRUE : T_FALSE;
*/

    return FMPZ_MOD_IS_PRIME(ctx);
}

static void
_gr_fmpz_mod_init(fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_init(x);
}

static void
_gr_fmpz_mod_clear(fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_clear(x);
}

static void
_gr_fmpz_mod_swap(fmpz_t x, fmpz_t y, const gr_ctx_t ctx)
{
    fmpz_t t;
    *t = *x;
    *x = *y;
    *y = *t;
}

static void
_gr_fmpz_mod_set_shallow(fmpz_t res, const fmpz_t x, const gr_ctx_t ctx)
{
    *res = *x;
}

/* Elements are plain fmpz: vector methods avoiding per-element dispatch. */
static void
_gr_fmpz_mod_vec_init(fmpz * vec, slong len, gr_ctx_t ctx)
{
    if (len > 0)
        memset(vec, 0, len * sizeof(fmpz));
}

static void
_gr_fmpz_mod_vec_clear(fmpz * vec, slong len, gr_ctx_t ctx)
{
    slong i;

    for (i = 0; i < len; i++)
        fmpz_clear(vec + i);
}

static void
_gr_fmpz_mod_vec_swap(fmpz * vec1, fmpz * vec2, slong len, gr_ctx_t ctx)
{
    slong i;
    fmpz t;

    for (i = 0; i < len; i++)
    {
        t = vec1[i];
        vec1[i] = vec2[i];
        vec2[i] = t;
    }
}

static int
_gr_fmpz_mod_vec_zero(fmpz * vec, slong len, gr_ctx_t ctx)
{
    slong i;

    for (i = 0; i < len; i++)
        fmpz_zero(vec + i);

    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_vec_set(fmpz * res, const fmpz * vec, slong len, gr_ctx_t ctx)
{
    slong i;

    if (res != vec)
    {
        for (i = 0; i < len; i++)
        {
            if (!COEFF_IS_MPZ(vec[i]) && !COEFF_IS_MPZ(res[i]))
                res[i] = vec[i];
            else
                fmpz_set(res + i, vec + i);
        }
    }

    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_vec_normalise(slong * res, const fmpz * vec, slong len, gr_ctx_t ctx)
{
    while (len > 0 && fmpz_is_zero(vec + len - 1))
        len--;

    res[0] = len;
    return GR_SUCCESS;
}

static void
_gr_fmpz_mod_poly_set_length_normalise(gr_poly_struct * poly, slong len, gr_ctx_t ctx)
{
    fmpz * coeffs = poly->coeffs;
    slong i;

    for (i = len; i < poly->length; i++)
        fmpz_zero(coeffs + i);

    while (len > 0 && fmpz_is_zero(coeffs + len - 1))
        len--;

    poly->length = len;
}

static int
_gr_fmpz_mod_vec_neg(fmpz * res, const fmpz * vec, slong len, gr_ctx_t ctx)
{
    _fmpz_mod_vec_neg(res, vec, len, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_vec_add(fmpz * res, const fmpz * vec1, const fmpz * vec2, slong len, gr_ctx_t ctx)
{
    _fmpz_mod_vec_add(res, vec1, vec2, len, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_vec_sub(fmpz * res, const fmpz * vec1, const fmpz * vec2, slong len, gr_ctx_t ctx)
{
    _fmpz_mod_vec_sub(res, vec1, vec2, len, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_randtest(fmpz_t res, flint_rand_t state, const gr_ctx_t ctx)
{
    fmpz_mod_rand(res, state, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_write(gr_stream_t out, const fmpz_t x, const gr_ctx_t ctx)
{
    return gr_stream_write_fmpz(out, x);
}

static int
_gr_fmpz_mod_zero(fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_zero(x);
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_one(fmpz_t x, const gr_ctx_t ctx)
{
    if (fmpz_is_one(FMPZ_MOD_CTX(ctx)->n))
        fmpz_zero(x);
    else
        fmpz_one(x);
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_set_si(fmpz_t res, slong v, const gr_ctx_t ctx)
{
    fmpz_mod_set_si(res, v, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_set_ui(fmpz_t res, ulong v, const gr_ctx_t ctx)
{
    fmpz_mod_set_ui(res, v, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_get_fmpz(fmpz_t res, const fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_set(res, x);
    return GR_SUCCESS;
}


/* todo: public interface */
#define NMOD_CTX_REF(ring_ctx) (((nmod_t *)((ring_ctx))))
#define NMOD_CTX(ring_ctx) (*NMOD_CTX_REF(ring_ctx))

static int
_gr_fmpz_mod_set_other(fmpz_t res, gr_ptr v, gr_ctx_t v_ctx, const gr_ctx_t ctx)
{
    if (v_ctx->which_ring == GR_CTX_FMPZ_MOD)
    {
        if (fmpz_equal(FMPZ_MOD_CTX(v_ctx)->n, FMPZ_MOD_CTX(ctx)->n))
            fmpz_set(res, v);
        else if (fmpz_divisible(FMPZ_MOD_CTX(v_ctx)->n, FMPZ_MOD_CTX(ctx)->n))
            fmpz_mod_set_fmpz(res, v, FMPZ_MOD_CTX(ctx));
        else
            return GR_DOMAIN;

        return GR_SUCCESS;
    }

    if (v_ctx->which_ring == GR_CTX_NMOD)
    {
        if (fmpz_equal_ui(FMPZ_MOD_CTX(ctx)->n, NMOD_CTX(v_ctx).n))
            fmpz_set_ui(res, * (ulong *) v);
        else if (fmpz_abs_fits_ui(FMPZ_MOD_CTX(ctx)->n)
                 && NMOD_CTX(v_ctx).n % fmpz_get_ui(FMPZ_MOD_CTX(ctx)->n) == 0)
            fmpz_set_ui(res, (* (ulong *) v) % fmpz_get_ui(FMPZ_MOD_CTX(ctx)->n));
        else
            return GR_DOMAIN;

        return GR_SUCCESS;
    }

    return GR_UNABLE;
}

static int
_gr_fmpz_mod_set_fmpz(fmpz_t res, const fmpz_t v, const gr_ctx_t ctx)
{
    fmpz_mod_set_fmpz(res, v, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static truth_t
_gr_fmpz_mod_is_zero(const fmpz_t x, const gr_ctx_t ctx)
{
    return fmpz_is_zero(x) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_fmpz_mod_is_one(const fmpz_t x, const gr_ctx_t ctx)
{
    return fmpz_mod_is_one(x, FMPZ_MOD_CTX(ctx)) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_fmpz_mod_is_neg_one(const fmpz_t x, const gr_ctx_t ctx)
{
    truth_t res;
    fmpz_t t;
    const fmpz * n = FMPZ_MOD_CTX(ctx)->n;
    ulong xlo, nlo;

    /* x = n - 1 implies x + 1 = n mod 2^FLINT_BITS */
    xlo = COEFF_IS_MPZ(*x) ? COEFF_TO_PTR(*x)->_mp_d[0] : (ulong) *x;
    nlo = COEFF_IS_MPZ(*n) ? COEFF_TO_PTR(*n)->_mp_d[0] : (ulong) *n;

    if (xlo + 1 != nlo)
        return T_FALSE;

    /* for small n this is exact */
    if (!COEFF_IS_MPZ(*n) && !COEFF_IS_MPZ(*x))
        return T_TRUE;

    fmpz_init(t);
    fmpz_mod_set_si(t, -1, FMPZ_MOD_CTX(ctx));
    res = fmpz_equal(t, x) ? T_TRUE : T_FALSE;
    fmpz_clear(t);
    return res;
}

static truth_t
_gr_fmpz_mod_equal(const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    return fmpz_equal(x, y) ? T_TRUE : T_FALSE;
}

static int
_gr_fmpz_mod_set(fmpz_t res, const fmpz_t x, const gr_ctx_t ctx)
{
    if (!COEFF_IS_MPZ(*x))
    {
        if (!COEFF_IS_MPZ(*res))
            *res = *x;
        else
            fmpz_set(res, x);
    }
    else if (COEFF_IS_MPZ(*res))
    {
        mpz_set(COEFF_TO_PTR(*res), COEFF_TO_PTR(*x));
    }
    else
    {
        fmpz_set(res, x);
    }
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_neg(fmpz_t res, const fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_mod_neg(res, x, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_add(fmpz_t res, const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    fmpz_mod_add(res, x, y, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_add_si(fmpz_t res, const fmpz_t x, slong y, const gr_ctx_t ctx)
{
    fmpz_mod_add_si(res, x, y, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_add_ui(fmpz_t res, const fmpz_t x, ulong y, const gr_ctx_t ctx)
{
    fmpz_mod_add_ui(res, x, y, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_sub(fmpz_t res, const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    fmpz_mod_sub(res, x, y, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_sub_si(fmpz_t res, const fmpz_t x, slong y, const gr_ctx_t ctx)
{
    fmpz_mod_sub_si(res, x, y, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_sub_ui(fmpz_t res, const fmpz_t x, ulong y, const gr_ctx_t ctx)
{
    fmpz_mod_sub_ui(res, x, y, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_mul(fmpz_t res, const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
#if 1
    fmpz_mod_mul(res, x, y, FMPZ_MOD_CTX(ctx));
#else
    fmpz_mul(res, x, y);
    fmpz_mod(res, res, FMPZ_MOD_CTX(ctx)->n);
#endif
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_mul_si(fmpz_t res, const fmpz_t x, slong y, const gr_ctx_t ctx)
{
    fmpz_mod_mul_si(res, x, y, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_mul_ui(fmpz_t res, const fmpz_t x, ulong y, const gr_ctx_t ctx)
{
    fmpz_mod_mul_ui(res, x, y, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_addmul(fmpz_t res, const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    fmpz_t t;
    fmpz_init(t);
    fmpz_mul(t, x, y);
    fmpz_add(t, t, res);
    fmpz_mod_set_fmpz(res, t, FMPZ_MOD_CTX(ctx));
    fmpz_clear(t);
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_submul(fmpz_t res, const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    fmpz_t t;
    fmpz_init(t);
    fmpz_mul(t, x, y);
    fmpz_sub(t, res, t);
    fmpz_mod_set_fmpz(res, t, FMPZ_MOD_CTX(ctx));
    fmpz_clear(t);
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_mul_two(fmpz_t res, const fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_mod_add(res, x, x, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_sqr(fmpz_t res, const fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_mod_mul(res, x, x, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_inv(fmpz_t res, const fmpz_t x, const gr_ctx_t ctx)
{
    /* todo: also check for -1 when fast? */
    if (fmpz_is_one(x))
    {
        fmpz_one(res);
        return GR_SUCCESS;
    }
    else if (fmpz_is_zero(x))
    {
        fmpz_zero(res);
        return fmpz_is_one(FMPZ_MOD_CTX(ctx)->n) ? GR_SUCCESS : GR_DOMAIN;
    }
    else
    {
        int status;

        fmpz_t d;
        fmpz_init(d);

        fmpz_gcdinv(d, res, x, FMPZ_MOD_CTX(ctx)->n);

        if (fmpz_is_one(d))
            status = GR_SUCCESS;
        else
            status = _gr_fmpz_mod_nonunit(x, d, ctx);

        fmpz_clear(d);
        return status;
    }
}

static int
_gr_fmpz_mod_div(fmpz_t res, const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    int status;
    fmpz_t t;

    fmpz_init(t);
    status = _gr_fmpz_mod_inv(t, y, ctx);
    if (status == GR_SUCCESS)
        fmpz_mod_mul(res, x, t, FMPZ_MOD_CTX(ctx));
    else
        fmpz_zero(res);
    fmpz_clear(t);

    return status;
}

static int
_gr_fmpz_mod_div_nonunique(fmpz_t res, const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    int status;

#if 1
    if (FMPZ_MOD_PRETEND(ctx) && !fmpz_is_zero(y) && !fmpz_mod_is_invertible(y, FMPZ_MOD_CTX(ctx)) &&
        _gr_fmpz_mod_nonunit(y, NULL, ctx) == GR_UNABLE)
        return GR_UNABLE;

    status = fmpz_mod_divides(res, x, y, FMPZ_MOD_CTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
#else
    if (FMPZ_MOD_IS_PRIME(ctx) != T_TRUE)
    {
        status = fmpz_mod_divides(res, x, y, FMPZ_MOD_CTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
    }
    else
    {
        fmpz_t t;
        fmpz_init(t);
        status = _gr_fmpz_mod_inv(t, y, ctx);
        if (status == GR_SUCCESS)
            fmpz_mod_mul(res, x, t, FMPZ_MOD_CTX(ctx));
        else
            fmpz_zero(res);
        fmpz_clear(t);
    }
#endif

    return status;
}

static truth_t
_gr_fmpz_mod_divides(const fmpz_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    truth_t res;
    fmpz_t t;

    if (FMPZ_MOD_PRETEND(ctx) && !fmpz_is_zero(x) && !fmpz_mod_is_invertible(x, FMPZ_MOD_CTX(ctx)) &&
        _gr_fmpz_mod_nonunit(x, NULL, ctx) == GR_UNABLE)
        return T_UNKNOWN;

    fmpz_init(t);
    res = fmpz_mod_divides(t, y, x, FMPZ_MOD_CTX(ctx)) ? T_TRUE : T_FALSE;
    fmpz_clear(t);
    return res;
}

static truth_t
_gr_fmpz_mod_is_invertible(const fmpz_t x, const gr_ctx_t ctx)
{
    if (fmpz_mod_is_invertible(x, FMPZ_MOD_CTX(ctx)))
        return T_TRUE;
    return (_gr_fmpz_mod_nonunit(x, NULL, ctx) == GR_UNABLE) ? T_UNKNOWN : T_FALSE;
}

static int
_gr_fmpz_mod_pow_ui(fmpz_t res, const fmpz_t x, ulong exp, const gr_ctx_t ctx)
{
    fmpz_mod_pow_ui(res, x, exp, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_pow_fmpz(fmpz_t res, const fmpz_t x, const fmpz_t exp, const gr_ctx_t ctx)
{
    return fmpz_mod_pow_fmpz(res, x, exp, FMPZ_MOD_CTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
}

/*
    A Jacobi symbol, not a square root: a symbol of -1 rules out a square
    whether or not the modulus is prime, and for a prime it decides.
*/
static truth_t
_gr_fmpz_mod_is_square(const fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_mod_ctx_struct * mctx = FMPZ_MOD_CTX(ctx);
    slong n;
    nn_ptr d, a;
    int square;
    TMP_INIT;

    if (fmpz_is_zero(x) || fmpz_is_one(x))
        return T_TRUE;

    if (fmpz_is_even(mctx->n))
        return T_UNKNOWN;

    n = fmpz_size(mctx->n);

    TMP_START;

    d = TMP_ALLOC((2 * n) * sizeof(ulong));
    a = d + n;

    fmpz_get_ui_array(d, n, mctx->n);
    fmpz_get_ui_array(a, n, x);

    square = flint_mpn_is_square_mod(a, d, n);

    TMP_END;

    if (!square)
        return T_FALSE;

    return (FMPZ_MOD_IS_PRIME(ctx) == T_TRUE) ? T_TRUE : T_UNKNOWN;
}

static int
_gr_fmpz_mod_sqrt(fmpz_t res, const fmpz_t x, const gr_ctx_t ctx)
{
    fmpz_mod_ctx_struct * mctx = FMPZ_MOD_CTX(ctx);
    slong n;
    nn_ptr d, a, r;
    nn_srcptr dinv;
    flint_bitcnt_t norm;
    int success;
    TMP_INIT;

    if (fmpz_is_zero(x) || fmpz_is_one(x))
    {
        fmpz_set(res, x);
        return GR_SUCCESS;
    }

    /* an even modulus is not prime here, whatever the context claims */
    if (FMPZ_MOD_IS_PRIME(ctx) != T_TRUE || fmpz_is_even(mctx->n))
    {
        /* the Jacobi symbol can still rule a root out */
        if (_gr_fmpz_mod_is_square(x, ctx) == T_FALSE)
        {
            fmpz_zero(res);
            return GR_DOMAIN;
        }

        return GR_UNABLE;
    }

    n = fmpz_size(mctx->n);

    TMP_START;

    d = TMP_ALLOC((3 * n) * sizeof(ulong));
    a = d + n;
    r = a + n;

    fmpz_get_ui_array(d, n, mctx->n);
    fmpz_get_ui_array(a, n, x);

    /* the context only keeps a precomputed inverse for a huge modulus */
    if (mctx->ninv_huge != NULL && mctx->ninv_huge->n == n)
    {
        dinv = mctx->ninv_huge->dinv;
        norm = mctx->ninv_huge->norm;
    }
    else
    {
        dinv = NULL;
        norm = flint_clz(d[n - 1]);
    }

    /* the symbol is computed once, inside */
    success = flint_mpn_sqrtmod_preinv(r, a, d, n, dinv, norm);

    if (success == 1)
        fmpz_set_ui_array(res, r, n);
    else
        fmpz_zero(res);

    TMP_END;

    if (success == 1)
        return GR_SUCCESS;

    /* a failure of the algorithm means the modulus is not prime after all */
    return (success == 0) ? GR_DOMAIN : GR_UNABLE;
}

static int
_gr_fmpz_mod_ctx_fq_prime(fmpz_t res, gr_ctx_t ctx)
{
    fmpz_set(res, FMPZ_MOD_CTX(ctx)->n);
    return GR_SUCCESS;
}

/* Z/nZ has n elements, whether or not n is prime */
static int
_gr_fmpz_mod_ctx_cardinality_fmpz(fmpz_t res, gr_ctx_t ctx)
{
    fmpz_set(res, FMPZ_MOD_CTX(ctx)->n);
    return GR_SUCCESS;
}


/* todo: len 1 */
static int
_gr_fmpz_mod_vec_dot(fmpz_t res, const fmpz_t initial, int subtract, const fmpz * vec1, const fmpz * vec2, slong len, gr_ctx_t ctx)
{
    if (len <= 0)
    {
        if (initial == NULL)
            fmpz_zero(res);
        else
            fmpz_set(res, initial);
        return GR_SUCCESS;
    }

    _fmpz_vec_dot_general(res, initial, subtract, vec1, vec2, 0, len);
    fmpz_mod_set_fmpz(res, res, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

/* todo: len 1 */
static int
_gr_fmpz_mod_vec_dot_rev(fmpz_t res, const fmpz_t initial, int subtract, const fmpz * vec1, const fmpz * vec2, slong len, gr_ctx_t ctx)
{
    if (len <= 0)
    {
        if (initial == NULL)
            fmpz_zero(res);
        else
            fmpz_set(res, initial);
        return GR_SUCCESS;
    }

    _fmpz_vec_dot_general(res, initial, subtract, vec1, vec2, 1, len);
    fmpz_mod_set_fmpz(res, res, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_vec_mul_scalar(fmpz * res, const fmpz * vec, slong len, const fmpz_t c, gr_ctx_t ctx)
{
    _fmpz_mod_vec_scalar_mul_fmpz_mod(res, vec, len, c, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_scalar_mul_vec(fmpz * res, fmpz_t c, const fmpz * vec, slong len, gr_ctx_t ctx)
{
    _fmpz_mod_vec_scalar_mul_fmpz_mod(res, vec, len, c, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_vec_addmul_scalar(fmpz * res, const fmpz * vec, slong len, const fmpz_t c, gr_ctx_t ctx)
{
    _fmpz_mod_vec_scalar_addmul_fmpz_mod(res, vec, len, c, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}


static int
_gr_fmpz_mod_poly_mullow(fmpz * res,
    const fmpz * poly1, slong len1,
    const fmpz * poly2, slong len2, slong n, gr_ctx_t ctx)
{
    _fmpz_mod_poly_mullow(res, poly1, len1, poly2, len2, n, FMPZ_MOD_CTX(ctx));

    return GR_SUCCESS;
}

static int
_gr_fmpz_mod_poly_mulmid(fmpz * res,
    const fmpz * poly1, slong len1,
    const fmpz * poly2, slong len2, slong nlo, slong nhi, gr_ctx_t ctx)
{
    _fmpz_mod_poly_mulmid(res, poly1, len1, poly2, len2, nlo, nhi, FMPZ_MOD_CTX(ctx));

    return GR_SUCCESS;
}


/* fixme: duplicate _fmpz_mod_poly methods for error handling */
static int
_gr_fmpz_mod_poly_divrem(fmpz * Q, fmpz * R, const fmpz * A, slong lenA,
                                  const fmpz * B, slong lenB, gr_ctx_t ctx)
{
    if (lenB <= 30 || lenA - lenB <= 5)
    {
        fmpz_t invB;
        int status;

        fmpz_init(invB);
        status = _gr_fmpz_mod_inv(invB, B + lenB - 1, ctx);
        if (status == GR_SUCCESS)
            _fmpz_mod_poly_divrem_basecase(Q, R, A, lenA, B, lenB, invB, FMPZ_MOD_CTX(ctx));

        fmpz_clear(invB);
        return status;
    }
    else
    {
        return _gr_poly_divrem_newton(Q, R, A, lenA, B, lenB, ctx);
    }
}

#define TUNE_TAB_SIZE 23

static const int tuning_bit_steps[TUNE_TAB_SIZE] = { 32, 45, 64, 91, 128, 181, 256, 362, 512, 724, 1024, 1448, 2048, 2896, 4096, 5793, 8192, 11585, 16384, 23170, 32768, 46341, 65536};
static const short inv_series_cutoff_tab[TUNE_TAB_SIZE] = {21, 14, 40, 39, 48, 60, 89, 72, 72, 54, 48, 39, 32, 24, 24, 20, 17, 18, 16, 15, 13, 12, 14, };
static const short div_series_cutoff_tab[TUNE_TAB_SIZE] = {23, 21, 52, 50, 66, 101, 106, 97, 106, 72, 60, 50, 44, 35, 38, 30, 26, 22, 20, 18, 16, 14, 22, };

static const slong find_cutoff(const short * tab, slong b)
{
    slong i;

    i = 0;
    while (i + 1 < TUNE_TAB_SIZE && tuning_bit_steps[i + 1] <= b)
        i++;

    return tab[i];
}

static int
_gr_fmpz_mod_poly_inv_series(fmpz * Q, const fmpz * B, slong lenB, slong len, gr_ctx_t ctx)
{
    slong cutoff, bits;
    lenB = FLINT_MIN(len, lenB);

    if (lenB <= 20)
        return _gr_poly_inv_series_basecase(Q, B, lenB, len, ctx);

    bits = fmpz_bits(fmpz_mod_ctx_modulus(FMPZ_MOD_CTX(ctx)));
    cutoff  = find_cutoff(inv_series_cutoff_tab, bits);

    if (lenB <= cutoff)
        return _gr_poly_inv_series_basecase(Q, B, lenB, len, ctx);
    else
        return _gr_poly_inv_series_newton(Q, B, lenB, len, cutoff, ctx);
}

static int
_gr_fmpz_mod_poly_div_series(fmpz * Q, const fmpz * A, slong lenA, const fmpz * B, slong lenB, slong len, gr_ctx_t ctx)
{
    slong cutoff, bits;

    lenA = FLINT_MIN(len, lenA);
    lenB = FLINT_MIN(len, lenB);

    if (lenB <= 20)
        return _gr_poly_div_series_basecase(Q, A, lenA, B, lenB, len, ctx);

    bits = fmpz_bits(fmpz_mod_ctx_modulus(FMPZ_MOD_CTX(ctx)));
    cutoff  = find_cutoff(div_series_cutoff_tab, bits);

    if (lenB <= cutoff)
        return _gr_poly_div_series_basecase(Q, A, lenA, B, lenB, len, ctx);
    else
        return _gr_poly_div_series_newton(Q, A, lenA, B, lenB, len, cutoff, ctx);
}

/* Newton division with a precomputed inverse beats ordinary division
   (the generic choice for short moduli) at all lengths, and the generic
   sparse reduction only wins for very sparse, long moduli (measured) */
static int
_gr_fmpz_mod_poly_preinv_set(gr_poly_preinv_struct * P, const fmpz * f, slong lenf, gr_ctx_t ctx)
{
    slong i, nz;

    if (lenf > 32)
    {
        nz = 0;
        for (i = 0; i < lenf - 1 && nz <= 2; i++)
            nz += !fmpz_is_zero(f + i);

        if (nz <= 2)
            return _gr_poly_preinv_set_sparse(P, f, lenf, ctx);
    }

    return _gr_poly_preinv_set_newton(P, f, lenf, ctx);
}

static int _gr_fmpz_mod_poly_gcd(nn_ptr G, slong * lenG, nn_srcptr A, slong lenA, nn_srcptr B, slong lenB, gr_ctx_t ctx)
{
    if (FLINT_MIN(lenA, lenB) < FMPZ_MOD_POLY_GCD_CUTOFF)
        return _gr_poly_gcd_euclidean(G, lenG, A, lenA, B, lenB, ctx);
    else
        return _gr_poly_gcd_hgcd(G, lenG, A, lenA, B, lenB, FMPZ_MOD_POLY_HGCD_CUTOFF, FMPZ_MOD_POLY_GCD_CUTOFF, ctx);
}


/* todo: also need the _other version ... ? */
/* todo: implement generically */

static int
_gr_fmpz_mod_roots_gr_poly(gr_vec_t roots, gr_vec_t mult, const fmpz_mod_poly_t poly, int flags, gr_ctx_t ctx)
{
    if (poly->length == 0)
        return GR_DOMAIN;

    {
        gr_ctx_t ZZ;
        fmpz_mod_poly_factor_t fac;
        slong i, num;
        int status = GR_SUCCESS;

        gr_ctx_init_fmpz(ZZ);

        fmpz_mod_poly_factor_init(fac, FMPZ_MOD_CTX(ctx));

        if (gr_ctx_is_field(ctx) == T_TRUE)
        {
            fmpz_mod_poly_roots(fac, poly, 1, FMPZ_MOD_CTX(ctx));
        }
        else
        {
            fmpz_factor_t nfac;
            fmpz_factor_init(nfac);
            fmpz_factor(nfac, FMPZ_MOD_CTX(ctx)->n);

            num = 0;
            for (i = 0; i < nfac->num; i++)
                num += nfac->exp[i];

            if (num > 20)
            {
                status = GR_UNABLE;
            }
            else
            {
                if (!fmpz_mod_poly_roots_factored_with_length_limit(fac, poly, 1, 1000000, nfac, FMPZ_MOD_CTX(ctx)))
                    status = GR_UNABLE;
            }

            fmpz_factor_clear(nfac);
        }

        if (status == GR_SUCCESS)
        {
            num = fac->num;

            gr_vec_set_length(roots, num, ctx);
            gr_vec_set_length(mult, num, ZZ);

            for (i = 0; i < num; i++)
            {
                fmpz_mod_neg(gr_vec_entry_ptr(roots, i, ctx), fac->poly[i].coeffs, FMPZ_MOD_CTX(ctx));

                /* work around flint bug: factors can be non-monic */
                if (!fmpz_mod_is_one(fac->poly[i].coeffs + 1, FMPZ_MOD_CTX(ctx)))
                    status |= _gr_fmpz_mod_div(gr_vec_entry_ptr(roots, i, ctx), gr_vec_entry_ptr(roots, i, ctx), fac->poly[i].coeffs + 1, ctx);

                fmpz_set_ui(((fmpz *) mult->entries) + i, fac->exp[i]);
            }
        }

        fmpz_mod_poly_factor_clear(fac, FMPZ_MOD_CTX(ctx));
        gr_ctx_clear(ZZ);

        return status;
    }
}

static int
_gr_fmpz_mod_mat_mul(fmpz_mod_mat_t res, const fmpz_mod_mat_t x, const fmpz_mod_mat_t y, gr_ctx_t ctx)
{
    if (x->c != y->r || res->r != x->r || res->c != y->c)
        return GR_DOMAIN;

    fmpz_mat_mul(res, x, y);
    _fmpz_mod_mat_reduce(res, FMPZ_MOD_CTX(ctx));
    return GR_SUCCESS;
}

/* todo: tune cutoff for different bit sizes */
/* also tune cutoff for triangular solving */
static int
_gr_fmpz_mod_mat_lu(slong * rank, slong * P, fmpz_mod_mat_t LU, const fmpz_mod_mat_t A, int rank_check, gr_ctx_t ctx)
{
    slong cutoff = 8;

    if (A->r < cutoff || A->c < cutoff)
        return gr_mat_lu_classical(rank, P, (gr_mat_struct *) LU, (const gr_mat_struct *) A, rank_check, ctx);
    else
        return gr_mat_lu_recursive(rank, P, (gr_mat_struct *) LU, (const gr_mat_struct *) A, rank_check, ctx);
}

static int
_gr_fmpz_mod_mat_det(fmpz_t res, const fmpz_mod_mat_t mat, gr_ctx_t ctx)
{
    slong n = mat->r;

    if (n <= 4)
        return gr_mat_det_cofactor(res, (const gr_mat_struct *) mat, ctx);

    if (gr_mat_det_lu(res, (const gr_mat_struct *) mat, ctx) == GR_SUCCESS)
        return GR_SUCCESS;

    /* Fall back on division-free algorithm if we encountered an impossible inverse */
    /* Could try something else here: faddeev_bsgs (O(n^3.5)) or Howell form. */
    return gr_mat_det_berkowitz(res, (const gr_mat_struct *) mat, ctx);
}

static int
_gr_fmpz_mod_mat_charpoly(fmpz * res, const fmpz_mod_mat_t mat, gr_ctx_t ctx)
{
    slong n = mat->r;

    if (n >= 16 && _gr_mat_charpoly_danilevsky(res, (const gr_mat_struct *) mat, ctx) == GR_SUCCESS)
        return GR_SUCCESS;

    return _gr_mat_charpoly_berkowitz(res, (const gr_mat_struct *) mat, ctx);
}

static int
_gr_fmpz_mod_mat_reduce_row(slong * column, fmpz_mod_mat_t mat, slong * P, slong * L, slong n, gr_ctx_t ctx)
{
    return fmpz_mod_mat_reduce_row(column, mat, P, L, n, FMPZ_MOD_CTX(ctx));
}


int _fmpz_mod_methods_initialized = 0;

gr_static_method_table _fmpz_mod_methods;

gr_method_tab_input _fmpz_mod_methods_input[] =
{
    {GR_METHOD_CTX_WRITE,       (gr_funcptr) _gr_fmpz_mod_ctx_write},
    {GR_METHOD_CTX_CLEAR,       (gr_funcptr) _gr_fmpz_mod_ctx_clear},
    {GR_METHOD_CTX_IS_RING,     (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_COMMUTATIVE_RING, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_INTEGRAL_DOMAIN,  (gr_funcptr) _gr_fmpz_mod_ctx_is_field},
    {GR_METHOD_CTX_IS_FIELD,            (gr_funcptr) _gr_fmpz_mod_ctx_is_field},
    {GR_METHOD_CTX_IS_UNIQUE_FACTORIZATION_DOMAIN,
                                (gr_funcptr) _gr_fmpz_mod_ctx_is_field},
    {GR_METHOD_CTX_IS_FINITE,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_FINITE_CHARACTERISTIC,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_EXACT,    (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_CANONICAL,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_SET_IS_FIELD,(gr_funcptr) _gr_fmpz_mod_ctx_set_is_field},
    {GR_METHOD_CTX_IS_PRETEND_FIELD,    (gr_funcptr) _gr_fmpz_mod_ctx_is_pretend_field},
    {GR_METHOD_CTX_SET_IS_PRETEND_FIELD,(gr_funcptr) _gr_fmpz_mod_ctx_set_is_pretend_field},
    {GR_METHOD_CTX_RECOVER_ZERO_DIVISOR,(gr_funcptr) _gr_fmpz_mod_ctx_recover_zero_divisor},
    {GR_METHOD_INIT,            (gr_funcptr) _gr_fmpz_mod_init},
    {GR_METHOD_CLEAR,           (gr_funcptr) _gr_fmpz_mod_clear},
    {GR_METHOD_SWAP,            (gr_funcptr) _gr_fmpz_mod_swap},
    {GR_METHOD_SET_SHALLOW,     (gr_funcptr) _gr_fmpz_mod_set_shallow},
    {GR_METHOD_RANDTEST,        (gr_funcptr) _gr_fmpz_mod_randtest},
    {GR_METHOD_WRITE,           (gr_funcptr) _gr_fmpz_mod_write},
    {GR_METHOD_ZERO,            (gr_funcptr) _gr_fmpz_mod_zero},
    {GR_METHOD_ONE,             (gr_funcptr) _gr_fmpz_mod_one},
    {GR_METHOD_IS_ZERO,         (gr_funcptr) _gr_fmpz_mod_is_zero},
    {GR_METHOD_IS_ONE,          (gr_funcptr) _gr_fmpz_mod_is_one},
    {GR_METHOD_IS_NEG_ONE,      (gr_funcptr) _gr_fmpz_mod_is_neg_one},
    {GR_METHOD_EQUAL,           (gr_funcptr) _gr_fmpz_mod_equal},
    {GR_METHOD_SET,             (gr_funcptr) _gr_fmpz_mod_set},
    {GR_METHOD_SET_SI,          (gr_funcptr) _gr_fmpz_mod_set_si},
    {GR_METHOD_SET_UI,          (gr_funcptr) _gr_fmpz_mod_set_ui},
    {GR_METHOD_SET_FMPZ,        (gr_funcptr) _gr_fmpz_mod_set_fmpz},
    {GR_METHOD_SET_OTHER,       (gr_funcptr) _gr_fmpz_mod_set_other},
    {GR_METHOD_GET_FMPZ,        (gr_funcptr) _gr_fmpz_mod_get_fmpz},
    {GR_METHOD_NEG,             (gr_funcptr) _gr_fmpz_mod_neg},
    {GR_METHOD_ADD,             (gr_funcptr) _gr_fmpz_mod_add},
    {GR_METHOD_ADD_UI,          (gr_funcptr) _gr_fmpz_mod_add_ui},
    {GR_METHOD_ADD_SI,          (gr_funcptr) _gr_fmpz_mod_add_si},
    {GR_METHOD_SUB,             (gr_funcptr) _gr_fmpz_mod_sub},
    {GR_METHOD_SUB_UI,          (gr_funcptr) _gr_fmpz_mod_sub_ui},
    {GR_METHOD_SUB_SI,          (gr_funcptr) _gr_fmpz_mod_sub_si},
    {GR_METHOD_MUL,             (gr_funcptr) _gr_fmpz_mod_mul},
    {GR_METHOD_MUL_SI,          (gr_funcptr) _gr_fmpz_mod_mul_si},
    {GR_METHOD_MUL_UI,          (gr_funcptr) _gr_fmpz_mod_mul_ui},
    {GR_METHOD_ADDMUL,          (gr_funcptr) _gr_fmpz_mod_addmul},
    {GR_METHOD_SUBMUL,          (gr_funcptr) _gr_fmpz_mod_submul},
    {GR_METHOD_MUL_TWO,         (gr_funcptr) _gr_fmpz_mod_mul_two},
    {GR_METHOD_SQR,             (gr_funcptr) _gr_fmpz_mod_sqr},
    {GR_METHOD_DIV,             (gr_funcptr) _gr_fmpz_mod_div},
    {GR_METHOD_DIV_NONUNIQUE,   (gr_funcptr) _gr_fmpz_mod_div_nonunique},
    {GR_METHOD_DIVIDES,         (gr_funcptr) _gr_fmpz_mod_divides},
    {GR_METHOD_IS_INVERTIBLE,   (gr_funcptr) _gr_fmpz_mod_is_invertible},
    {GR_METHOD_INV,             (gr_funcptr) _gr_fmpz_mod_inv},
    {GR_METHOD_POW_UI,          (gr_funcptr) _gr_fmpz_mod_pow_ui},
    {GR_METHOD_POW_FMPZ,        (gr_funcptr) _gr_fmpz_mod_pow_fmpz},
    {GR_METHOD_SQRT,            (gr_funcptr) _gr_fmpz_mod_sqrt},
    {GR_METHOD_IS_SQUARE,       (gr_funcptr) _gr_fmpz_mod_is_square},
    {GR_METHOD_FQ_PTH_ROOT,     (gr_funcptr) _gr_fmpz_mod_set},
    {GR_METHOD_CTX_FQ_PRIME,    (gr_funcptr) _gr_fmpz_mod_ctx_fq_prime},
    {GR_METHOD_CTX_CARDINALITY_FMPZ, (gr_funcptr) _gr_fmpz_mod_ctx_cardinality_fmpz},
    {GR_METHOD_CTX_FQ_DEGREE,   (gr_funcptr) gr_generic_ctx_fq_degree_prime_field},
    {GR_METHOD_CTX_FQ_ORDER,    (gr_funcptr) gr_generic_ctx_fq_order_prime_field},
    {GR_METHOD_VEC_INIT,        (gr_funcptr) _gr_fmpz_mod_vec_init},
    {GR_METHOD_VEC_CLEAR,       (gr_funcptr) _gr_fmpz_mod_vec_clear},
    {GR_METHOD_VEC_SET,         (gr_funcptr) _gr_fmpz_mod_vec_set},
    {GR_METHOD_VEC_SWAP,        (gr_funcptr) _gr_fmpz_mod_vec_swap},
    {GR_METHOD_VEC_ZERO,        (gr_funcptr) _gr_fmpz_mod_vec_zero},
    {GR_METHOD_VEC_NORMALISE,   (gr_funcptr) _gr_fmpz_mod_vec_normalise},
    {GR_METHOD_POLY_SET_LENGTH_NORMALISE, (gr_funcptr) _gr_fmpz_mod_poly_set_length_normalise},
    {GR_METHOD_VEC_NEG,         (gr_funcptr) _gr_fmpz_mod_vec_neg},
    {GR_METHOD_VEC_ADD,         (gr_funcptr) _gr_fmpz_mod_vec_add},
    {GR_METHOD_VEC_SUB,         (gr_funcptr) _gr_fmpz_mod_vec_sub},
    {GR_METHOD_VEC_MUL_SCALAR,  (gr_funcptr) _gr_fmpz_mod_vec_mul_scalar},
    {GR_METHOD_SCALAR_MUL_VEC,  (gr_funcptr) _gr_fmpz_mod_scalar_mul_vec},
    {GR_METHOD_VEC_ADDMUL_SCALAR,    (gr_funcptr) _gr_fmpz_mod_vec_addmul_scalar},

    {GR_METHOD_VEC_DOT,         (gr_funcptr) _gr_fmpz_mod_vec_dot},
    {GR_METHOD_VEC_DOT_REV,     (gr_funcptr) _gr_fmpz_mod_vec_dot_rev},
    {GR_METHOD_POLY_MULLOW,     (gr_funcptr) _gr_fmpz_mod_poly_mullow},
    {GR_METHOD_POLY_FACTOR,     (gr_funcptr) _gr_poly_factor_finite_field_method},
    {GR_METHOD_POLY_MULMID,     (gr_funcptr) _gr_fmpz_mod_poly_mulmid},
    {GR_METHOD_POLY_INV_SERIES, (gr_funcptr) _gr_fmpz_mod_poly_inv_series},
    {GR_METHOD_POLY_DIV_SERIES, (gr_funcptr) _gr_fmpz_mod_poly_div_series},
    {GR_METHOD_POLY_DIVREM,     (gr_funcptr) _gr_fmpz_mod_poly_divrem},
    {GR_METHOD_POLY_GCD,        (gr_funcptr) _gr_fmpz_mod_poly_gcd},
    {GR_METHOD_POLY_PREINV_SET, (gr_funcptr) _gr_fmpz_mod_poly_preinv_set},
    {GR_METHOD_POLY_ROOTS,      (gr_funcptr) _gr_fmpz_mod_roots_gr_poly},
    {GR_METHOD_MAT_MUL,         (gr_funcptr) _gr_fmpz_mod_mat_mul},
    {GR_METHOD_MAT_LU,          (gr_funcptr) _gr_fmpz_mod_mat_lu},
    {GR_METHOD_MAT_DET,         (gr_funcptr) _gr_fmpz_mod_mat_det},
    {GR_METHOD_MAT_CHARPOLY,    (gr_funcptr) _gr_fmpz_mod_mat_charpoly},
    {GR_METHOD_MAT_REDUCE_ROW,  (gr_funcptr) _gr_fmpz_mod_mat_reduce_row},
    {0,                         (gr_funcptr) NULL},
};

void
gr_ctx_init_fmpz_mod(gr_ctx_t ctx, const fmpz_t n)
{
    ctx->which_ring = GR_CTX_FMPZ_MOD;
    ctx->sizeof_elem = sizeof(fmpz);

    FMPZ_MOD_CTX(ctx) = flint_malloc(sizeof(fmpz_mod_ctx_struct));
    fmpz_mod_ctx_init(FMPZ_MOD_CTX(ctx), n);
    FMPZ_MOD_IS_PRIME(ctx) = T_UNKNOWN;
    FMPZ_MOD_PRETEND(ctx) = 0;
    FMPZ_MOD_FACTOR(ctx) = NULL;
    fmpz_init(FMPZ_MOD_CTX_A(ctx));

    ctx->size_limit = WORD_MAX;

    ctx->methods = _fmpz_mod_methods;

    if (!_fmpz_mod_methods_initialized)
    {
        gr_method_tab_init(_fmpz_mod_methods, _fmpz_mod_methods_input);
        _fmpz_mod_methods_initialized = 1;
    }
}

void
_gr_ctx_init_fmpz_mod_from_ref(gr_ctx_t ctx, const void * fctx)
{
    ctx->which_ring = GR_CTX_FMPZ_MOD;
    ctx->sizeof_elem = sizeof(fmpz);

    FMPZ_MOD_CTX(ctx) = (fmpz_mod_ctx_struct *) fctx;
    FMPZ_MOD_IS_PRIME(ctx) = T_UNKNOWN;
    FMPZ_MOD_PRETEND(ctx) = 0;
    FMPZ_MOD_FACTOR(ctx) = NULL;
    fmpz_init(FMPZ_MOD_CTX_A(ctx));

    ctx->size_limit = WORD_MAX;

    ctx->methods = _fmpz_mod_methods;

    if (!_fmpz_mod_methods_initialized)
    {
        gr_method_tab_init(_fmpz_mod_methods, _fmpz_mod_methods_input);
        _fmpz_mod_methods_initialized = 1;
    }
}
