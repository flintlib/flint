/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "nmod_poly/impl.h"
#include "nmod_mat.h"
#include "mpn_extras.h"
#include "nmod_poly_mat.h"
#include "gr.h"
#include "gr_vec.h"
#include "gr_mat.h"
#include "thread_pool.h"
#include "gr_poly.h"
#include "gr_generic.h"

static int
_gr_nmod_ctx_write(gr_stream_t out, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    status |= gr_stream_write(out, "Integers mod ");
    status |= gr_stream_write_ui(out, NMOD_CTX(ctx).n);
    status |= gr_stream_write(out, " (_gr_nmod)");
    return status;
}

static truth_t
_gr_nmod_ctx_is_field(const gr_ctx_t ctx)
{
    if (NMOD_IS_PRIME(ctx) != T_UNKNOWN)
        return NMOD_IS_PRIME(ctx);

    return n_is_prime(NMOD_CTX(ctx).n) ? T_TRUE : T_FALSE;
}

static int
_gr_nmod_ctx_set_is_field(gr_ctx_t ctx, truth_t is_field)
{
    NMOD_IS_PRIME(ctx) = is_field;
    return GR_SUCCESS;
}

static void
_gr_nmod_init(ulong * x, const gr_ctx_t ctx)
{
    x[0] = 0;
}

static void
_gr_nmod_clear(ulong * x, const gr_ctx_t ctx)
{
}

static void
_gr_nmod_swap(ulong * x, ulong * y, const gr_ctx_t ctx)
{
    ulong t;
    t = *x;
    *x = *y;
    *y = t;
}

static void
_gr_nmod_set_shallow(ulong * res, const ulong * x, const gr_ctx_t ctx)
{
    *res = *x;
}

static int
_gr_nmod_randtest(ulong * res, flint_rand_t state, const gr_ctx_t ctx)
{
    res[0] = n_randtest(state) % NMOD_CTX(ctx).n;
    return GR_SUCCESS;
}

static int
_gr_nmod_write(gr_stream_t out, const ulong * x, const gr_ctx_t ctx)
{
    return gr_stream_write_ui(out, x[0]);
}

static int
_gr_nmod_zero(ulong * x, const gr_ctx_t ctx)
{
    x[0] = 0;
    return GR_SUCCESS;
}

static int
_gr_nmod_one(ulong * x, const gr_ctx_t ctx)
{
    x[0] = (NMOD_CTX(ctx).n != 1);
    return GR_SUCCESS;
}

static int
_gr_nmod_set_si(ulong * res, slong v, const gr_ctx_t ctx)
{
    res[0] = nmod_set_si(v, NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_set_ui(ulong * res, ulong v, const gr_ctx_t ctx)
{
    res[0] = nmod_set_ui(v, NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_set_fmpz(ulong * res, const fmpz_t v, const gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    res[0] = fmpz_get_nmod(v, mod);
    return GR_SUCCESS;
}

static int
_gr_nmod_get_fmpz(fmpz_t res, const ulong * x, const gr_ctx_t ctx)
{
    fmpz_set_ui(res, x[0]);
    return GR_SUCCESS;
}


/*
    Pretending to be a field: an operation which needs the inverse of a
    nonzero non-unit x records the factor gcd(x, n) of the modulus (the
    first one found) and fails with GR_UNABLE instead of GR_DOMAIN.
*/
static truth_t
_gr_nmod_ctx_is_pretend_field(gr_ctx_t ctx)
{
    ulong p;
    _gr_ctx_zero_divisor_lock();
    p = NMOD_PRETEND(ctx);
    _gr_ctx_zero_divisor_unlock();
    if (p != 0)
        return T_TRUE;
    return (gr_ctx_is_field(ctx) == T_TRUE) ? T_TRUE : T_FALSE;
}

static int
_gr_nmod_ctx_set_is_pretend_field(gr_ctx_t ctx, truth_t is_pretend_field)
{
    _gr_ctx_zero_divisor_lock();
    if (is_pretend_field == T_TRUE)
    {
        if (NMOD_PRETEND(ctx) == 0)
            NMOD_PRETEND(ctx) = 1;
    }
    else
    {
        NMOD_PRETEND(ctx) = 0;
    }
    _gr_ctx_zero_divisor_unlock();
    return GR_SUCCESS;
}

/* the status for a failed inversion of x: GR_DOMAIN for zero (or when
   not pretending), otherwise GR_UNABLE with gcd(x, n) recorded */
static int
_gr_nmod_nonunit(ulong x, const gr_ctx_t ctx)
{
    ulong g;
    int status = GR_DOMAIN;

    if (x == 0)
        return GR_DOMAIN;

    _gr_ctx_zero_divisor_lock();
    if (NMOD_PRETEND(ctx) != 0)
    {
        if (NMOD_PRETEND(ctx) == 1)
        {
            g = n_gcd(x, NMOD_CTX(ctx).n);
            if (g != 1 && g != NMOD_CTX(ctx).n)
                NMOD_PRETEND((gr_ctx_struct *) ctx) = g;
        }
        status = GR_UNABLE;
    }
    _gr_ctx_zero_divisor_unlock();
    return status;
}

static int
_gr_nmod_ctx_recover_zero_divisor(ulong * res, gr_ctx_t ctx)
{
    ulong p;
    _gr_ctx_zero_divisor_lock();
    p = NMOD_PRETEND(ctx);
    _gr_ctx_zero_divisor_unlock();
    if (p > 1)
    {
        res[0] = p;
        return GR_SUCCESS;
    }
    res[0] = 0;
    return GR_UNABLE;
}

static int
_gr_nmod_inv(ulong * res, const ulong * x, const gr_ctx_t ctx)
{
    ulong r, g;

    /* todo: also handle -1 fast? */
    if (x[0] == 1)
    {
        res[0] = x[0];
        return GR_SUCCESS;
    }

    g = n_gcdinv(&r, x[0], NMOD_CTX(ctx).n);
    if (g == 1)
    {
        res[0] = r;
        return GR_SUCCESS;
    }
    else
    {
        res[0] = 0;
        return _gr_nmod_nonunit(x[0], ctx);
    }
}

#include "fmpz_mod.h"

/* todo: public interface */

typedef struct
{
    fmpz_mod_ctx_struct ctx;
    truth_t is_prime;
}
fmpz_mod_ctx_extended_struct;

#define FMPZ_MOD_CTX(ring_ctx) (&(((fmpz_mod_ctx_extended_struct *)(GR_CTX_DATA_AS_PTR(ring_ctx)))->ctx))

static int
_gr_nmod_set_other(ulong * res, gr_ptr v, gr_ctx_t v_ctx, const gr_ctx_t ctx)
{
    if (v_ctx->which_ring == GR_CTX_NMOD)
    {
        if (NMOD_CTX(v_ctx).n == NMOD_CTX(ctx).n)
            res[0] = *((ulong *) v);
        else if (NMOD_CTX(v_ctx).n % NMOD_CTX(ctx).n == 0)
            NMOD_RED(res[0], *((ulong *) v), NMOD_CTX(ctx));
        else
            return GR_DOMAIN;

        return GR_SUCCESS;
    }

    if (v_ctx->which_ring == GR_CTX_NMOD_REDC || v_ctx->which_ring == GR_CTX_NMOD_REDC_FAST)
    {
        if (GR_NMOD_REDC_N(v_ctx) == NMOD_CTX(ctx).n)
            res[0] = nmod_redc_get_nmod(((ulong *) v)[0], GR_NMOD_REDC_CTX(v_ctx));
        else if (GR_NMOD_REDC_N(v_ctx) % NMOD_CTX(ctx).n == 0)
        {
            res[0] = nmod_redc_get_nmod(((ulong *) v)[0], GR_NMOD_REDC_CTX(v_ctx));
            NMOD_RED(res[0], res[0], NMOD_CTX(ctx));
        }
        else
            return GR_DOMAIN;

        return GR_SUCCESS;
    }

    if (v_ctx->which_ring == GR_CTX_FMPZ_MOD)
    {
        if (fmpz_equal_ui(FMPZ_MOD_CTX(v_ctx)->n, NMOD_CTX(ctx).n))
            res[0] = fmpz_get_ui(v);
        else if (fmpz_fdiv_ui(FMPZ_MOD_CTX(v_ctx)->n, NMOD_CTX(ctx).n) == 0)
            res[0] = fmpz_get_nmod(v, NMOD_CTX(ctx));
        else
            return GR_DOMAIN;

        return GR_SUCCESS;
    }

    if (v_ctx->which_ring == GR_CTX_FMPZ)
    {
        res[0] = fmpz_get_nmod(v, NMOD_CTX(ctx));
        return GR_SUCCESS;
    }

    if (v_ctx->which_ring == GR_CTX_FMPQ)
    {
        ulong a, b;
        int status;
        const fmpq * q = v;

        if (fmpz_is_one(fmpq_denref(q)))
        {
            res[0] = fmpz_get_nmod(fmpq_numref(q), NMOD_CTX(ctx));
        }
        else
        {
            b = fmpz_get_nmod(fmpq_denref(q), NMOD_CTX(ctx));
            status = _gr_nmod_inv(&b, &b, ctx);
            if (status != GR_SUCCESS)
                return status;

            a = fmpz_get_nmod(fmpq_numref(q), NMOD_CTX(ctx));
            res[0] = nmod_mul(a, b, NMOD_CTX(ctx));
        }

        return GR_SUCCESS;
    }

    return GR_UNABLE;
}

static truth_t
_gr_nmod_is_zero(const ulong * x, const gr_ctx_t ctx)
{
    return (x[0] == 0) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_nmod_is_one(const ulong * x, const gr_ctx_t ctx)
{
    return (x[0] == (NMOD_CTX(ctx).n != 1)) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_nmod_is_neg_one(const ulong * x, const gr_ctx_t ctx)
{
    return (x[0] == NMOD_CTX(ctx).n - 1) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_nmod_equal(const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    return (x[0] == y[0]) ? T_TRUE : T_FALSE;
}

static int
_gr_nmod_set(ulong * res, const ulong * x, const gr_ctx_t ctx)
{
    res[0] = x[0];
    return GR_SUCCESS;
}

static int
_gr_nmod_neg(ulong * res, const ulong * x, const gr_ctx_t ctx)
{
    res[0] = nmod_neg(x[0], NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_add(ulong * res, const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    res[0] = nmod_add(x[0], y[0], NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_add_ui(ulong * res, const ulong * x, ulong y, const gr_ctx_t ctx)
{
    res[0] = nmod_add(x[0], nmod_set_ui(y, NMOD_CTX(ctx)), NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_add_si(ulong * res, const ulong * x, slong y, const gr_ctx_t ctx)
{
    res[0] = nmod_add(x[0], nmod_set_si(y, NMOD_CTX(ctx)), NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_sub(ulong * res, const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    res[0] = nmod_sub(x[0], y[0], NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_sub_ui(ulong * res, const ulong * x, ulong y, const gr_ctx_t ctx)
{
    res[0] = nmod_sub(x[0], nmod_set_ui(y, NMOD_CTX(ctx)), NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_sub_si(ulong * res, const ulong * x, slong y, const gr_ctx_t ctx)
{
    res[0] = nmod_sub(x[0], nmod_set_si(y, NMOD_CTX(ctx)), NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_mul(ulong * res, const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    res[0] = nmod_mul(x[0], y[0], NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_mul_ui(ulong * res, const ulong * x, ulong y, const gr_ctx_t ctx)
{
/*
    res[0] = nmod_mul(x[0], nmod_set_ui(y, NMOD_CTX(ctx)), NMOD_CTX(ctx));
*/
    res[0] = n_mulmod2_preinv(x[0], y, NMOD_CTX(ctx).n, NMOD_CTX(ctx).ninv);
    return GR_SUCCESS;
}

static int
_gr_nmod_mul_si(ulong * res, const ulong * x, slong y, const gr_ctx_t ctx)
{
/*
    res[0] = nmod_mul(x[0], nmod_set_si(y, NMOD_CTX(ctx)), NMOD_CTX(ctx));
*/
    if (y >= 0)
        res[0] = n_mulmod2_preinv(x[0], y, NMOD_CTX(ctx).n, NMOD_CTX(ctx).ninv);
    else
        res[0] = nmod_neg(n_mulmod2_preinv(x[0], -y, NMOD_CTX(ctx).n, NMOD_CTX(ctx).ninv), NMOD_CTX(ctx));

    return GR_SUCCESS;
}

static int
_gr_nmod_mul_fmpz(ulong * res, const ulong * x, const fmpz_t y, const gr_ctx_t ctx)
{
    if (!COEFF_IS_MPZ(*y))
    {
        if (*y >= 0)
            res[0] = n_mulmod2_preinv(x[0], *y, NMOD_CTX(ctx).n, NMOD_CTX(ctx).ninv);
        else
            res[0] = nmod_neg(n_mulmod2_preinv(x[0], -*y, NMOD_CTX(ctx).n, NMOD_CTX(ctx).ninv), NMOD_CTX(ctx));
    }
    else
    {
        res[0] = nmod_mul(x[0], fmpz_get_nmod(y, NMOD_CTX(ctx)), NMOD_CTX(ctx));
    }

    return GR_SUCCESS;
}

static int
_gr_nmod_addmul(ulong * res, const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    res[0] = nmod_addmul(res[0], x[0], y[0], NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_submul(ulong * res, const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    res[0] = nmod_addmul(res[0], x[0], nmod_neg(y[0], NMOD_CTX(ctx)), NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_mul_two(ulong * res, const ulong * x, const gr_ctx_t ctx)
{
    return _gr_nmod_add(res, x, x, ctx);
}

static int
_gr_nmod_sqr(ulong * res, const ulong * x, const gr_ctx_t ctx)
{
    return _gr_nmod_mul(res, x, x, ctx);
}

static int
_gr_nmod_div(ulong * res, const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    ulong t;
    int status;

    status = _gr_nmod_inv(&t, y, ctx);

    if (status == GR_SUCCESS)
        _gr_nmod_mul(res, x, &t, ctx);

    return status;
}

static int
_gr_nmod_div_si(ulong * res, const ulong * x, slong y, const gr_ctx_t ctx)
{
    ulong c = nmod_set_si(y, NMOD_CTX(ctx));

    return _gr_nmod_div(res, x, &c, ctx);
}

static int
_gr_nmod_div_ui(ulong * res, const ulong * x, ulong y, const gr_ctx_t ctx)
{
    ulong c = nmod_set_ui(y, NMOD_CTX(ctx));

    return _gr_nmod_div(res, x, &c, ctx);
}

static int
_gr_nmod_div_fmpz(ulong * res, const ulong * x, const fmpz_t y, const gr_ctx_t ctx)
{
    ulong c = fmpz_get_nmod(y, NMOD_CTX(ctx));

    return _gr_nmod_div(res, x, &c, ctx);
}

static truth_t
_gr_nmod_is_invertible(const ulong * x, const gr_ctx_t ctx)
{
    ulong r, g;
    g = n_gcdinv(&r, x[0], NMOD_CTX(ctx).n);
    if (g == 1)
        return T_TRUE;
    return (_gr_nmod_nonunit(x[0], ctx) == GR_UNABLE) ? T_UNKNOWN : T_FALSE;
}

static truth_t
_gr_nmod_divides(const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    ulong t;

    /* (pretending: a nonzero non-unit x is a zero divisor to report) */
    if (x[0] != 0 && n_gcd(x[0], NMOD_CTX(ctx).n) != 1 &&
        _gr_nmod_nonunit(x[0], ctx) == GR_UNABLE)
        return T_UNKNOWN;

    return nmod_divides(&t, y[0], x[0], NMOD_CTX(ctx)) ? T_TRUE : T_FALSE;
}

static int
_gr_nmod_div_nonunique(ulong * res, const ulong * x, const ulong * y, const gr_ctx_t ctx)
{
    ulong t;
    int status;

    status = _gr_nmod_inv(&t, y, ctx);

    if (status == GR_SUCCESS)
    {
        _gr_nmod_mul(res, x, &t, ctx);
    }
    else if (status == GR_DOMAIN)
    {
        status = nmod_divides(res, *x, *y, NMOD_CTX(ctx)) ? GR_SUCCESS : GR_DOMAIN;
    }

    return status;
}

static int
_gr_nmod_mul_2exp_si(ulong * res, ulong * x, slong y, const gr_ctx_t ctx)
{
    ulong c, m = NMOD_CTX(ctx).n;

    if (y >= 0)
    {
        if ((ulong) y <= NMOD_CTX(ctx).norm)
        {
            res[0] = nmod_set_ui(x[0] << (ulong) y, NMOD_CTX(ctx));
        }
        else
        {
            c = nmod_2_pow_ui(y, NMOD_CTX(ctx));
            res[0] = nmod_mul(x[0], c, NMOD_CTX(ctx));
        }
    }
    else
    {
        if (m == 1)
        {
            res[0] = 0;
            return GR_SUCCESS;
        }

        if (m % 2 == 0)
            return _gr_nmod_nonunit(2 % m, ctx);

        /* quickly construct 1/2 */
        c = (m - 1) / 2 + 1;

        c = nmod_pow_ui(c, -y, NMOD_CTX(ctx));
        res[0] = nmod_mul(x[0], c, NMOD_CTX(ctx));
    }

    return GR_SUCCESS;
}

static int
_gr_nmod_sqrt(ulong * res, const ulong * x, gr_ctx_t ctx)
{
    if (x[0] <= 1)
    {
        res[0] = x[0];
        return GR_SUCCESS;
    }

    /* todo: implement the general case */
    if (gr_ctx_is_field(ctx) != T_TRUE)
        return GR_UNABLE;

    if (nmod_sqrt(res, x[0], NMOD_CTX(ctx)))
        return GR_SUCCESS;
    else
        return GR_DOMAIN;
}

static truth_t
_gr_nmod_is_square(const ulong * x, gr_ctx_t ctx)
{
    if (x[0] <= 1)
        return T_TRUE;

    /* todo: implement the general case */
    if (gr_ctx_is_field(ctx) != T_TRUE)
        return T_UNKNOWN;

    /* the modulus is an odd prime, and the Jacobi symbol is cheaper
       than computing a square root */
    return (n_jacobi_unsigned(x[0], NMOD_CTX(ctx).n) == 1) ? T_TRUE : T_FALSE;
}

static int
_gr_nmod_pow_ui(ulong * res, const ulong * x, ulong y, const gr_ctx_t ctx)
{
    res[0] = nmod_pow_ui(x[0], y, NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_pow_fmpz(ulong * res, const ulong * x, const fmpz_t y, gr_ctx_t ctx)
{
    if (fmpz_sgn(y) < 0)
    {
        return gr_generic_pow_fmpz(res, x, y, ctx);
    }
    else
    {
        res[0] = nmod_pow_fmpz(x[0], y, NMOD_CTX(ctx));
        return GR_SUCCESS;
    }
}

static int
_gr_nmod_ctx_fq_prime(fmpz_t res, gr_ctx_t ctx)
{
    fmpz_set_ui(res, NMOD_CTX(ctx).n);
    return GR_SUCCESS;
}

/* Z/nZ has n elements, whether or not n is prime */
static int
_gr_nmod_ctx_cardinality_fmpz(fmpz_t res, gr_ctx_t ctx)
{
    fmpz_set_ui(res, NMOD_CTX(ctx).n);
    return GR_SUCCESS;
}

static void
_gr_nmod_vec_init(ulong * res, slong len, gr_ctx_t ctx)
{
    slong i;

    for (i = 0; i < len; i++)
        res[i] = 0;
}

/* Shallow element storage: truncated coefficients need not be cleared. */
static void
_gr_nmod_poly_set_length_normalise(gr_poly_struct * poly, slong len, gr_ctx_t FLINT_UNUSED(ctx))
{
    ulong * coeffs = poly->coeffs;

    while (len > 0 && (coeffs[len - 1] == 0))
        len--;

    poly->length = len;
}

static int
_gr_nmod_vec_zero(ulong * res, slong len, gr_ctx_t FLINT_UNUSED(ctx))
{
    slong i;

    for (i = 0; i < len; i++)
        res[i] = 0;

    return GR_SUCCESS;
}

static void
_gr_nmod_vec_clear(ulong * res, slong len, gr_ctx_t ctx)
{
}

static int
_gr_nmod_vec_set(ulong * res, const ulong * vec, slong len, gr_ctx_t ctx)
{
    slong i;

    for (i = 0; i < len; i++)
        res[i] = vec[i];

    return GR_SUCCESS;
}

static int
_gr_nmod_vec_normalise(slong * res, const ulong * vec, slong len, gr_ctx_t ctx)
{
    while (len > 0 && vec[len - 1] == 0)
        len--;

    res[0] = len;
    return GR_SUCCESS;
}

static slong
_gr_nmod_vec_normalise_weak(const ulong * vec, slong len, gr_ctx_t ctx)
{
    while (len > 0 && vec[len - 1] == 0)
        len--;

    return len;
}

static int
_gr_nmod_vec_neg(ulong * res, const ulong * vec, slong len, gr_ctx_t ctx)
{
    slong i;
    nmod_t mod = NMOD_CTX(ctx);

    for (i = 0; i < len; i++)
        res[i] = nmod_neg(vec[i], mod);

    return GR_SUCCESS;
}

static int
_gr_nmod_vec_add(ulong * res, const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    slong i;
    nmod_t mod = NMOD_CTX(ctx);

    for (i = 0; i < len; i++)
        res[i] = nmod_add(vec1[i], vec2[i], mod);

    return GR_SUCCESS;
}

static int
_gr_nmod_vec_sub(ulong * res, const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    slong i;
    nmod_t mod = NMOD_CTX(ctx);

    for (i = 0; i < len; i++)
        res[i] = nmod_sub(vec1[i], vec2[i], mod);

    return GR_SUCCESS;
}

static int
_gr_nmod_vec_mul(ulong * res, const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    _nmod_vec_mul(res, vec1, vec2, len, NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_mul_scalar(ulong * res, const ulong * vec1, slong len, const ulong * c, gr_ctx_t ctx)
{
    _nmod_vec_scalar_mul_nmod(res, vec1, len, c[0], NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_scalar_mul_vec(ulong * res, ulong * c, const ulong * vec1, slong len, gr_ctx_t ctx)
{
    _nmod_vec_scalar_mul_nmod(res, vec1, len, c[0], NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_mul_scalar_si(ulong * res, const ulong * vec1, slong len, slong c, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    _nmod_vec_scalar_mul_nmod(res, vec1, len, nmod_set_si(c, mod), NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_mul_scalar_ui(ulong * res, const ulong * vec1, slong len, ulong c, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    _nmod_vec_scalar_mul_nmod(res, vec1, len, nmod_set_ui(c, mod), NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_mul_scalar_fmpz(ulong * res, const ulong * vec1, slong len, const fmpz_t c, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    _nmod_vec_scalar_mul_nmod(res, vec1, len, fmpz_get_nmod(c, mod), NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_mul_scalar_2exp_si(ulong * res, const ulong * vec1, slong len, slong c, gr_ctx_t ctx)
{
    ulong t[1];
    int status = GR_SUCCESS;

    if (c == 1)
        return _gr_nmod_vec_add(res, vec1, vec1, len, ctx);

    status |= _gr_nmod_one(t, ctx);
    status |= _gr_nmod_mul_2exp_si(t, t, c, ctx);
    status |= _gr_nmod_vec_mul_scalar(res, vec1, len, t, ctx);
    return status;
}

static int
_gr_nmod_vec_addmul_scalar(ulong * res, const ulong * vec1, slong len, const ulong * c, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    _nmod_vec_scalar_addmul_nmod(res, vec1, len, c[0], mod);
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_submul_scalar(ulong * res, const ulong * vec1, slong len, const ulong * c, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    _nmod_vec_scalar_addmul_nmod(res, vec1, len, nmod_neg(c[0], mod), mod);
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_addmul_scalar_si(ulong * res, const ulong * vec1, slong len, slong c, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    _nmod_vec_scalar_addmul_nmod(res, vec1, len, nmod_set_si(c, mod), mod);
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_submul_scalar_si(ulong * res, const ulong * vec1, slong len, slong c, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    _nmod_vec_scalar_addmul_nmod(res, vec1, len, nmod_neg(nmod_set_si(c, mod), mod), mod);
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_sum(ulong * res, const ulong * vec, slong len, gr_ctx_t ctx)
{
    ulong hi, lo;
    slong i;
    nmod_t mod = NMOD_CTX(ctx);

    if (len < 10)
    {
        lo = 0;
        for (i = 0; i < len; i++)
            lo = nmod_add(lo, vec[i], mod);
    }
    else
    {
        umul_ppmm(hi, lo, mod.n, len);

        if (hi == 0)
        {
            lo = vec[0];
            for (i = 1; i < len; i++)
                lo += vec[i];

            NMOD_RED(lo, lo, mod);
        }
        else
        {
            lo = vec[0];
            hi = 0;

            for (i = 1; i < len; i++)
                add_ssaaaa(hi, lo, hi, lo, 0, vec[i]);

            NMOD2_RED2(lo, hi, lo, mod);
        }
    }

    res[0] = lo;
    return GR_SUCCESS;
}

static int
_gr_nmod_vec_product(ulong * res, const ulong * vec, slong len, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);

    if (len <= 2)
    {
        if (len == 2)
            res[0] = nmod_mul(vec[0], vec[1], mod);
        else if (len == 1)
            res[0] = vec[0];
        else
            res[0] = (mod.n != 1);
    }
    else
    {
        ulong p;
        slong i;

        if (mod.norm == 0)
        {
            p = _nmod_mul_fullword(vec[0], vec[1], mod);

            for (i = 2; i < len; i++)
                p = _nmod_mul_fullword(p, vec[i], mod);
        }
        else if (NMOD_IS_HALFLIMB(mod))
        {
            p = _nmod_mul_halflimb(vec[0], vec[1], mod);

            for (i = 2; i < len; i++)
                p = _nmod_mul_halflimb(p, vec[i], mod);
        }
        else
        {
            p = nmod_mul(vec[0], vec[1], mod);

            for (i = 2; i < len; i++)
                p = nmod_mul(p, vec[i], mod);
        }

        res[0] = p;
    }

    return GR_SUCCESS;
}


static int
__gr_nmod_vec_dot(ulong * res, const ulong * initial, int subtract, const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    ulong s;
    dot_params_t params;
    nmod_t mod;

    if (len == 0)
    {
        if (initial == NULL)
            _gr_nmod_zero(res, ctx);
        else
            _gr_nmod_set(res, initial, ctx);
        return GR_SUCCESS;
    }

    mod = NMOD_CTX(ctx);
    params = _nmod_vec_dot_params(len, mod);
    s = _nmod_vec_dot(vec1, vec2, len, mod, params);

    if (initial == NULL)
    {
        if (subtract)
            s = nmod_neg(s, mod);
    }
    else
    {
        if (subtract)
            s = nmod_sub(initial[0], s, mod);
        else
            s = nmod_add(initial[0], s, mod);
    }

    *res = s;

    return GR_SUCCESS;
}

static int
__gr_nmod_vec_dot_rev(ulong * res, const ulong * initial, int subtract, const ulong * vec1, const ulong * vec2, slong len, gr_ctx_t ctx)
{
    ulong s;
    dot_params_t params;
    nmod_t mod;

    if (len == 0)
    {
        if (initial == NULL)
            _gr_nmod_zero(res, ctx);
        else
            _gr_nmod_set(res, initial, ctx);
        return GR_SUCCESS;
    }

    mod = NMOD_CTX(ctx);
    params = _nmod_vec_dot_params(len, mod);
    s = _nmod_vec_dot_rev(vec1, vec2, len, mod, params);

    if (initial == NULL)
    {
        if (subtract)
            s = nmod_neg(s, mod);
    }
    else
    {
        if (subtract)
            s = nmod_sub(initial[0], s, mod);
        else
            s = nmod_add(initial[0], s, mod);
    }

    *res = s;

    return GR_SUCCESS;
}

static int
__gr_nmod_vec_dot_strided(ulong * res, const ulong * initial, int subtract, const ulong * vec1, slong stride1, const ulong * vec2, slong stride2, slong len, gr_ctx_t ctx)
{
    ulong s;
    dot_params_t params;
    nmod_t mod;

    if (len == 0)
    {
        if (initial == NULL)
            _gr_nmod_zero(res, ctx);
        else
            _gr_nmod_set(res, initial, ctx);
        return GR_SUCCESS;
    }

    mod = NMOD_CTX(ctx);
    params = _nmod_vec_dot_params(len, mod);
    s = _nmod_vec_dot_strided(vec1, stride1, vec2, stride2, len, mod, params);

    if (initial == NULL)
    {
        if (subtract)
            s = nmod_neg(s, mod);
    }
    else
    {
        if (subtract)
            s = nmod_sub(initial[0], s, mod);
        else
            s = nmod_add(initial[0], s, mod);
    }

    *res = s;

    return GR_SUCCESS;
}

/* todo: better algorithms for large len */
static int
_gr_nmod_vec_reciprocals(ulong * res, slong len, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    slong k;
    ulong c2;

    if (len <= 1)
    {
        if (len == 1)
            res[0] = (mod.n != 1);
        return GR_SUCCESS;
    }

    /* (1/n is undefined: a domain error also in a field) */
    if (mod.n <= (ulong) len)
        return GR_DOMAIN;

    if (mod.n % 2 == 0)
        return _gr_nmod_nonunit(2, ctx);

    res[0] = 1;
    res[1] = c2 = (mod.n - 1) / 2 + 1;;

    for (k = 3; k <= len; k += 2)
    {
        if (n_gcdinv(res + k - 1, k, mod.n) != 1)
            return _gr_nmod_nonunit(k, ctx);
    }

    for (k = 4; k <= len; k += 2)
        res[k - 1] = nmod_mul(res[k / 2 - 1], c2, mod);

    return GR_SUCCESS;
}


/* implemented in gr/nmod_transformed_poly.c */
/* 2x2 matrix products inside hgcd: from this entry length on, reusing the
   fft_small transforms of the 8 inputs beats Strassen (single-threaded
   tuning; the transform and export stages also thread internally when
   the pool has workers) */

static int
_gr_nmod_poly_mullow(ulong * res,
    const ulong * poly1, slong len1,
    const ulong * poly2, slong len2, slong n, gr_ctx_t ctx)
{
    if (len1 + len2 - 1 == n)
    {
        if (len1 >= len2)
            _nmod_poly_mul(res, poly1, len1, poly2, len2, NMOD_CTX(ctx));
        else
            _nmod_poly_mul(res, poly2, len2, poly1, len1, NMOD_CTX(ctx));
    }
    else
    {
        if (len1 >= len2)
            _nmod_poly_mullow(res, poly1, len1, poly2, len2, n, NMOD_CTX(ctx));
        else
            _nmod_poly_mullow(res, poly2, len2, poly1, len1, n, NMOD_CTX(ctx));
    }

    return GR_SUCCESS;
}

static int
_gr_nmod_poly_mulmid(ulong * res,
    const ulong * poly1, slong len1,
    const ulong * poly2, slong len2, slong nlo, slong nhi, gr_ctx_t ctx)
{
    _nmod_poly_mulmid(res, poly1, len1, poly2, len2, nlo, nhi, NMOD_CTX(ctx));
    return GR_SUCCESS;
}

/* fixme: duplicates _nmod_poly_divrem for error handling */
/* Division by a precomputed sparse modulus, with the inner loops of
   _nmod_poly_divrem_try_sparse. Q may be NULL. */
static int
_gr_nmod_poly_divrem_preinv(nn_ptr Q, nn_ptr R, nn_srcptr A, slong lenA,
    const gr_poly_preinv_struct * P, gr_ctx_t ctx)
{
    nmod_t mod = NMOD_CTX(ctx);
    slong i, j, k, n, nz;
    const slong * exps;
    nn_srcptr coeffs;
    ulong c, lcinv, negcbound;
    nn_ptr r;
    TMP_INIT;

    if (P->kind != GR_POLY_PREINV_SPARSE)
        return gr_generic_poly_divrem_preinv(Q, R, A, lenA, P, ctx);

    n = P->lenf - 1;
    nz = P->nz;
    exps = P->exps;
    coeffs = P->coeffs;
    lcinv = P->monic ? 1 : *((nn_srcptr) P->lcinv);

    /* all coefficients -1 (i.e. all coefficients of f equal to 1)? */
    negcbound = 0;
    for (k = 0; k < nz; k++)
        negcbound |= (mod.n - coeffs[k]);

    TMP_START;
    r = TMP_ALLOC(lenA * sizeof(ulong));
    _nmod_vec_set(r, A, lenA);

    if (mod.n == 2)
    {
        for (i = lenA - 1; i >= n; i--)
        {
            c = r[i];
            if (Q != NULL) Q[i - n] = c;
            for (k = nz - 1; k >= 0; k--)
            {
                j = exps[k];
                r[j + i - n] ^= c;
            }
        }
    }
    else if (negcbound == 1 && P->monic)
    {
        for (i = lenA - 1; i >= n; i--)
        {
            c = r[i];
            if (Q != NULL) Q[i - n] = c;
            for (k = nz - 1; k >= 0; k--)
            {
                j = exps[k];
                r[j + i - n] = nmod_sub(r[j + i - n], c, mod);
            }
        }
    }
    else if (NMOD_BITS(mod) < FLINT_BITS / 2)
    {
        ulong ninv = n_barrett_precomp_preinv(mod.n, mod.ninv);

        for (i = lenA - 1; i >= n; i--)
        {
            c = r[i];
            if (Q != NULL) Q[i - n] = P->monic ? c : nmod_mul(c, lcinv, mod);
            for (k = nz - 1; k >= 0; k--)
            {
                j = exps[k];
                r[j + i - n] = n_mod_barrett(r[j + i - n] + c * coeffs[k], mod.n, ninv);
            }
        }
    }
    else
    {
        for (i = lenA - 1; i >= n; i--)
        {
            c = r[i];
            if (Q != NULL) Q[i - n] = P->monic ? c : nmod_mul(c, lcinv, mod);
            for (k = nz - 1; k >= 0; k--)
            {
                j = exps[k];
                r[j + i - n] = nmod_addmul(r[j + i - n], c, coeffs[k], mod);
            }
        }
    }

    _nmod_vec_set(R, r, n);
    TMP_END;

    return GR_SUCCESS;
}

/* Long dense moduli use the transformed representation (which needs
   fft_small). Measured crossover (mulmod, Newton vs transformed) is
   n ~ 130-190 independently of the modulus size. */
#if FLINT_HAVE_FFT_SMALL
#define NMOD_POLY_PREINV_TRANSFORMED_CUTOFF 160
#else
#define NMOD_POLY_PREINV_TRANSFORMED_CUTOFF WORD_MAX
#endif

/* Selection of the representation of a precomputed modulus. The sparse
   loops above beat Newton division with fft_small multiplication when
   f has at most about 5 nonzero lower terms (matching the cutoff used
   by _nmod_poly_divrem_newton_n_preinv), independently of the size of
   the modulus n. */
static int
_gr_nmod_poly_preinv_set(gr_poly_preinv_struct * P, nn_srcptr f, slong lenf, gr_ctx_t ctx)
{
    slong i, nz;

    /* schoolbook division beats Newton division with a precomputed
       inverse up to this length (measured) */
    if (lenf <= 32)
        return _gr_poly_preinv_set_plain(P, f, lenf, ctx);

    nz = 0;
    for (i = 0; i < lenf - 1 && nz <= 5; i++)
        nz += (f[i] != 0);

    if (nz <= 5)
        return _gr_poly_preinv_set_sparse(P, f, lenf, ctx);

    /* For tiny moduli the fused multiplication packs two coefficients
       per transform slot (up to the length where this is possible) while
       the transformed representation does not, so the latter only wins
       beyond that: measured crossovers (mulmod, fft_small) are length
       ~262144 for p <= 3, ~16384 for p in [4, 15], and ~160 for p >= 16. */
    {
        ulong bits = NMOD_BITS(NMOD_CTX(ctx));
        slong cutoff;

        if (bits >= 5)
            cutoff = NMOD_POLY_PREINV_TRANSFORMED_CUTOFF;
        else if (bits >= 3)
            cutoff = 16384;
        else
            cutoff = 262144;

        if (lenf >= cutoff && _gr_poly_preinv_set_transformed(P, f, lenf, ctx) == GR_SUCCESS)
            return GR_SUCCESS;
    }

    return _gr_poly_preinv_set_newton(P, f, lenf, ctx);
}

/* gcd with nmod_poly's algorithm selection (Euclid with REDC for short
   inputs, half-gcd above a modulus-dependent cutoff); the generic
   fallback handles non-prime moduli */
static int
_gr_nmod_poly_gcd(nn_ptr G, slong * lenG, nn_srcptr A, slong lenA, nn_srcptr B, slong lenB, gr_ctx_t ctx)
{
    if (gr_ctx_is_field(ctx) != T_TRUE)
        return _gr_poly_gcd_generic(G, lenG, A, lenA, B, lenB, ctx);

    *lenG = _nmod_poly_gcd(G, A, lenA, B, lenB, NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_poly_evaluate(nn_ptr res, nn_srcptr poly, slong len, nn_srcptr x, gr_ctx_t ctx)
{
    res[0] = _nmod_poly_evaluate_nmod(poly, len, x[0], NMOD_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nmod_poly_divrem(nn_ptr Q, nn_ptr R, nn_srcptr A, slong lenA,
                                  nn_srcptr B, slong lenB, gr_ctx_t ctx)
{
#if FLINT_BITS == 64 && defined(__AVX2__)
    if (lenA - lenB < 80 || lenB < ((NMOD_BITS(NMOD_CTX(ctx)) <= 27) ? 400 : 80))
#else
    if (lenA - lenB < 80 || lenB < ((NMOD_BITS(NMOD_CTX(ctx)) <= 27) ? 200 : 80))
#endif
    {
        ulong invB;
        int status;

        status = _gr_nmod_inv(&invB, &B[lenB - 1], ctx);
        if (status != GR_SUCCESS)
            return status;

        _nmod_poly_divrem_basecase_preinv1(Q, R, A, lenA, B, lenB, invB, NMOD_CTX(ctx));
        return status;
    }
    else
    {
#if FLINT_HAVE_FFT_SMALL
        return _gr_poly_divrem_newton(Q, R, A, lenA, B, lenB, ctx);
#else
        if (NMOD_BITS(NMOD_CTX(ctx)) >= 16 && lenB >= 1024 && lenA <= 16384)
            return _gr_poly_divrem_divconquer(Q, R, A, lenA, B, lenB, 16, ctx);
        else
            return _gr_poly_divrem_newton(Q, R, A, lenA, B, lenB, ctx);
#endif
    }
}

static int
_gr_nmod_poly_divexact(nn_ptr Q, nn_srcptr A, slong lenA, nn_srcptr B, slong lenB, gr_ctx_t ctx)
{
    slong lenQ = lenA - lenB + 1;

    if (lenB <= 40 || lenQ <= 20)
        return _gr_poly_divexact_basecase(Q, A, lenA, B, lenB, ctx);
    else if (lenB <= 60 || lenQ <= 60)
        return _gr_poly_divexact_basecase_bidirectional(Q, A, lenA, B, lenB, ctx);
    else
        return _gr_poly_divexact_bidirectional(Q, A, lenA, B, lenB, ctx);
}

/* basecase -> Newton cutoffs */
/* todo for builds without fft-small: short-operand cutoffs that grow with n */

/* With fft_small, the cutoffs of the series are set for ranges of the bit
   size of the modulus, where the short products change algorithm: up to
   26, 27-30, 31-32, 33-50, 51-52 and 53-64 bits; one set with AVX512-IFMA,
   whose short products are faster, one for the other processors. Without
   fft_small, for each bit size.

   On operands of length flen much smaller than n, the algorithms in
   O(n flen) (the basecase, Miller's recurrence) beat Newton's iteration up
   to a length that grows with n, as Newton's iteration costs about a
   product of length n: with fft_small, that length is
   min(t[2], max(t[0], n >> t[1])) for the row t of a table of triples. */
#if FLINT_HAVE_FFT_SMALL
static int
_nmod_series_bits_range(slong bits)
{
    return (bits <= 26) ? 0 : (bits <= 30) ? 1 : (bits <= 32) ? 2
         : (bits <= 50) ? 3 : (bits <= 52) ? 4 : 5;
}

static slong
_nmod_series_short_len(const short * t, slong n)
{
    return FLINT_MIN((slong) t[2], FLINT_MAX((slong) t[0], n >> t[1]));
}

# define SERIES_CUTOFF(tab, bits) ((slong) (tab)[_nmod_series_bits_range(bits)])
# define SERIES_SHORT_LEN(tab, bits, n) \
    _nmod_series_short_len((tab)[_nmod_series_bits_range(bits)], (n))
/* Miller's recurrence is not used below 19 bits, where Newton's iteration is faster */
# define SERIES_MILLER_LEN(tab, bits, n) \
    (((bits) <= 18) ? 0 : SERIES_SHORT_LEN(tab, bits, n))
#else
# define SERIES_CUTOFF(tab, bits) ((slong) (tab)[(bits) - 1])
# define SERIES_SHORT_LEN(tab, bits, n) ((slong) (tab)[(bits) - 1])
# define SERIES_MILLER_LEN(tab, bits, n) ((slong) (tab)[(bits) - 1])
#endif

#if FLINT_HAVE_FFT_SMALL

#if NMOD_POLY_HAVE_IFMA
static const short inv_series_cutoff_tab[6] = {16, 24, 16, 24, 24, 32};
#else
static const short inv_series_cutoff_tab[6] = {32, 24, 64, 64, 96, 96};
#endif

#else

static const short inv_series_cutoff_tab[64] = {38, 36, 38, 36, 41, 48, 49, 54, 60,
  102, 112, 150, 165, 172, 210, 272, 339, 378, 385, 442, 468, 557, 596,
  621, 710, 746, 756, 978, 768, 679, 700, 696, 620, 619, 642, 766, 901,
  883, 924, 997, 979, 1028, 1101, 1094, 1152, 1169, 1279, 1311, 1284,
  1381, 1418, 1513, 1540, 1598, 1692, 1846, 1883, 1942, 1963, 1803,
  1788, 1861, 1881, 1920, };

#endif

static int
_gr_nmod_poly_inv_series_basecase(ulong * res,
    const ulong * f, slong flen, slong n, gr_ctx_t ctx)
{
    ulong q;

    q = f[0];
    if (q != 1)
    {
        if (n_gcdinv(&q, q, NMOD_CTX(ctx).n) != 1)
            return _gr_nmod_nonunit(f[0], ctx);
    }

    _nmod_poly_inv_series_basecase_preinv1(res, f, flen, n, q, NMOD_CTX(ctx));
    return GR_SUCCESS;
}

/* for n >= inv_series_cutoff_tab, the basecase algorithm is used when
   flen is smaller than this */
#if FLINT_HAVE_FFT_SMALL

static const short inv_series_short_cutoff_tab[6][3] = {
    {3, 0, 3}, {3, 0, 3}, {3, 0, 3}, {3, 0, 3}, {3, 0, 3}, {3, 0, 3}};

#else

static const short inv_series_short_cutoff_tab[64] = {
    2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 11, 13, 19, 19,
    19, 19, 19, 26, 40, 48, 56, 56, 89, 89, 52, 52, 50, 50, 54, 63, 69,
    145, 89, 152, 152, 106, 106, 116, 116, 145, 145, 152, 152, 191, 191,
    210, 220, 220, 220, 242, 242, 448, 493, 493, 470, 493 };

#endif

static int
_gr_nmod_poly_inv_series(ulong * res,
    const ulong * f, slong flen, slong n, gr_ctx_t ctx)
{
    slong cutoff, bits;

    flen = FLINT_MIN(flen, n);

    bits = NMOD_BITS(NMOD_CTX(ctx));
    cutoff = SERIES_CUTOFF(inv_series_cutoff_tab, bits);

    if (n < cutoff
        || flen < SERIES_SHORT_LEN(inv_series_short_cutoff_tab, bits, n))
        return _gr_poly_inv_series_basecase(res, f, flen, n, ctx);
    else
        return _gr_poly_inv_series_newton(res, f, flen, n, cutoff, ctx);
}

static int
_gr_nmod_poly_div_series_basecase(ulong * res,
    const ulong * f, slong flen, const ulong * g, slong glen, slong n, gr_ctx_t ctx)
{
    ulong q;

    q = g[0];
    if (q != 1)
    {
        if (n_gcdinv(&q, q, NMOD_CTX(ctx).n) != 1)
            return _gr_nmod_nonunit(g[0], ctx);
    }

    _nmod_poly_div_series_basecase_preinv1(res, f, flen, g, glen, n, q, NMOD_CTX(ctx));
    return GR_SUCCESS;
}


#if FLINT_HAVE_FFT_SMALL

#if NMOD_POLY_HAVE_IFMA
static const short div_series_cutoff_tab[6] = {24, 24, 24, 32, 32, 32};
#else
static const short div_series_cutoff_tab[6] = {32, 24, 32, 256, 512, 512};
#endif

#else

static const short div_series_cutoff_tab[64] = {
  64, 64, 63, 65, 77, 84, 140, 158, 197, 208, 276, 243, 348, 358, 450, 560, 585, 692,
  749, 787, 864, 922, 914, 1239, 1454, 1424, 1449, 1327, 1115, 1174, 1250, 1282, 961,
  981, 1000, 1091, 1138, 1222, 1205, 1374, 1397, 1420, 1446, 1486, 1513, 1763, 1782,
  1890, 2047, 2071, 2075, 2271, 2192, 2307, 2407, 2324, 2308, 2958, 3001, 2816,
  2747, 2985, 2970, 2871, };

#endif

/* for n >= div_series_cutoff_tab, the basecase algorithm is used when
   glen is smaller than this */
#if FLINT_HAVE_FFT_SMALL

#if NMOD_POLY_HAVE_IFMA
static const short div_series_short_cutoff_tab[6][3] = {
    {0, 7, 48}, {0, 5, 192}, {0, 5, 96}, {0, 5, 128}, {0, 5, 96}, {48, 3, 192}};
#else
static const short div_series_short_cutoff_tab[6][3] = {
    {0, 5, 96}, {0, 4, 192}, {192, 0, 192}, {0, 0, 192}, {0, 0, 256},
    {0, 0, 256}};
#endif

#else

static const short div_series_short_cutoff_tab[64] = {
    64, 64, 64, 65, 77, 84, 140, 158, 197, 208, 243, 254, 321, 337, 370,
    407, 407, 407, 407, 427, 427, 427, 448, 493, 517, 569, 626, 835, 876,
    876, 876, 626, 597, 597, 597, 689, 689, 689, 689, 689, 689, 689, 689,
    796, 835, 876, 919, 919, 919, 964, 964, 964, 964, 1062, 1062, 1062,
    1115, 1115, 1420, 1420, 1643, 1643, 1684, 1643 };

#endif

static int
_gr_nmod_poly_div_series(ulong * res,
    const ulong * f, slong flen, const ulong * g, slong glen, slong n, gr_ctx_t ctx)
{
    slong cutoff, bits;

    flen = FLINT_MIN(flen, n);
    glen = FLINT_MIN(glen, n);

    bits = NMOD_BITS(NMOD_CTX(ctx));
    cutoff = SERIES_CUTOFF(div_series_cutoff_tab, bits);

    if (n < cutoff
        || glen < SERIES_SHORT_LEN(div_series_short_cutoff_tab, bits, n))
        return _gr_poly_div_series_basecase(res, f, flen, g, glen, n, ctx);
    else
        return _gr_poly_div_series_newton(res, f, flen, g, glen, n, cutoff, ctx);
}



#if FLINT_HAVE_FFT_SMALL

#if NMOD_POLY_HAVE_IFMA
static const short rsqrt_series_cutoff_tab[6] = {16, 16, 24, 24, 16, 24};
#else
static const short rsqrt_series_cutoff_tab[6] = {12, 8, 48, 32, 192, 256};
#endif

#else

static const short rsqrt_series_cutoff_tab[64] = {
    6, 30, 27, 24, 23, 23, 23, 24, 26, 26, 34, 34, 34, 39, 44, 66, 66, 66,
    48, 48, 48, 101, 101, 101, 89, 89, 89, 231, 321, 321, 321, 427, 279,
    279, 292, 306, 306, 306, 407, 448, 493, 493, 493, 493, 493, 517, 569,
    796, 796, 796, 796, 796, 835, 796, 835, 876, 876, 876, 1170, 1170,
    1170, 1170, 1170, 1170 };

#endif

/* Miller's recurrence (linear in n for fixed flen) is used when flen
   is smaller than this, provided that 1, ..., n - 1 are invertible */
#if FLINT_HAVE_FFT_SMALL

#if NMOD_POLY_HAVE_IFMA
static const short rsqrt_series_miller_cutoff_tab[6][3] = {
    {0, 8, 16}, {0, 6, 64}, {0, 6, 32}, {0, 6, 48}, {0, 6, 64}, {0, 3, 128}};
static const short sqrt_series_miller_cutoff_tab[6][3] = {
    {0, 6, 64}, {0, 6, 64}, {0, 6, 48}, {0, 6, 48}, {0, 6, 64}, {96, 4, 128}};
#else
static const short rsqrt_series_miller_cutoff_tab[6][3] = {
    {0, 7, 32}, {0, 6, 48}, {0, 2, 64}, {0, 2, 64}, {192, 0, 192},
    {192, 0, 192}};
static const short sqrt_series_miller_cutoff_tab[6][3] = {
    {0, 7, 48}, {0, 6, 48}, {0, 2, 64}, {0, 2, 96}, {0, 2, 192}, {0, 2, 192}};
#endif

#else

static const short rsqrt_series_miller_cutoff_tab[64] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 73, 86, 86, 90, 98, 117, 117,
    134, 134, 140, 160, 167, 192, 192, 255, 255, 293, 293, 293, 293, 293,
    293, 280, 293, 293, 293, 293, 322, 322, 354, 354, 354, 371, 371, 389,
    408, 449, 449, 471, 471, 494, 494, 494, 543, 724, 1013, 1013, 1013,
    1013, 1013 };

static const short sqrt_series_miller_cutoff_tab[64] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 102, 102, 117, 122, 134, 146,
    153, 160, 160, 167, 192, 201, 211, 232, 293, 293, 293, 280, 280, 280,
    293, 307, 322, 322, 354, 354, 371, 389, 389, 389, 408, 428, 428, 449,
    449, 471, 518, 518, 543, 543, 543, 570, 598, 598, 598, 1013, 1013,
    1013, 1013, 1013 };

#endif

static int
_gr_nmod_poly_rsqrt_series(ulong * res,
    const ulong * f, slong flen, slong n, gr_ctx_t ctx)
{
    slong cutoff, bits;

    flen = FLINT_MIN(flen, n);
    bits = NMOD_BITS(NMOD_CTX(ctx));

    /* The recurrence costs O(n flen); for flen close to n the O(n^2)
       basecase is faster. */
    if (flen < SERIES_MILLER_LEN(rsqrt_series_miller_cutoff_tab, bits, n)
        && 2 * flen < n && NMOD_CTX(ctx).n > (ulong) n)
    {
        if (_gr_poly_rsqrt_series_miller(res, f, flen, n, ctx) == GR_SUCCESS)
            return GR_SUCCESS;
    }

    cutoff = SERIES_CUTOFF(rsqrt_series_cutoff_tab, bits);

    if (n < cutoff)
        return _gr_poly_rsqrt_series_basecase(res, f, flen, n, ctx);
    else
        return _gr_poly_rsqrt_series_newton(res, f, flen, n, cutoff, ctx);
}

#if FLINT_HAVE_FFT_SMALL

#if NMOD_POLY_HAVE_IFMA
static const short sqrt_series_cutoff_tab[6] = {48, 48, 48, 48, 48, 96};
#else
static const short sqrt_series_cutoff_tab[6] = {128, 128, 768, 768, 1536, 1536};
#endif

#else

static const short sqrt_series_cutoff_tab[64] = {
    32767, 71, 73, 71, 76, 95, 102, 137, 147, 158, 170, 228, 228, 246, 386,
    522, 608, 891, 891, 891, 962, 1038, 1306, 1410, 1522, 1774, 2603, 4127,
    4457, 4457, 4457, 2811, 2811, 2603, 2811, 2811, 3035, 3035, 3277, 3277,
    3539, 3539, 3822, 3822, 3822, 4457, 4813, 4813, 4813, 5198, 5198, 5613,
    5613, 6062, 6062, 6062, 6062, 6546, 7069, 10000, 10000, 10000, 10000,
    10000 };

#endif

static int
_gr_nmod_poly_sqrt_series(ulong * res,
    const ulong * f, slong flen, slong n, gr_ctx_t ctx)
{
    slong bits;
    int status;

    flen = FLINT_MIN(flen, n);
    bits = NMOD_BITS(NMOD_CTX(ctx));

    /* The recurrence costs O(n flen); for flen close to n the O(n^2)
       basecase is faster. */
    if (flen < SERIES_MILLER_LEN(sqrt_series_miller_cutoff_tab, bits, n)
        && 8 * flen < n && NMOD_CTX(ctx).n > (ulong) n)
    {
        if (_gr_poly_sqrt_series_miller(res, f, flen, n, ctx) == GR_SUCCESS)
            return GR_SUCCESS;
    }

    /* The Newton iteration computes the reciprocal square root with
       the rsqrt cutoff; sqrt_series_cutoff_tab only decides between
       the basecase and Newton at the top level. */
    if (n < SERIES_CUTOFF(sqrt_series_cutoff_tab, bits))
        status = _gr_poly_sqrt_series_basecase(res, f, flen, n, ctx);
    else
        status = _gr_poly_sqrt_series_newton(res, f, flen, n,
            SERIES_CUTOFF(rsqrt_series_cutoff_tab, bits), ctx);

    /* As in _gr_poly_sqrt_series_generic: the algorithms divide by 2, so a
       failure only proves that there is no square root over a field of odd
       characteristic (for example, 1 + 2x + x^2 is a square modulo 128). */
    if (status == GR_DOMAIN && (NMOD_CTX(ctx).n % 2 == 0 || gr_ctx_is_field(ctx) != T_TRUE))
        status = GR_UNABLE;

    return status;
}

#if FLINT_HAVE_FFT_SMALL

/* the basecase for hlen smaller than this, else the basecase with
   products up to the length of exp_series_newton_cutoff_tab */
#if NMOD_POLY_HAVE_IFMA
static const short exp_series_mul_cutoff_tab[6] = {128, 192, 32, 48, 48, 96};
#else
static const short exp_series_mul_cutoff_tab[6] = {
    256, 256, 384, 512, 512, 512};
#endif

#else

static const short exp_series_mul_cutoff_tab[] = {
    4, 4, 6, 12, 18, 38, 56, 57, 97, 121, 144, 145, 187, 228, 216, 286,
    315, 426, 505, 547, 620, 631, 649, 781, 931, 810, 950, 1066, 838, 714,
    880, 931, 698, 598, 590, 620, 731, 782, 780, 848, 976, 1005, 978, 1006,
    1046, 1040, 1203, 1296, 1342, 1327, 1389, 1555, 1568, 1644, 1676, 1725,
    1692, 1793, 2014, 1904, 2021, 2086, 2030, 2198,
};

#endif

#if FLINT_HAVE_FFT_SMALL

/* Newton's iteration with cutoff t[0] for hlen at least the length
   of the row t (see above); it grows with n for short h */
#if NMOD_POLY_HAVE_IFMA
static const short exp_series_newton_cutoff_tab[6][3] = {
    {192, 2, 512}, {256, 2, 512}, {96, 6, 256}, {64, 2, 768}, {64, 2, 768},
    {768, 2, 1024}};
#else
static const short exp_series_newton_cutoff_tab[6][3] = {
    {256, 0, 256}, {256, 2, 512}, {768, 0, 768}, {1024, 0, 1024},
    {1536, 0, 1536}, {1536, 0, 1536}};
#endif

#else

static const short exp_series_newton_cutoff_tab[64] = {
    4, 4, 6, 12, 18, 38, 68, 132, 258, 522, 1033, 1288, 1322, 1494, 1775,
    2074, 2404, 2534, 2887, 3017, 3343, 3234, 3550, 4263, 3813, 4534,
    5398, 4048, 3381, 3607, 3811, 3724, 2962, 3095, 3268, 3253, 3469, 3664,
    4108, 4219, 4043, 4402, 4434, 4377, 4583, 4802, 5030, 5430, 5366, 5407,
    5341, 6363, 6415, 6343, 6395, 6444, 6433, 6358, 6939, 6794, 6782, 6837,
    6758, 6680,
};

#endif

static int
_gr_nmod_poly_exp_series(ulong * res,
    const ulong * f, slong flen, slong n, gr_ctx_t ctx)
{
    slong cutoff, bits;

    flen = FLINT_MIN(flen, n);
    bits = NMOD_BITS(NMOD_CTX(ctx));

    if (flen < SERIES_CUTOFF(exp_series_mul_cutoff_tab, bits))
        return _gr_poly_exp_series_basecase(res, f, flen, n, ctx);

    if (flen < SERIES_SHORT_LEN(exp_series_newton_cutoff_tab, bits, n))
        return _gr_poly_exp_series_basecase_mul(res, f, flen, n, ctx);

#if FLINT_HAVE_FFT_SMALL
    cutoff = exp_series_newton_cutoff_tab[_nmod_series_bits_range(bits)][0];
#else
    cutoff = exp_series_newton_cutoff_tab[bits - 1];
#endif
    return _gr_poly_exp_series_newton(res, NULL, f, flen, n, cutoff, ctx);
}

static int
_gr_nmod_roots_gr_poly(gr_vec_t roots, fmpz_vec_t mult, const gr_poly_t poly, int flags, gr_ctx_t ctx)
{
    if (poly->length == 0)
        return GR_DOMAIN;

    /* Prime modulus: use the generic finite field root finder. */
    if (gr_ctx_is_field(ctx) == T_TRUE)
        return gr_poly_roots_finite_field(roots, mult, poly, flags, ctx);

    /* Composite modulus: use the fmpz_mod implementation. */

    {
        gr_poly_t z_poly;
        gr_vec_t z_roots;
        gr_ctx_t z_ctx;
        slong i;
        int status = GR_SUCCESS;

        fmpz_t t;
        fmpz_init(t);

        fmpz_set_ui(t, NMOD_CTX(ctx).n);

        gr_ctx_init_fmpz_mod(z_ctx, t);
        gr_poly_init(z_poly, z_ctx);
        gr_vec_init(z_roots, 0, z_ctx);

        status |= gr_poly_set_gr_poly_other(z_poly, poly, ctx, z_ctx);
        status |= gr_poly_roots(z_roots, mult, z_poly, flags, z_ctx);

        if (status == GR_SUCCESS)
        {
            gr_vec_set_length(roots, z_roots->length, ctx);
            for (i = 0; i < z_roots->length; i++)
                status |= gr_set_other(gr_vec_entry_ptr(roots, i, ctx), gr_vec_entry_ptr(z_roots, i, z_ctx), z_ctx, ctx);
        }

        gr_poly_clear(z_poly, z_ctx);
        gr_vec_clear(z_roots, z_ctx);
        gr_ctx_clear(z_ctx);
        fmpz_clear(t);

        return status;
    }

}

static int
_gr_nmod_mat_mul(gr_mat_t res, const gr_mat_t x, const gr_mat_t y, gr_ctx_t ctx)
{
    nmod_mat_t R, X, Y;
    nmod_mat_struct *XX, *YY;

    if (x->c != y->r || res->r != x->r || res->c != y->c)
        return GR_DOMAIN;

    R->entries = res->entries;
    R->r = res->r;
    R->c = res->c;
    R->stride = res->stride;
    R->mod = NMOD_CTX(ctx);

    if (res == x)
    {
        XX = R;
    }
    else
    {
        X->entries = x->entries;
        X->r = x->r;
        X->c = x->c;
        X->stride = x->stride;
        X->mod = NMOD_CTX(ctx);
        XX = X;
    }

    if (res == y)
    {
        YY = R;
    }
    else if (x == y)
    {
        YY = XX;
    }
    else
    {
        Y->entries = y->entries;
        Y->r = y->r;
        Y->c = y->c;
        Y->stride = y->stride;
        Y->mod = NMOD_CTX(ctx);
        YY = Y;
    }

    nmod_mat_mul(R, XX, YY);

    return GR_SUCCESS;
}

static int
_gr_nmod_mat_charpoly(gr_ptr res, const gr_mat_t mat, gr_ctx_t ctx)
{
    slong n = mat->r;

    /* todo: tune cutoff */
    if (n > 8 && _gr_mat_charpoly_danilevsky(res, mat, ctx) == GR_SUCCESS)
        return GR_SUCCESS;

    return _gr_mat_charpoly_berkowitz(res, mat, ctx);
}

/* nmod_mat_det uses elimination: LU decomposition for a prime modulus,
   the Howell form otherwise */
static int
_gr_nmod_mat_det(ulong * res, const gr_mat_t mat, gr_ctx_t ctx)
{
    nmod_mat_t A;

    if (mat->r != mat->c)
        return GR_DOMAIN;

    A->entries = mat->entries;
    A->r = mat->r;
    A->c = mat->c;
    A->stride = mat->stride;
    A->mod = NMOD_CTX(ctx);

    res[0] = nmod_mat_det(A);
    return GR_SUCCESS;
}

int __gr_nmod_methods_initialized = 0;

gr_static_method_table __gr_nmod_methods;

gr_method_tab_input __gr_nmod_methods_input[] =
{
    {GR_METHOD_CTX_WRITE,       (gr_funcptr) _gr_nmod_ctx_write},
    {GR_METHOD_CTX_IS_RING,     (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_COMMUTATIVE_RING, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_INTEGRAL_DOMAIN,  (gr_funcptr) _gr_nmod_ctx_is_field},
    {GR_METHOD_CTX_IS_FIELD,            (gr_funcptr) _gr_nmod_ctx_is_field},
    {GR_METHOD_CTX_IS_UNIQUE_FACTORIZATION_DOMAIN,
                                        (gr_funcptr) _gr_nmod_ctx_is_field},
    {GR_METHOD_CTX_IS_FINITE,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_FINITE_CHARACTERISTIC,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_EXACT,    (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_CANONICAL,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_SET_IS_FIELD,(gr_funcptr) _gr_nmod_ctx_set_is_field},
    {GR_METHOD_CTX_IS_PRETEND_FIELD,    (gr_funcptr) _gr_nmod_ctx_is_pretend_field},
    {GR_METHOD_CTX_SET_IS_PRETEND_FIELD,(gr_funcptr) _gr_nmod_ctx_set_is_pretend_field},
    {GR_METHOD_CTX_RECOVER_ZERO_DIVISOR,(gr_funcptr) _gr_nmod_ctx_recover_zero_divisor},
    {GR_METHOD_INIT,            (gr_funcptr) _gr_nmod_init},
    {GR_METHOD_CLEAR,           (gr_funcptr) _gr_nmod_clear},
    {GR_METHOD_SWAP,            (gr_funcptr) _gr_nmod_swap},
    {GR_METHOD_SET_SHALLOW,     (gr_funcptr) _gr_nmod_set_shallow},
    {GR_METHOD_RANDTEST,        (gr_funcptr) _gr_nmod_randtest},
    {GR_METHOD_WRITE,           (gr_funcptr) _gr_nmod_write},
    {GR_METHOD_ZERO,            (gr_funcptr) _gr_nmod_zero},
    {GR_METHOD_ONE,             (gr_funcptr) _gr_nmod_one},
    {GR_METHOD_IS_ZERO,         (gr_funcptr) _gr_nmod_is_zero},
    {GR_METHOD_IS_ONE,          (gr_funcptr) _gr_nmod_is_one},
    {GR_METHOD_IS_NEG_ONE,      (gr_funcptr) _gr_nmod_is_neg_one},
    {GR_METHOD_EQUAL,           (gr_funcptr) _gr_nmod_equal},
    {GR_METHOD_SET,             (gr_funcptr) _gr_nmod_set},
    {GR_METHOD_SET_SI,          (gr_funcptr) _gr_nmod_set_si},
    {GR_METHOD_SET_UI,          (gr_funcptr) _gr_nmod_set_ui},
    {GR_METHOD_SET_FMPZ,        (gr_funcptr) _gr_nmod_set_fmpz},
    {GR_METHOD_SET_OTHER,       (gr_funcptr) _gr_nmod_set_other},
    {GR_METHOD_GET_FMPZ,        (gr_funcptr) _gr_nmod_get_fmpz},
    {GR_METHOD_NEG,             (gr_funcptr) _gr_nmod_neg},
    {GR_METHOD_ADD,             (gr_funcptr) _gr_nmod_add},
    {GR_METHOD_ADD_SI,          (gr_funcptr) _gr_nmod_add_si},
    {GR_METHOD_ADD_UI,          (gr_funcptr) _gr_nmod_add_ui},
    {GR_METHOD_SUB,             (gr_funcptr) _gr_nmod_sub},
    {GR_METHOD_SUB_SI,          (gr_funcptr) _gr_nmod_sub_si},
    {GR_METHOD_SUB_UI,          (gr_funcptr) _gr_nmod_sub_ui},
    {GR_METHOD_MUL,             (gr_funcptr) _gr_nmod_mul},
    {GR_METHOD_MUL_SI,          (gr_funcptr) _gr_nmod_mul_si},
    {GR_METHOD_MUL_UI,          (gr_funcptr) _gr_nmod_mul_ui},
    {GR_METHOD_MUL_FMPZ,        (gr_funcptr) _gr_nmod_mul_fmpz},
    {GR_METHOD_ADDMUL,          (gr_funcptr) _gr_nmod_addmul},
    {GR_METHOD_SUBMUL,          (gr_funcptr) _gr_nmod_submul},
    {GR_METHOD_MUL_TWO,         (gr_funcptr) _gr_nmod_mul_two},
    {GR_METHOD_MUL_2EXP_SI,     (gr_funcptr) _gr_nmod_mul_2exp_si},
    {GR_METHOD_SQR,             (gr_funcptr) _gr_nmod_sqr},
    {GR_METHOD_DIV,             (gr_funcptr) _gr_nmod_div},
    {GR_METHOD_DIV_SI,          (gr_funcptr) _gr_nmod_div_si},
    {GR_METHOD_DIV_UI,          (gr_funcptr) _gr_nmod_div_ui},
    {GR_METHOD_DIV_FMPZ,        (gr_funcptr) _gr_nmod_div_fmpz},
    {GR_METHOD_DIV_NONUNIQUE,   (gr_funcptr) _gr_nmod_div_nonunique},
    {GR_METHOD_DIVIDES,         (gr_funcptr) _gr_nmod_divides},
    {GR_METHOD_IS_INVERTIBLE,   (gr_funcptr) _gr_nmod_is_invertible},
    {GR_METHOD_INV,             (gr_funcptr) _gr_nmod_inv},
    {GR_METHOD_POW_UI,          (gr_funcptr) _gr_nmod_pow_ui},
    {GR_METHOD_POW_FMPZ,        (gr_funcptr) _gr_nmod_pow_fmpz},
    {GR_METHOD_IS_SQUARE,       (gr_funcptr) _gr_nmod_is_square},
    {GR_METHOD_SQRT,            (gr_funcptr) _gr_nmod_sqrt},
    {GR_METHOD_FQ_PTH_ROOT,     (gr_funcptr) _gr_nmod_set},
    {GR_METHOD_CTX_FQ_PRIME,    (gr_funcptr) _gr_nmod_ctx_fq_prime},
    {GR_METHOD_CTX_CARDINALITY_FMPZ, (gr_funcptr) _gr_nmod_ctx_cardinality_fmpz},
    {GR_METHOD_POLY_SET_LENGTH_NORMALISE, (gr_funcptr) _gr_nmod_poly_set_length_normalise},
    {GR_METHOD_CTX_FQ_DEGREE,   (gr_funcptr) gr_generic_ctx_fq_degree_prime_field},
    {GR_METHOD_CTX_FQ_ORDER,    (gr_funcptr) gr_generic_ctx_fq_order_prime_field},
    {GR_METHOD_VEC_INIT,        (gr_funcptr) _gr_nmod_vec_init},
    {GR_METHOD_VEC_CLEAR,       (gr_funcptr) _gr_nmod_vec_clear},
    {GR_METHOD_VEC_SET,         (gr_funcptr) _gr_nmod_vec_set},
    {GR_METHOD_VEC_ZERO,        (gr_funcptr) _gr_nmod_vec_zero},
    {GR_METHOD_VEC_NORMALISE,   (gr_funcptr) _gr_nmod_vec_normalise},
    {GR_METHOD_VEC_NORMALISE_WEAK,   (gr_funcptr) _gr_nmod_vec_normalise_weak},
    {GR_METHOD_VEC_NEG,         (gr_funcptr) _gr_nmod_vec_neg},
    {GR_METHOD_VEC_ADD,         (gr_funcptr) _gr_nmod_vec_add},
    {GR_METHOD_VEC_SUB,         (gr_funcptr) _gr_nmod_vec_sub},
    {GR_METHOD_VEC_MUL,         (gr_funcptr) _gr_nmod_vec_mul},
    {GR_METHOD_VEC_MUL_SCALAR,      (gr_funcptr) _gr_nmod_vec_mul_scalar},
    {GR_METHOD_VEC_MUL_SCALAR_SI,   (gr_funcptr) _gr_nmod_vec_mul_scalar_si},
    {GR_METHOD_VEC_MUL_SCALAR_UI,   (gr_funcptr) _gr_nmod_vec_mul_scalar_ui},
    {GR_METHOD_VEC_MUL_SCALAR_FMPZ, (gr_funcptr) _gr_nmod_vec_mul_scalar_fmpz},
    {GR_METHOD_VEC_MUL_SCALAR_2EXP_SI,   (gr_funcptr) _gr_nmod_vec_mul_scalar_2exp_si},
    {GR_METHOD_SCALAR_MUL_VEC,      (gr_funcptr) _gr_nmod_scalar_mul_vec},
    {GR_METHOD_VEC_ADDMUL_SCALAR,        (gr_funcptr) _gr_nmod_vec_addmul_scalar},
    {GR_METHOD_VEC_ADDMUL_SCALAR_SI,     (gr_funcptr) _gr_nmod_vec_addmul_scalar_si},
    {GR_METHOD_VEC_SUBMUL_SCALAR,        (gr_funcptr) _gr_nmod_vec_submul_scalar},
    {GR_METHOD_VEC_SUBMUL_SCALAR_SI,     (gr_funcptr) _gr_nmod_vec_submul_scalar_si},
    {GR_METHOD_VEC_SUB,         (gr_funcptr) _gr_nmod_vec_sub},
    {GR_METHOD_VEC_SUM,         (gr_funcptr) _gr_nmod_vec_sum},
    {GR_METHOD_VEC_PRODUCT,     (gr_funcptr) _gr_nmod_vec_product},
    {GR_METHOD_VEC_DOT,         (gr_funcptr) __gr_nmod_vec_dot},
    {GR_METHOD_VEC_DOT_REV,     (gr_funcptr) __gr_nmod_vec_dot_rev},
    {GR_METHOD_VEC_DOT_STRIDED, (gr_funcptr) __gr_nmod_vec_dot_strided},
    {GR_METHOD_VEC_RECIPROCALS, (gr_funcptr) _gr_nmod_vec_reciprocals},
    {GR_METHOD_POLY_MULLOW,     (gr_funcptr) _gr_nmod_poly_mullow},
    {GR_METHOD_CTX_INIT_TRANSFORMED_POLY_REPR,
                                (gr_funcptr) (void (*)(void)) _gr_nmod_ctx_init_transformed_poly_repr},
    {GR_METHOD_CTX_INIT_TRANSFORMED_POLY_CYCLIC_REPR,
                                (gr_funcptr) (void (*)(void)) _gr_nmod_ctx_init_transformed_poly_cyclic_repr},
    {GR_METHOD_POLY_MULMID,     (gr_funcptr) _gr_nmod_poly_mulmid},
    {GR_METHOD_POLY_DIVREM,     (gr_funcptr) _gr_nmod_poly_divrem},
    {GR_METHOD_POLY_GCD,        (gr_funcptr) _gr_nmod_poly_gcd},
    {GR_METHOD_POLY_EVALUATE,   (gr_funcptr) _gr_nmod_poly_evaluate},
    {GR_METHOD_POLY_DIVREM_PREINV, (gr_funcptr) _gr_nmod_poly_divrem_preinv},
    {GR_METHOD_POLY_PREINV_SET, (gr_funcptr) _gr_nmod_poly_preinv_set},
    {GR_METHOD_POLY_DIVEXACT,   (gr_funcptr) _gr_nmod_poly_divexact},
    {GR_METHOD_POLY_INV_SERIES, (gr_funcptr) _gr_nmod_poly_inv_series},
    {GR_METHOD_POLY_INV_SERIES_BASECASE, (gr_funcptr) _gr_nmod_poly_inv_series_basecase},
    {GR_METHOD_POLY_DIV_SERIES, (gr_funcptr) _gr_nmod_poly_div_series},
    {GR_METHOD_POLY_DIV_SERIES_BASECASE, (gr_funcptr) _gr_nmod_poly_div_series_basecase},
    {GR_METHOD_POLY_RSQRT_SERIES, (gr_funcptr) _gr_nmod_poly_rsqrt_series},
    {GR_METHOD_POLY_SQRT_SERIES,  (gr_funcptr) _gr_nmod_poly_sqrt_series},
    {GR_METHOD_POLY_EXP_SERIES,  (gr_funcptr) _gr_nmod_poly_exp_series},
    {GR_METHOD_POLY_ROOTS,      (gr_funcptr) _gr_nmod_roots_gr_poly},
    {GR_METHOD_POLY_FACTOR,     (gr_funcptr) _gr_poly_factor_finite_field_method},
    {GR_METHOD_MAT_MUL,         (gr_funcptr) _gr_nmod_mat_mul},
    {GR_METHOD_MAT_CHARPOLY,     (gr_funcptr) _gr_nmod_mat_charpoly},
    {GR_METHOD_MAT_DET,         (gr_funcptr) _gr_nmod_mat_det},

    {0,                         (gr_funcptr) NULL},
};

int
gr_ctx_init_nmod(gr_ctx_t ctx, ulong n)
{
    if (n == 0)
        return GR_DOMAIN;

    ctx->which_ring = GR_CTX_NMOD;
    ctx->sizeof_elem = sizeof(ulong);
    ctx->size_limit = WORD_MAX;
    NMOD_IS_PRIME(ctx) = T_UNKNOWN;
    NMOD_PRETEND(ctx) = 0;

    nmod_init(NMOD_CTX_REF(ctx), n);

    ctx->methods = __gr_nmod_methods;

    if (!__gr_nmod_methods_initialized)
    {
        gr_method_tab_init(__gr_nmod_methods, __gr_nmod_methods_input);
        __gr_nmod_methods_initialized = 1;
    }

    return GR_SUCCESS;
}

void
_gr_ctx_init_nmod(gr_ctx_t ctx, void * nmod_t_ref)
{
    ctx->which_ring = GR_CTX_NMOD;
    ctx->sizeof_elem = sizeof(ulong);
    ctx->size_limit = WORD_MAX;
    NMOD_IS_PRIME(ctx) = T_UNKNOWN;
    NMOD_PRETEND(ctx) = 0;

    *NMOD_CTX_REF(ctx) = ((nmod_t *) nmod_t_ref)[0];
    ctx->methods = __gr_nmod_methods;

    if (!__gr_nmod_methods_initialized)
    {
        gr_method_tab_init(__gr_nmod_methods, __gr_nmod_methods_input);
        __gr_nmod_methods_initialized = 1;
    }
}
