/*
    Copyright (C) 2026 Maël Hostettler
    Developed using Claude Opus 5 and Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "gr.h"
#include "gr_vec.h"
#include "gr_ec.h"
#include "impl.h"

#define X(P) GR_EC_POINT_X(P, ctx)
#define Y(P) GR_EC_POINT_Y(P, ctx)
#define Z(P) GR_EC_POINT_Z(P, ctx)

/*
    Montgomery's trick: normalize a whole vector of points with a single
    inversion, at the cost of three multiplications per point. Points that
    are already the identity contribute nothing to the product and come
    out unchanged, which is what keeps the product invertible.

    Over a ring that is not a field the inversion is where a non-unit Z
    surfaces; the caller gets GR_DOMAIN or GR_UNABLE and, for Z/nZ, can
    take the gcd to split the modulus.
*/
int
_gr_ec_point_vec_normalize(gr_ec_point_struct * res,
        const gr_ec_point_struct * P, slong len, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    gr_ptr c, inv, zi, zz;
    slong i;
    int status = GR_SUCCESS;

    if (len <= 0)
        return GR_SUCCESS;

    c = gr_heap_init_vec(len, R);
    GR_TMP_INIT3(inv, zi, zz, R);

    /* c[i] = the product of the Z of the finite points up to index i */
    status |= gr_one(inv, R);

    for (i = 0; i < len; i++)
    {
        truth_t zero = gr_is_zero(GR_EC_POINT_Z(&P[i], ctx), R);

        if (zero == T_UNKNOWN)
            status |= GR_UNABLE;
        else if (zero == T_FALSE)
            status |= gr_mul(inv, inv, GR_EC_POINT_Z(&P[i], ctx), R);

        status |= gr_set(GR_ENTRY(c, i, sz), inv, R);
    }

    if (status == GR_SUCCESS)
        status = gr_inv(inv, GR_ENTRY(c, len - 1, sz), R);

    for (i = len - 1; i >= 0 && status == GR_SUCCESS; i--)
    {
        if (gr_is_zero(GR_EC_POINT_Z(&P[i], ctx), R) == T_TRUE)
        {
            status |= gr_ec_point_zero(&res[i], ctx);
            continue;
        }

        if (i > 0)
        {
            status |= gr_mul(zi, inv, GR_ENTRY(c, i - 1, sz), R);
            status |= gr_mul(inv, inv, GR_EC_POINT_Z(&P[i], ctx), R);
        }
        else
            status |= gr_set(zi, inv, R);

        status |= gr_sqr(zz, zi, R);
        status |= gr_mul(GR_EC_POINT_X(&res[i], ctx),
                    GR_EC_POINT_X(&P[i], ctx), zz, R);
        status |= gr_mul(zz, zz, zi, R);
        status |= gr_mul(GR_EC_POINT_Y(&res[i], ctx),
                    GR_EC_POINT_Y(&P[i], ctx), zz, R);
        status |= gr_one(GR_EC_POINT_Z(&res[i], ctx), R);
    }

    GR_TMP_CLEAR3(inv, zi, zz, R);
    gr_heap_clear_vec(c, len, R);

    return status;
}

/*
    Width-w non-adjacent form of a positive integer: digits[i] is the
    coefficient of 2^i and is either zero or an odd integer of absolute
    value less than 2^(w-1). Returns the number of digits written, which
    is at most fmpz_bits(n) + 1.
*/
static slong
_wnaf(slong * digits, const fmpz_t n, slong w)
{
    fmpz_t k;
    slong len = 0;
    ulong mod = UWORD(1) << w;
    ulong half = UWORD(1) << (w - 1);

    fmpz_init_set(k, n);

    while (!fmpz_is_zero(k))
    {
        if (fmpz_is_odd(k))
        {
            slong d = (slong) fmpz_fdiv_ui(k, mod);

            if ((ulong) d >= half)
                d -= (slong) mod;

            digits[len] = d;
            fmpz_sub_si(k, k, d);
        }
        else
            digits[len] = 0;

        len++;
        fmpz_fdiv_q_2exp(k, k, 1);
    }

    fmpz_clear(k);

    return len;
}

/* window width; the table holds 2^(w-2) normalized points */
static slong
_naf_window(slong bits)
{
    if (bits < 128)
        return 3;
    if (bits < 192)
        return 4;
    if (bits < 1024)
        return 5;
    return 6;
}

/*
    Whether a ladder may replace an accumulator that has reached the
    identity by the point it was about to add to it.

    Over an integral domain it always may: Z = 0 is the identity and
    nothing else. Over a ring with zero divisors it may not, and the
    reason is the whole point of running the group law there. A point
    whose Z is a zero divisor is the right answer modulo some of the
    prime factors of the modulus and wrong modulo the others, and
    gcd(Z, n) says which -- evidence that survives every later step,
    since each one multiplies Z by something. Each one, that is, except
    this replacement: it throws Z away and starts again from a point
    whose Z is one, and an answer that was wrong modulo p then comes out
    looking sound. So the ladder stops instead, with GR_UNABLE.

    A ladder starts from the identity, and the first digit has to be
    allowed to replace it; started says that this has already happened.
*/
static int
_absorbs_safely(int domain, int started)
{
    return domain || !started;
}


/*
    Modified Jacobian coordinates (X, Y, Z, W) with W = a4 Z^4, for the
    accumulator of the ladder below and nowhere else; the points this
    module hands out stay plain (X : Y : Z) triples.

    Carrying W pays because a ladder is nearly all doublings. Squaring is
    not cheaper than multiplying in a general gr ring, so counting both
    together: doubling costs 8 here against the 10 of the plain Jacobian
    formula, and mixed addition 13 against 11. One addition falls to
    every w + 1 doublings, so the trade is worth about 15% of the whole
    ladder [@CohMiyOno1998].

    X, Y and Z are exactly those of the plain formulas, so everything the
    group law in point_arith.c guarantees over a ring with zero divisors
    holds here too: the new Z is 2 Y Z for a doubling and 2 Z H for a
    mixed addition, and vanishes modulo p exactly when a case distinction
    was missed modulo p. The factor 2 is new, and harmless: over a ring
    where 2 is a zero divisor the ladder reports a Z that is not a unit,
    which is the safe answer rather than a wrong one.

    The short Weierstrass model only. Characteristic 2 and 3 need the
    long model, which keeps the plain Jacobian path.
*/

/* scratch; the ladder below already uses T as a variable */
#define MT(i) GR_ENTRY(t, i, sz)

#define MX(A) (A)
#define MY(A) GR_ENTRY(A, 1, sz)
#define MZ(A) GR_ENTRY(A, 2, sz)
#define MW(A) GR_ENTRY(A, 3, sz)

/* A <- 2 A, 8 multiplications; t needs 4 entries */
static int
_mjac_dbl(gr_ptr A, gr_ptr t, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    int status = GR_SUCCESS;

    /* T0 = X^2, T1 = 2 Y^2, T2 = 8 Y^4, T3 = S = 4 X Y^2 */
    status |= gr_sqr(MT(0), MX(A), R);
    status |= gr_sqr(MT(1), MY(A), R);
    status |= gr_add(MT(1), MT(1), MT(1), R);
    status |= gr_sqr(MT(2), MT(1), R);
    status |= gr_add(MT(2), MT(2), MT(2), R);
    status |= gr_mul(MT(3), MX(A), MT(1), R);
    status |= gr_add(MT(3), MT(3), MT(3), R);

    /* T1 = M = 3 X^2 + W */
    status |= gr_add(MT(1), MT(0), MT(0), R);
    status |= gr_add(MT(1), MT(1), MT(0), R);
    status |= gr_add(MT(1), MT(1), MW(A), R);

    /* W3 = 2 (8 Y^4) W and Z3 = 2 Y Z, both before X and Y are written */
    status |= gr_mul(MW(A), MT(2), MW(A), R);
    status |= gr_add(MW(A), MW(A), MW(A), R);
    status |= gr_mul(MZ(A), MY(A), MZ(A), R);
    status |= gr_add(MZ(A), MZ(A), MZ(A), R);

    /* X3 = M^2 - 2 S */
    status |= gr_sqr(MX(A), MT(1), R);
    status |= gr_sub(MX(A), MX(A), MT(3), R);
    status |= gr_sub(MX(A), MX(A), MT(3), R);

    /* Y3 = M (S - X3) - 8 Y^4 */
    status |= gr_sub(MT(3), MT(3), MX(A), R);
    status |= gr_mul(MY(A), MT(1), MT(3), R);
    status |= gr_sub(MY(A), MY(A), MT(2), R);

    return status;
}

/*
    A <- A + Q for an affine Q, 13 multiplications; t needs 7 entries.
    Branches where the plain mixed addition branches, on H = 0: Q = +-A
    is the one case the formula cannot take.
*/
static int
_mjac_madd(gr_ptr A, const gr_ec_point_t Q, gr_ptr t, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    truth_t zero;
    int status = GR_SUCCESS;

    /* T0 = Z^2, T3 = H = Qx Z^2 - X, T2 = S2 - Y */
    status |= gr_sqr(MT(0), MZ(A), R);
    status |= gr_mul(MT(3), GR_EC_POINT_X(Q, ctx), MT(0), R);
    status |= gr_sub(MT(3), MT(3), MX(A), R);
    status |= gr_mul(MT(2), GR_EC_POINT_Y(Q, ctx), MZ(A), R);
    status |= gr_mul(MT(2), MT(2), MT(0), R);
    status |= gr_sub(MT(2), MT(2), MY(A), R);

    if (status != GR_SUCCESS)
        return status;

    zero = gr_is_zero(MT(3), R);

    if (zero != T_FALSE)
    {
        truth_t same = (zero == T_TRUE) ? gr_is_zero(MT(2), R) : T_UNKNOWN;

        if (same == T_TRUE)
            return _mjac_dbl(A, t, ctx);

        if (same == T_FALSE)
        {
            status |= _gr_vec_zero(A, 4, R);
            return status;
        }

        return GR_UNABLE;
    }

    /* T4 = I = 4 H^2, T5 = J = H I, T6 = V = X I */
    status |= gr_sqr(MT(4), MT(3), R);
    status |= gr_add(MT(4), MT(4), MT(4), R);
    status |= gr_add(MT(4), MT(4), MT(4), R);
    status |= gr_mul(MT(5), MT(3), MT(4), R);
    status |= gr_mul(MT(6), MX(A), MT(4), R);

    /* Z3 = 2 Z H and W3 = W I^2, before X and Y are written */
    status |= gr_mul(MZ(A), MZ(A), MT(3), R);
    status |= gr_add(MZ(A), MZ(A), MZ(A), R);
    status |= gr_sqr(MT(4), MT(4), R);
    status |= gr_mul(MW(A), MW(A), MT(4), R);

    /* T2 = r = 2 (S2 - Y), T1 = 2 Y J */
    status |= gr_add(MT(2), MT(2), MT(2), R);
    status |= gr_mul(MT(1), MY(A), MT(5), R);
    status |= gr_add(MT(1), MT(1), MT(1), R);

    /* X3 = r^2 - J - 2 V */
    status |= gr_sqr(MX(A), MT(2), R);
    status |= gr_sub(MX(A), MX(A), MT(5), R);
    status |= gr_sub(MX(A), MX(A), MT(6), R);
    status |= gr_sub(MX(A), MX(A), MT(6), R);

    /* Y3 = r (V - X3) - 2 Y J */
    status |= gr_sub(MT(6), MT(6), MX(A), R);
    status |= gr_mul(MY(A), MT(2), MT(6), R);
    status |= gr_sub(MY(A), MY(A), MT(1), R);

    return status;
}

/* A <- the affine Q, whose W is then a4 since Z is one */
static int
_mjac_set_affine(gr_ptr A, const gr_ec_point_t Q, gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    int status = GR_SUCCESS;

    status |= gr_set(MX(A), GR_EC_POINT_X(Q, ctx), R);
    status |= gr_set(MY(A), GR_EC_POINT_Y(Q, ctx), R);
    status |= gr_one(MZ(A), R);
    status |= gr_set(MW(A), GR_EC_A4(ctx), R);

    return status;
}

/*
    Scalar multiplication by a width-w NAF ladder over a table of odd
    multiples P, 3P, 5P, ..., normalized with a single inversion so that
    every addition in the main loop is a mixed addition. Returns
    GR_UNABLE if the table cannot be normalized, which is the case over a
    base ring that is not a field; the caller falls back to the binary
    ladder there.
*/
static int
_mul_fmpz_naf(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n,
        gr_ec_ctx_t ctx)
{
    gr_ctx_struct * R = GR_EC_ELEM_CTX(ctx);
    slong sz = R->sizeof_elem;
    gr_ec_point_struct * T;
    gr_ec_point_struct * A;
    gr_ec_point_struct * D;
    gr_ec_point_struct * acc;
    gr_ptr tab_coords, acc_coords, t;
    slong * digits;
    fmpz_t k;
    slong w, ntab, i, len, bits;
    int status = GR_SUCCESS;

    fmpz_init(k);
    fmpz_abs(k, n);
    bits = fmpz_bits(k);

    w = _naf_window(bits);
    ntab = WORD(1) << (w - 2);

    /* the table of odd multiples, the doubling scratch and the accumulator */
    tab_coords = gr_heap_init_vec(3 * (ntab + 2), R);
    acc_coords = gr_heap_init_vec(3 * (2 * ntab), R);
    T = flint_malloc((ntab + 2) * sizeof(gr_ec_point_struct));
    A = flint_malloc(2 * ntab * sizeof(gr_ec_point_struct));
    digits = flint_malloc((bits + 2) * sizeof(slong));

    for (i = 0; i < ntab + 2; i++)
        T[i].coords = GR_ENTRY(tab_coords, 3 * i, sz);

    for (i = 0; i < 2 * ntab; i++)
        A[i].coords = GR_ENTRY(acc_coords, 3 * i, sz);

    D = &T[ntab];
    acc = &T[ntab + 1];

    /* T[i] = (2i + 1) P */
    status |= gr_ec_point_set(&T[0], P, ctx);

    if (ntab > 1)
    {
        status |= gr_ec_point_dbl(D, P, ctx);

        for (i = 1; i < ntab && status == GR_SUCCESS; i++)
            status |= gr_ec_point_add(&T[i], &T[i - 1], D, ctx);
    }

    /* one inversion normalizes the whole table */
    if (status == GR_SUCCESS)
        status = _gr_ec_point_vec_normalize(A, T, ntab, ctx);

    /* fold the sign of the scalar into the table, then negate it, so
       that the ladder itself never has to */
    for (i = 0; i < ntab && status == GR_SUCCESS; i++)
        if (fmpz_sgn(n) < 0)
            status |= gr_ec_point_neg(&A[i], &A[i], ctx);

    for (i = 0; i < ntab && status == GR_SUCCESS; i++)
        status |= gr_ec_point_neg(&A[ntab + i], &A[i], ctx);

    if (status == GR_SUCCESS)
    {
        /* see _absorbs_safely */
        int domain = (gr_ctx_is_integral_domain(R) == T_TRUE);
        /* the short model runs on the modified Jacobian accumulator */
        int mjac = (gr_ec_ctx_model(ctx) == GR_EC_SHORT_WEIERSTRASS);
        int started = 0;
        gr_ptr macc = NULL;

        len = _wnaf(digits, k, w);

        GR_TMP_INIT_VEC(t, GR_EC_SCRATCH, R);

        if (mjac)
        {
            macc = gr_heap_init_vec(4, R);
            status |= _gr_vec_zero(macc, 4, R);
        }
        else
            status |= gr_ec_point_zero(acc, ctx);

        for (i = len - 1; i >= 0 && status == GR_SUCCESS; i--)
        {
            const gr_ec_point_struct * S;
            truth_t zero;
            slong d = digits[i];

            /*
                Doubling needs no case distinction at all, the identity
                included: Z = 0 goes to Z = 0.
            */
            status |= mjac ? _mjac_dbl(macc, t, ctx)
                           : _gr_ec_jac_dbl_long_ws(acc, acc, t, ctx);

            if (d == 0 || status != GR_SUCCESS)
                continue;

            S = (d > 0) ? &A[(d - 1) / 2] : &A[ntab + (-d - 1) / 2];

            if (gr_ec_point_is_zero(S, ctx) == T_TRUE)
                continue;

            /*
                Read after the doubling, not before: a point of order two
                reaches the identity here, and the mixed addition takes
                neither of its inputs to be one.
            */
            zero = mjac ? gr_is_zero(GR_ENTRY(macc, 2, sz), R)
                        : gr_ec_point_is_zero(acc, ctx);

            if (zero == T_UNKNOWN)
            {
                status |= GR_UNABLE;
                break;
            }

            if (zero == T_TRUE)
            {
                if (!_absorbs_safely(domain, started))
                {
                    status |= GR_UNABLE;
                    break;
                }

                status |= mjac ? _mjac_set_affine(macc, S, ctx)
                               : gr_ec_point_set(acc, S, ctx);
            }
            else
                status |= mjac ? _mjac_madd(macc, S, t, ctx)
                               : _gr_ec_jac_madd_long_ws(acc, acc, S, t, ctx);

            started = 1;
        }

        /* drop W: what the ladder returns is a plain Jacobian point */
        if (mjac)
        {
            if (status == GR_SUCCESS)
                status |= _gr_vec_set(X(acc), macc, 3, R);

            gr_heap_clear_vec(macc, 4, R);
        }

        GR_TMP_CLEAR_VEC(t, GR_EC_SCRATCH, R);
    }

    /* res is left alone on failure: it may alias P, which the caller
       still needs for its fallback */
    if (status == GR_SUCCESS)
        status = gr_ec_point_set(res, acc, ctx);

    gr_heap_clear_vec(tab_coords, 3 * (ntab + 2), R);
    gr_heap_clear_vec(acc_coords, 3 * (2 * ntab), R);
    flint_free(T);
    flint_free(A);
    flint_free(digits);
    fmpz_clear(k);

    return status;
}

/*
    Left to right binary ladder through the public group law, so that it
    serves the affine coordinates too, and works over a ring where the
    NAF table cannot be normalized for want of an inversion.
*/
int
_gr_ec_point_mul_fmpz_binary(gr_ec_point_t res, const gr_ec_point_t P,
        const fmpz_t n, gr_ec_ctx_t ctx)
{
    gr_ec_point_t A, S;
    fmpz_t k;
    slong i, bits;
    int domain = (gr_ctx_is_integral_domain(GR_EC_ELEM_CTX(ctx)) == T_TRUE);
    int started = 0;
    int status = GR_SUCCESS;

    gr_ec_point_init(A, ctx);
    gr_ec_point_init(S, ctx);
    fmpz_init(k);
    fmpz_abs(k, n);

    if (fmpz_sgn(n) < 0)
        status |= gr_ec_point_neg(S, P, ctx);
    else
        status |= gr_ec_point_set(S, P, ctx);

    bits = fmpz_bits(k);

    for (i = bits - 1; i >= 0 && status == GR_SUCCESS; i--)
    {
        status |= gr_ec_point_dbl(A, A, ctx);

        if (fmpz_tstbit(k, i) && status == GR_SUCCESS)
        {
            /* see _absorbs_safely */
            if (!_absorbs_safely(domain, started)
                    && gr_ec_point_is_zero(A, ctx) != T_FALSE)
            {
                status |= GR_UNABLE;
                break;
            }

            status |= gr_ec_point_add(A, A, S, ctx);
            started = 1;
        }
    }

    if (status == GR_SUCCESS)
        status = gr_ec_point_set(res, A, ctx);

    fmpz_clear(k);
    gr_ec_point_clear(A, ctx);
    gr_ec_point_clear(S, ctx);

    return status;
}

/* the ladder itself, on a scalar that is already as short as it will get */
static int
_mul_ladder(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n,
        gr_ec_ctx_t ctx)
{
    int status;

    if (gr_ec_ctx_coords(ctx) != GR_EC_JACOBIAN)
        return _gr_ec_point_mul_fmpz_binary(res, P, n, ctx);

    status = _mul_fmpz_naf(res, P, n, ctx);

    if (status != GR_SUCCESS)
        status = _gr_ec_point_mul_fmpz_binary(res, P, n, ctx);

    return status;
}

int
gr_ec_point_mul_fmpz(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n,
        gr_ec_ctx_t ctx)
{
    truth_t zero = gr_ec_point_is_zero(P, ctx);
    int status;

    if (fmpz_is_zero(n) || zero == T_TRUE)
        return gr_ec_point_zero(res, ctx);

    if (zero == T_UNKNOWN)
        return GR_UNABLE;

    /*
        Reduce the scalar modulo the cardinality if it happens to be
        known; it is never computed for this. Only over a field, since
        over a ring that is not one the points need not form a group.
    */
    if (!fmpz_is_zero(&GR_EC_CTX(ctx)->cardinality)
            && fmpz_cmpabs(n, &GR_EC_CTX(ctx)->cardinality) >= 0
            && gr_ctx_is_field(GR_EC_ELEM_CTX(ctx)) == T_TRUE)
    {
        fmpz_t k;

        fmpz_init(k);
        fmpz_mod(k, n, &GR_EC_CTX(ctx)->cardinality);

        if (fmpz_is_zero(k))
            status = gr_ec_point_zero(res, ctx);
        else
            status = _mul_ladder(res, P, k, ctx);

        fmpz_clear(k);

        return status;
    }

    return _mul_ladder(res, P, n, ctx);
}

int
gr_ec_point_mul_ui(gr_ec_point_t res, const gr_ec_point_t P, ulong n,
        gr_ec_ctx_t ctx)
{
    fmpz_t t;
    int status;

    fmpz_init_set_ui(t, n);
    status = gr_ec_point_mul_fmpz(res, P, t, ctx);
    fmpz_clear(t);

    return status;
}

int
gr_ec_point_mul_si(gr_ec_point_t res, const gr_ec_point_t P, slong n,
        gr_ec_ctx_t ctx)
{
    fmpz_t t;
    int status;

    fmpz_init(t);
    fmpz_set_si(t, n);
    status = gr_ec_point_mul_fmpz(res, P, t, ctx);
    fmpz_clear(t);

    return status;
}

/*
    2^k P, by repeated doubling. A negative k would be point halving:
    that is a real operation on a curve, but it is not single valued (a
    point has up to four halves) and computing it needs the division
    polynomials, so it is out of the domain here; see
    gr_ec_point_div_ui.
*/
int
gr_ec_point_mul_2exp_si(gr_ec_point_t res, const gr_ec_point_t P, slong k,
        gr_ec_ctx_t ctx)
{
    int status;
    slong i;

    if (k < 0)
        return GR_DOMAIN;

    status = gr_ec_point_set(res, P, ctx);

    for (i = 0; i < k && status == GR_SUCCESS; i++)
        status = gr_ec_point_dbl(res, res, ctx);

    return status;
}

int
gr_ec_point_mul_2exp_fmpz(gr_ec_point_t res, const gr_ec_point_t P,
        const fmpz_t k, gr_ec_ctx_t ctx)
{
    if (fmpz_sgn(k) < 0)
        return GR_DOMAIN;

    /* 2^k O = O for every k, including one too large to iterate over */
    if (gr_ec_point_is_zero(P, ctx) == T_TRUE)
        return gr_ec_point_zero(res, ctx);

    if (!fmpz_fits_si(k))
        return GR_UNABLE;

    return gr_ec_point_mul_2exp_si(res, P, fmpz_get_si(k), ctx);
}
