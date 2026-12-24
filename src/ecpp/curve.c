/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpn_extras.h"
#include "fmpz.h"
#include "ecpp/impl.h"

/*
    Arithmetic on y^2 = x^3 + a x + b over Z/NZ in Jacobian coordinates.

    The formulas are used without any case distinction. This is what makes
    the certificate check rigorous for composite N: for every prime p | N,
    the computed Z coordinate of a doubling is 2 Y1 Z1 and that of an
    addition is 2 Z1 H, so once Z = 0 mod p it stays 0 mod p, and every
    exceptional case (adding P to +-P, doubling a point of order 2, any
    operation involving the point at infinity) produces Z = 0 mod p.
    Hence, if the final Z is a unit mod N, then modulo every p | N all
    intermediate operations were generic additions or doublings of affine
    points, and the result is the true multiple of the point mod p.
*/

#define X(P) (P)
#define Y(P) ((P) + n)
#define Z(P) ((P) + 2 * n)

/*
    Modified Jacobian coordinates (X, Y, Z, W) with W = a Z^4 [Cohen,
    Miyaji and Ono 1998]: carrying W makes a doubling cost 4 M + 4 S
    instead of 2 M + 8 S for the usual Jacobian doubling (squarings are
    not cheaper than multiplications here), and a mixed addition 9 M + 4 S
    (dropping W, 8 M + 3 S). The X, Y, Z computed are exactly those of
    the Jacobian doubling, with the same Z3 = 2 Y1 Z1, so the exceptional
    cases argument above is unchanged. R may alias P.
*/
#define W(P) ((P) + 3 * n)

static void
_mjac_dbl(nn_ptr R, nn_srcptr P, nn_ptr tmp, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;
    nn_ptr XX = tmp, T = tmp + n, U = tmp + 2 * n, S = tmp + 3 * n;

    ecpp_fp_sqr(XX, X(P), ctx);

    /* T = 2 Y^2, U = 2 T^2 = 8 Y^4, S = 2 X T = 4 X Y^2 */
    ecpp_fp_sqr(T, Y(P), ctx);
    ecpp_fp_dbl(T, T, ctx);
    ecpp_fp_sqr(U, T, ctx);
    ecpp_fp_dbl(U, U, ctx);
    ecpp_fp_mul(S, X(P), T, ctx);
    ecpp_fp_dbl(S, S, ctx);

    /* M = 3 XX + W, stored in T */
    ecpp_fp_dbl(T, XX, ctx);
    ecpp_fp_add(T, T, XX, ctx);
    ecpp_fp_add(T, T, W(P), ctx);

    /* W3 = 2 U W, Z3 = 2 Y Z (before X, Y are overwritten) */
    ecpp_fp_mul(W(R), U, W(P), ctx);
    ecpp_fp_dbl(W(R), W(R), ctx);
    ecpp_fp_mul(Z(R), Y(P), Z(P), ctx);
    ecpp_fp_dbl(Z(R), Z(R), ctx);

    /* X3 = M^2 - 2 S */
    ecpp_fp_sqr(X(R), T, ctx);
    ecpp_fp_sub(X(R), X(R), S, ctx);
    ecpp_fp_sub(X(R), X(R), S, ctx);

    /* Y3 = M (S - X3) - U */
    ecpp_fp_sub(S, S, X(R), ctx);
    ecpp_fp_mul(Y(R), T, S, ctx);
    ecpp_fp_sub(Y(R), Y(R), U, ctx);
}

/*
    R = P + (Qx, Qy) in modified Jacobian coordinates (madd-2007-bl with
    Z3 = 2 Z1 H), 9 M + 4 S: with I = 4 H^2, the new W = a (2 Z1 H)^4 is
    W1 I^2. R may alias P; tmp has room for 7 n limbs (4 n for doubling).
*/
static void
_mjac_madd(nn_ptr R, nn_srcptr P, nn_srcptr Qx, nn_srcptr Qy, nn_ptr tmp, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;
    nn_ptr Z1Z1 = tmp, U2 = tmp + n, S2 = tmp + 2 * n, H = tmp + 3 * n;
    nn_ptr I = tmp + 4 * n, J = tmp + 5 * n, V = tmp + 6 * n;

    ecpp_fp_sqr(Z1Z1, Z(P), ctx);
    ecpp_fp_mul(U2, Qx, Z1Z1, ctx);
    ecpp_fp_mul(S2, Qy, Z(P), ctx);
    ecpp_fp_mul(S2, S2, Z1Z1, ctx);
    ecpp_fp_sub(H, U2, X(P), ctx);

    /* I = 4 H^2, J = H I, V = X1 I */
    ecpp_fp_sqr(I, H, ctx);
    ecpp_fp_dbl(I, I, ctx);
    ecpp_fp_dbl(I, I, ctx);
    ecpp_fp_mul(J, H, I, ctx);
    ecpp_fp_mul(V, X(P), I, ctx);

    /* Z3 = 2 Z1 H, W3 = W1 I^2 */
    ecpp_fp_mul(Z(R), Z(P), H, ctx);
    ecpp_fp_dbl(Z(R), Z(R), ctx);
    ecpp_fp_sqr(I, I, ctx);
    ecpp_fp_mul(W(R), W(P), I, ctx);

    /* r = 2 (S2 - Y1), stored in S2; 2 Y1 J, stored in U2 */
    ecpp_fp_sub(S2, S2, Y(P), ctx);
    ecpp_fp_dbl(S2, S2, ctx);
    ecpp_fp_mul(U2, Y(P), J, ctx);
    ecpp_fp_dbl(U2, U2, ctx);

    /* X3 = r^2 - J - 2 V */
    ecpp_fp_sqr(X(R), S2, ctx);
    ecpp_fp_sub(X(R), X(R), J, ctx);
    ecpp_fp_sub(X(R), X(R), V, ctx);
    ecpp_fp_sub(X(R), X(R), V, ctx);

    /* Y3 = r (V - X3) - 2 Y1 J */
    ecpp_fp_sub(V, V, X(R), ctx);
    ecpp_fp_mul(Y(R), S2, V, ctx);
    ecpp_fp_sub(Y(R), Y(R), U2, ctx);
}

/* width-w NAF digits of k > 0, least significant first; returns length */
static slong
_wnaf(signed char * dig, const fmpz_t k, int w)
{
    fmpz_t t;
    slong len = 0;
    slong half = WORD(1) << (w - 1), full = WORD(1) << w;

    fmpz_init_set(t, k);
    while (!fmpz_is_zero(t))
    {
        slong d = 0;
        if (fmpz_is_odd(t))
        {
            d = fmpz_fdiv_ui(t, full);
            if (d >= half)
                d -= full;
            fmpz_sub_si(t, t, d);
        }
        dig[len++] = (signed char) d;
        fmpz_fdiv_q_2exp(t, t, 1);
    }
    fmpz_clear(t);
    return len;
}

/*
    Convert the Jacobian points P_0, ..., P_(m-1) to affine coordinates
    (x_i, y_i) with one inversion. Returns 0 if some Z is not a unit.
*/
static int
_jac_batch_to_affine(nn_ptr xy, nn_srcptr P, slong m, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n, i;
    nn_ptr acc, zi, t;
    fmpz_t z, N;
    int ok;

    acc = flint_malloc((m + 2) * n * sizeof(ulong));
    zi = acc + m * n;
    t = zi + n;

    /* acc_i = Z_0 ... Z_i */
    flint_mpn_copyi(acc, P + 2 * n, n);
    for (i = 1; i < m; i++)
        ecpp_fp_mul(acc + i * n, acc + (i - 1) * n, P + 3 * i * n + 2 * n, ctx);

    fmpz_init(z);
    fmpz_init(N);
    fmpz_set_ui_array(N, ctx->N, n);
    ecpp_fp_get_fmpz(z, acc + (m - 1) * n, ctx);
    ok = fmpz_invmod(z, z, N);

    if (ok)
    {
        ecpp_fp_set_fmpz(zi, z, ctx);
        for (i = m - 1; i >= 0; i--)
        {
            /* t = 1 / Z_i */
            if (i > 0)
            {
                ecpp_fp_mul(t, zi, acc + (i - 1) * n, ctx);
                ecpp_fp_mul(zi, zi, P + 3 * i * n + 2 * n, ctx);
            }
            else
                flint_mpn_copyi(t, zi, n);

            /* x = X / Z^2, y = Y / Z^3 */
            ecpp_fp_sqr(acc + i * n, t, ctx);   /* acc_i no longer needed */
            ecpp_fp_mul(xy + 2 * i * n, P + 3 * i * n, acc + i * n, ctx);
            ecpp_fp_mul(acc + i * n, acc + i * n, t, ctx);
            ecpp_fp_mul(xy + 2 * i * n + n, P + 3 * i * n + n, acc + i * n, ctx);
        }
    }

    fmpz_clear(z);
    fmpz_clear(N);
    flint_free(acc);
    return ok;
}

/*
    R = k P for k >= 1, P = (Px, Py) affine, using a width-w NAF with an
    affine table of odd multiples. Returns 0 if a table entry has a
    non-invertible Z (R is then undefined). The exceptional cases argument
    above applies verbatim: table entries are computed with the same
    formulas and their Z coordinates are verified to be units.
*/
int
ecpp_jac_mul_fmpz(nn_ptr R, nn_srcptr Px, nn_srcptr Py, const fmpz_t k, nn_srcptr a, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n, i, len, bits = fmpz_bits(k), tsize;
    signed char * dig;
    nn_ptr tabJ, tab, P2, ny, RW, scratch;
    int w, ok = 1;

    if (fmpz_sgn(k) <= 0)
        return 0;

    w = (bits <= 4) ? 1 : (bits < 24) ? 2 : (bits < 80) ? 3 : (bits < 300) ? 4 : (bits < 1200) ? 5 : 6;
    tsize = (w == 1) ? 1 : WORD(1) << (w - 2);  /* odd multiples 1, ..., 2^(w-1) - 1 */

    dig = flint_malloc(bits + 2);
    len = _wnaf(dig, k, FLINT_MAX(w, 2));

    /* the tables, 2P, a negated y, the accumulator and scratch space */
    tabJ = flint_malloc((3 * tsize + 2 * tsize + 4 + 1 + 4 + 7) * n * sizeof(ulong));
    tab = tabJ + 3 * tsize * n;
    P2 = tab + 2 * tsize * n;
    ny = P2 + 4 * n;
    RW = ny + n;
    scratch = RW + 4 * n;

    /* tabJ[0] = P */
    flint_mpn_copyi(tabJ, Px, n);
    flint_mpn_copyi(tabJ + n, Py, n);
    flint_mpn_copyi(tabJ + 2 * n, ctx->one, n);

    /* tabJ[i] = tabJ[i - 1] + 2P, with 2P made affine first */
    if (tsize > 1)
    {
        nn_ptr p2a = flint_malloc(2 * n * sizeof(ulong));

        flint_mpn_copyi(P2, tabJ, 3 * n);
        flint_mpn_copyi(W(P2), a, n);
        _mjac_dbl(P2, P2, scratch, ctx);
        ok = _jac_batch_to_affine(p2a, P2, 1, ctx);

        /* W of the accumulator RW is not needed here */
        flint_mpn_zero(W(RW), n);
        for (i = 1; ok && i < tsize; i++)
        {
            flint_mpn_copyi(RW, tabJ + 3 * (i - 1) * n, 3 * n);
            _mjac_madd(RW, RW, p2a, p2a + n, scratch, ctx);
            flint_mpn_copyi(tabJ + 3 * i * n, RW, 3 * n);
        }

        flint_free(p2a);
    }

    if (ok)
        ok = _jac_batch_to_affine(tab, tabJ, tsize, ctx);

    if (ok)
    {
        slong d = dig[len - 1];   /* positive */

        /* modified Jacobian accumulator */
        flint_mpn_copyi(X(RW), tab + 2 * (d / 2) * n, n);
        flint_mpn_copyi(Y(RW), tab + 2 * (d / 2) * n + n, n);
        flint_mpn_copyi(Z(RW), ctx->one, n);
        flint_mpn_copyi(W(RW), a, n);

        for (i = len - 2; i >= 0; i--)
        {
            _mjac_dbl(RW, RW, scratch, ctx);
            d = dig[i];
            if (d > 0)
                _mjac_madd(RW, RW, tab + 2 * (d / 2) * n, tab + 2 * (d / 2) * n + n, scratch, ctx);
            else if (d < 0)
            {
                ecpp_fp_neg(ny, tab + 2 * ((-d) / 2) * n + n, ctx);
                _mjac_madd(RW, RW, tab + 2 * ((-d) / 2) * n, ny, scratch, ctx);
            }
        }

        flint_mpn_copyi(R, RW, 3 * n);
    }

    flint_free(dig);
    flint_free(tabJ);
    return ok;
}

/* affine coordinates of a Jacobian point; returns 0 if Z is not a unit */
static int
_jac_to_affine(nn_ptr x, nn_ptr y, nn_srcptr P, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;
    fmpz_t z, N;
    nn_ptr zi, zi2;
    int ok;
    TMP_INIT;

    TMP_START;
    zi = TMP_ALLOC(2 * n * sizeof(ulong));
    zi2 = zi + n;

    fmpz_init(z);
    fmpz_init(N);
    fmpz_set_ui_array(N, ctx->N, n);
    ecpp_fp_get_fmpz(z, Z(P), ctx);
    ok = fmpz_invmod(z, z, N);
    if (ok)
    {
        ecpp_fp_set_fmpz(zi, z, ctx);
        ecpp_fp_sqr(zi2, zi, ctx);
        ecpp_fp_mul(x, X(P), zi2, ctx);
        ecpp_fp_mul(zi2, zi2, zi, ctx);
        ecpp_fp_mul(y, Y(P), zi2, ctx);
    }
    fmpz_clear(z);
    fmpz_clear(N);
    TMP_END;
    return ok;
}

int
ecpp_check_point(nn_ptr Qx, nn_ptr Qy, nn_srcptr Px, nn_srcptr Py,
    nn_srcptr a, const fmpz_t k, const fmpz_t q, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;
    nn_ptr R, x, y, t;
    fmpz_t q1;
    int ok;

    if (fmpz_cmp_ui(q, 3) < 0 || fmpz_sgn(k) <= 0)
        return 0;

    R = flint_malloc(6 * n * sizeof(ulong));
    x = R + 3 * n;
    y = R + 4 * n;
    t = R + 5 * n;
    fmpz_init(q1);

    ok = ecpp_jac_mul_fmpz(R, Px, Py, k, a, ctx);
    if (ok)
        ok = _jac_to_affine(x, y, R, ctx);

    if (ok)
    {
        fmpz_sub_ui(q1, q, 1);
        if (!ecpp_jac_mul_fmpz(R, x, y, q1, a, ctx))
        {
            ok = -1;
            goto done;
        }

        /* (q - 1) Q = -Q, i.e. X = x Z^2, Y = -y Z^3 with Z a unit */
        ecpp_fp_sqr(t, Z(R), ctx);
        ecpp_fp_mul(t, t, x, ctx);
        ok = ecpp_fp_equal(t, X(R), ctx) ? 1 : -1;
        if (ok == 1)
        {
            ecpp_fp_sqr(t, Z(R), ctx);
            ecpp_fp_mul(t, t, Z(R), ctx);
            ecpp_fp_mul(t, t, y, ctx);
            ecpp_fp_add(t, t, Y(R), ctx);
            ok = ecpp_fp_is_zero(t, ctx) ? 1 : -1;
        }
        if (ok == 1)
        {
            fmpz_t z, N;
            fmpz_init(z);
            fmpz_init(N);
            fmpz_set_ui_array(N, ctx->N, n);
            ecpp_fp_get_fmpz(z, Z(R), ctx);
            fmpz_gcd(z, z, N);
            ok = fmpz_is_one(z) ? 1 : -1;
            fmpz_clear(z);
            fmpz_clear(N);
        }
    }

done:
    if (ok == 1 && Qx != NULL)
    {
        flint_mpn_copyi(Qx, x, n);
        flint_mpn_copyi(Qy, y, n);
    }

    fmpz_clear(q1);
    flint_free(R);
    return ok;
}
