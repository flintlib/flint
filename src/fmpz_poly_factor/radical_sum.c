/*
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "longlong.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_factor.h"
#include "fmpq.h"
#include "fmpz_poly.h"
#include "fmpq_poly.h"
#include "fmpz_poly_factor.h"

/*
    Recognise f as a (translated) Swinnerton-Dyer type polynomial

        f(x + c) = prod over all sign vectors e of (x - sum_i e_i sqrt(a_i))

    with integers a_1, ..., a_k multiplicatively independent modulo squares,
    and return 1 in that case, which certifies that f is irreducible: the
    field Q(sqrt(a_1), ..., sqrt(a_k)) then has degree 2^k = deg f and the
    2^k conjugates of theta = sum sqrt(a_i) are distinct, so the minimal
    polynomial of theta is f(x + c). Return 0 otherwise (nothing is claimed).

    Such polynomials are the classical worst case for lattice-based
    recombination: they split into many factors of degree <= 2 modulo every
    prime. The test follows the Prism implementation of Ye and Zhang.

    Recognition: with g = f(x + c) centred and even, the moment series of the
    roots satisfies

        log( 2^-k sum_beta exp(t beta) ) = sum_i log cosh(t sqrt(a_i)),

    so the power sums of the roots of g determine the power sums of the a_i,
    hence a degree k auxiliary polynomial whose roots are the a_i. The a_i
    are found by factoring it, and the certificate is completed by rebuilding
    the radical-sum polynomial from them and comparing exactly.
*/

/* S(x) <- S(x + sqrt(a)) S(x - sqrt(a)) = A^2 - a B^2 where
   S(x + y) = A + y B mod y^2 - a */
static void
_radical_step(fmpz_poly_t S, const fmpz_t a)
{
    slong i;
    fmpz_poly_t A, B, T, U;
    fmpz_t c;

    fmpz_poly_init(A); fmpz_poly_init(B); fmpz_poly_init(T); fmpz_poly_init(U);
    fmpz_init(c);

    for (i = fmpz_poly_degree(S); i >= 0; i--)
    {
        /* (A + yB)(x + y) + s_i = (xA + aB + s_i) + y(A + xB) */
        fmpz_poly_shift_left(T, A, 1);
        fmpz_poly_scalar_addmul_fmpz(T, B, a);
        fmpz_poly_get_coeff_fmpz(c, S, i);
        if (!fmpz_is_zero(c))
        {
            fmpz_t d;
            fmpz_init(d);
            fmpz_poly_get_coeff_fmpz(d, T, 0);
            fmpz_add(d, d, c);
            fmpz_poly_set_coeff_fmpz(T, 0, d);
            fmpz_clear(d);
        }
        fmpz_poly_shift_left(U, B, 1);
        fmpz_poly_add(U, U, A);
        fmpz_poly_swap(A, T);
        fmpz_poly_swap(B, U);
    }

    fmpz_poly_sqr(T, A);
    fmpz_poly_sqr(U, B);
    fmpz_poly_scalar_mul_fmpz(U, U, a);
    fmpz_poly_sub(S, T, U);

    fmpz_poly_clear(A); fmpz_poly_clear(B); fmpz_poly_clear(T); fmpz_poly_clear(U);
    fmpz_clear(c);
}

/* rank over GF(2) of the squarefree parts of the a_i (with the sign) */
static slong
_square_class_rank(const fmpz * a, slong k)
{
    slong i, j, l, nprimes = 0, rank, words;
    fmpz * primes = NULL;
    ulong ** rows;
    fmpz_factor_t fac;

    rows = flint_malloc(k * sizeof(ulong *));
    for (i = 0; i < k; i++)
        rows[i] = NULL;

    /* collect primes with odd exponent */
    for (i = 0; i < k; i++)
    {
        fmpz_factor_init(fac);
        fmpz_factor(fac, a + i);
        for (j = 0; j < fac->num; j++)
        {
            if ((fac->exp[j] & 1) == 0)
                continue;
            for (l = 0; l < nprimes; l++)
                if (fmpz_equal(primes + l, fac->p + j))
                    break;
            if (l == nprimes)
            {
                primes = flint_realloc(primes, (nprimes + 1) * sizeof(fmpz));
                fmpz_init_set(primes + nprimes, fac->p + j);
                nprimes++;
            }
        }
        fmpz_factor_clear(fac);
    }

    words = (nprimes + 1 + FLINT_BITS - 1) / FLINT_BITS + 1;
    for (i = 0; i < k; i++)
    {
        rows[i] = flint_calloc(words, sizeof(ulong));
        fmpz_factor_init(fac);
        fmpz_factor(fac, a + i);
        if (fac->sign < 0)
            rows[i][0] |= 1;
        for (j = 0; j < fac->num; j++)
        {
            if ((fac->exp[j] & 1) == 0)
                continue;
            for (l = 0; l < nprimes; l++)
                if (fmpz_equal(primes + l, fac->p + j))
                    break;
            rows[i][(l + 1) / FLINT_BITS] |= UWORD(1) << ((l + 1) % FLINT_BITS);
        }
        fmpz_factor_clear(fac);
    }

    /* Gaussian elimination over GF(2) */
    rank = 0;
    for (l = 0; l <= nprimes && rank < k; l++)
    {
        slong w = l / FLINT_BITS;
        ulong bit = UWORD(1) << (l % FLINT_BITS);

        for (i = rank; i < k; i++)
            if (rows[i][w] & bit)
                break;
        if (i == k)
            continue;
        {
            ulong * t = rows[i]; rows[i] = rows[rank]; rows[rank] = t;
        }
        for (i = 0; i < k; i++)
            if (i != rank && (rows[i][w] & bit))
                for (j = 0; j < words; j++)
                    rows[i][j] ^= rows[rank][j];
        rank++;
    }

    for (i = 0; i < k; i++)
        flint_free(rows[i]);
    flint_free(rows);
    for (l = 0; l < nprimes; l++)
        fmpz_clear(primes + l);
    flint_free(primes);

    return rank;
}

int
_fmpz_poly_factor_is_radical_sum(const fmpz_poly_t f)
{
    slong n = fmpz_poly_degree(f), k, j, m;
    int res = 0;
    fmpz_t c, t, b;
    fmpz_poly_t g, ps, Q, aux, S;
    fmpq_poly_t M, C, LM, LC;
    fmpz * a = NULL;
    fmpz_poly_factor_t F;

    /* below degree 64 the general algorithm is fast and the test would
       mostly be overhead (e.g. on the many small even minimal polynomials
       factored by qqbar) */
    if (n < 64 || (n & (n - 1)) != 0 || !fmpz_is_one(fmpz_poly_lead(f)))
        return 0;

    k = FLINT_BIT_COUNT(n) - 1;

    if (!fmpz_divisible_si(f->coeffs + n - 1, n))
        return 0;

    fmpz_init(c); fmpz_init(t); fmpz_init(b);

    /* c = -f_{n-1}/n; the centred polynomial must be even. Its coefficient
       of x^{n-3} is sum_{j=n-3}^{n} f_j binom(j, n-3) c^{j-n+3}; check
       it before the O(n^2) Taylor shift. */
    fmpz_divexact_si(c, f->coeffs + n - 1, n);
    fmpz_neg(c, c);
    fmpz_zero(t);
    for (j = n; j >= n - 3; j--)
    {
        fmpz_bin_uiui(b, j, n - 3);
        fmpz_mul(b, b, f->coeffs + j);
        {
            fmpz_t cp;
            fmpz_init(cp);
            fmpz_pow_ui(cp, c, j - (n - 3));
            fmpz_addmul(t, b, cp);
            fmpz_clear(cp);
        }
    }
    if (!fmpz_is_zero(t))
    {
        fmpz_clear(c); fmpz_clear(t); fmpz_clear(b);
        return 0;
    }

    fmpz_poly_init(g); fmpz_poly_init(ps); fmpz_poly_init(Q);
    fmpz_poly_init(aux); fmpz_poly_init(S);
    fmpq_poly_init(M); fmpq_poly_init(C); fmpq_poly_init(LM); fmpq_poly_init(LC);
    fmpz_poly_factor_init(F);

    fmpz_poly_taylor_shift(g, f, c);

    for (j = 1; j < n; j += 2)
        if (!fmpz_is_zero(g->coeffs + j))
            goto cleanup;

    /* power sums p_0, ..., p_{2k} of the roots of g */
    fmpz_poly_power_sums(ps, g, 2 * k + 1);

    /* M(u) = sum_j p_{2j} / (2^k (2j)!) u^j,  C(u) = cosh(sqrt(u)) */
    for (j = 0; j <= k; j++)
    {
        fmpq_t q;
        fmpq_init(q);
        fmpz_poly_get_coeff_fmpz(fmpq_numref(q), ps, 2 * j);
        fmpz_fac_ui(fmpq_denref(q), 2 * j);
        fmpz_mul_2exp(fmpq_denref(q), fmpq_denref(q), k);
        fmpq_canonicalise(q);
        fmpq_poly_set_coeff_fmpq(M, j, q);
        fmpz_one(fmpq_numref(q));
        fmpz_fac_ui(fmpq_denref(q), 2 * j);
        fmpq_poly_set_coeff_fmpq(C, j, q);
        fmpq_clear(q);
    }

    fmpq_poly_log_series(LM, M, k + 1);
    fmpq_poly_log_series(LC, C, k + 1);

    /* power sums P_m = sum_i a_i^m = LM_m / LC_m must be integers */
    fmpz_poly_set_coeff_si(Q, 0, k);
    for (m = 1; m <= k; m++)
    {
        fmpq_t x, y;
        fmpq_init(x); fmpq_init(y);
        fmpq_poly_get_coeff_fmpq(x, LM, m);
        fmpq_poly_get_coeff_fmpq(y, LC, m);
        if (fmpq_is_zero(y))
        {
            fmpq_clear(x); fmpq_clear(y);
            goto cleanup;
        }
        fmpq_div(x, x, y);
        if (!fmpz_is_one(fmpq_denref(x)))
        {
            fmpq_clear(x); fmpq_clear(y);
            goto cleanup;
        }
        fmpz_poly_set_coeff_fmpz(Q, m, fmpq_numref(x));
        fmpq_clear(x); fmpq_clear(y);
    }

    /* auxiliary polynomial with roots a_1, ..., a_k */
    fmpz_poly_power_sums_to_poly(aux, Q);
    if (fmpz_poly_degree(aux) != k)
        goto cleanup;

    fmpz_poly_factor(F, aux);
    {
        slong total = 0;
        for (j = 0; j < F->num; j++)
        {
            if (fmpz_poly_degree(F->p + j) != 1 || F->exp[j] != 1 ||
                !fmpz_is_one(fmpz_poly_lead(F->p + j)))
                goto cleanup;
            total++;
        }
        if (total != k)
            goto cleanup;
    }

    a = _fmpz_vec_init(k);
    for (j = 0; j < k; j++)
    {
        fmpz_neg(a + j, F->p[j].coeffs + 0);
        if (fmpz_is_zero(a + j) || fmpz_bits(a + j) > 128)
            goto cleanup;
    }

    if (_square_class_rank(a, k) != k)
        goto cleanup;

    /* exact certificate: rebuild and compare */
    fmpz_poly_zero(S);
    fmpz_poly_set_coeff_ui(S, 1, 1);
    for (j = 0; j < k; j++)
        _radical_step(S, a + j);

    res = fmpz_poly_equal(S, g);

cleanup:
    if (a != NULL)
        _fmpz_vec_clear(a, k);
    fmpz_poly_factor_clear(F);
    fmpq_poly_clear(M); fmpq_poly_clear(C); fmpq_poly_clear(LM); fmpq_poly_clear(LC);
    fmpz_poly_clear(g); fmpz_poly_clear(ps); fmpz_poly_clear(Q);
    fmpz_poly_clear(aux); fmpz_poly_clear(S);
    fmpz_clear(c); fmpz_clear(t); fmpz_clear(b);

    return res;
}
