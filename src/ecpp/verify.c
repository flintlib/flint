/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "fmpz.h"
#include "ecpp/impl.h"

/*
    Theorem (Goldwasser-Kilian, Atkin-Morain). Let n > 1 with gcd(n, 6) = 1,
    E : y^2 = x^3 + a x + b with gcd(4 a^3 + 27 b^2, n) = 1, q a prime with
    q > (n^(1/4) + 1)^2 and P in E(Z/nZ) such that, for every prime p | n,
    Q = k P is not the point at infinity mod p and q Q is. Then n is prime.

    The conditions mod p for all p | n are established by ecpp_check_point.
*/

/* q > (n^(1/4) + 1)^2, checked as (isqrt(q) - 1)^4 > n */
int
ecpp_q_large_enough(const fmpz_t q, const fmpz_t n)
{
    fmpz_t s;
    int ok;

    /* q^2 < 2^(2 bits(q)) <= 2^(bits(n) - 1) <= n */
    if (fmpz_sgn(q) <= 0 || 2 * fmpz_bits(q) < fmpz_bits(n))
        return 0;
    /* (isqrt(q) - 1)^4 >= 2^(2 bits(q) - 6) >= 2^(bits(n) + 3) > n */
    if (2 * fmpz_bits(q) > fmpz_bits(n) + 8)
        return 1;

    fmpz_init(s);
    fmpz_sqrt(s, q);
    fmpz_sub_ui(s, s, 1);
    fmpz_mul(s, s, s);
    fmpz_mul(s, s, s);
    ok = (fmpz_cmp(s, n) > 0);
    fmpz_clear(s);
    return ok;
}

int
ecpp_verify_step(const ecpp_step_struct * st)
{
    fmpz_t a, b, x, y, t, u, k;
    const fmpz * n = st->n;
    int ok = 0;

    if (fmpz_cmp_ui(n, 5) <= 0 || fmpz_is_even(n) || fmpz_divisible_si(n, 3))
        return 0;
    if (st->P->zero || fmpz_sgn(st->m) <= 0 || fmpz_cmp_ui(st->q, 3) < 0)
        return 0;
    if (!ecpp_q_large_enough(st->q, n))
        return 0;

    fmpz_init(a); fmpz_init(b); fmpz_init(x); fmpz_init(y);
    fmpz_init(t); fmpz_init(u); fmpz_init(k);

    fmpz_mod(a, st->a, n);
    fmpz_mod(b, st->b, n);
    fmpz_mod(x, &st->P->x, n);
    fmpz_mod(y, &st->P->y, n);

    /* q | m */
    fmpz_fdiv_qr(k, t, st->m, st->q);
    if (!fmpz_is_zero(t))
        goto cleanup;

    /* gcd(4 a^3 + 27 b^2, n) = 1 */
    fmpz_powm_ui(t, a, 3, n);
    fmpz_mul_ui(t, t, 4);
    fmpz_powm_ui(u, b, 2, n);
    fmpz_addmul_ui(t, u, 27);
    fmpz_gcd(t, t, n);
    if (!fmpz_is_one(t))
        goto cleanup;

    /* P on the curve */
    fmpz_mul(t, x, x);
    fmpz_add(t, t, a);
    fmpz_mul(t, t, x);
    fmpz_add(t, t, b);
    fmpz_submul(t, y, y);
    fmpz_mod(t, t, n);
    if (!fmpz_is_zero(t))
        goto cleanup;

    {
        ecpp_fp_ctx_t ctx;
        nn_ptr tmp;
        slong nl;

        if (fmpz_size(n) > ECPP_FP_MAX_LIMBS)
            goto cleanup;

        ecpp_fp_ctx_init(ctx, n);
        nl = ctx->n;
        tmp = flint_malloc(3 * nl * sizeof(ulong));
        ecpp_fp_set_fmpz(tmp, x, ctx);
        ecpp_fp_set_fmpz(tmp + nl, y, ctx);
        ecpp_fp_set_fmpz(tmp + 2 * nl, a, ctx);
        ok = (ecpp_check_point(NULL, NULL, tmp, tmp + nl, tmp + 2 * nl, k, st->q, ctx) == 1);
        flint_free(tmp);
        ecpp_fp_ctx_clear(ctx);
    }

cleanup:
    fmpz_clear(a); fmpz_clear(b); fmpz_clear(x); fmpz_clear(y);
    fmpz_clear(t); fmpz_clear(u); fmpz_clear(k);
    return ok;
}

/* the end of the chain: below 2^64, where primality is decided directly
   (also on 32-bit systems, so that certificates are portable) */
static int
_small_is_prime(const fmpz_t q)
{
    if (fmpz_sgn(q) <= 0 || fmpz_bits(q) > 64)
        return 0;
    if (fmpz_abs_fits_ui(q))
        return n_is_prime(fmpz_get_ui(q));
    return fmpz_is_prime(q) == 1;
}

int
ecpp_verify(const ecpp_cert_t cert, const fmpz_t n)
{
    slong i;
    const fmpz * last;

    if (fmpz_sgn(n) <= 0)
        return 0;

    if (cert->length == 0)
        return _small_is_prime(n);

    if (!fmpz_equal(cert->steps[0].n, n))
        return 0;

    for (i = 0; i < cert->length; i++)
    {
        if (i > 0 && !fmpz_equal(cert->steps[i].n, cert->steps[i - 1].q))
            return 0;
        if (!ecpp_verify_step(cert->steps + i))
            return 0;
    }

    last = cert->steps[cert->length - 1].q;
    return _small_is_prime(last);
}
