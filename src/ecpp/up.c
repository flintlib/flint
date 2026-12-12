/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "ecpp/impl.h"

/*
    One step of the up-run: given N, D, m = k q from the down-run, find a
    root of the class polynomial of D mod N, build the curve with this
    j-invariant (or the right twist of it), and find a point P with
    k P != 0 and q (k P) = 0.
*/

/* find j mod N for the discriminant D */
static int
_cm_j_invariant(fmpz_t j, const ecpp_down_struct * d, flint_rand_t state)
{
    const fmpz * N = d->n;
    int ok;

    if (d->D == -3)
    {
        fmpz_zero(j);
        return 1;
    }
    if (d->D == -4)
    {
        fmpz_set_ui(j, 1728);
        return 1;
    }

    {
        const ecpp_tower_struct * T;
        fmpz_t u;
        double t0 = ecpp_verbose ? ecpp_wall_time() : 0;

        T = ecpp_tower_cached(d->D, d->radicals);
        if (ecpp_verbose)
            ecpp_profile.tower += ecpp_wall_time() - t0;

        if (T == NULL)
            return 0;

        fmpz_init(u);
        t0 = ecpp_verbose ? ecpp_wall_time() : 0;
        ok = ecpp_tower_root(u, T, d->sqrtpd, N, state);
        if (ecpp_verbose)
            ecpp_profile.root += ecpp_wall_time() - t0;
        if (ok)
            ok = ecpp_invariant_to_j(j, u, &T->inv, d->D, N);
        fmpz_clear(u);
    }

    return ok;
}

/*
    The twists of j = 1728 (D = -4) and j = 0 (D = -3) by quartic and
    sextic residue symbols (Ireland and Rosen, A Classical Introduction to
    Modern Number Theory, chapter 18; the normalisations used below have
    also been checked exhaustively for all curves over F_p, p < 400):

    D = -4: write N = a^2 + b^2 with b even and pi = a + b i primary,
    i.e. pi = 1 mod 2 + 2i. Then y^2 = x^3 + A x has N + 1 - t points
    with t = 2 Re(conj(chi) pi), where chi = (-A / pi)_4 is the unit
    congruent to (-A)^((N-1)/4) mod pi.

    D = -3: write N = c^2 - c d + d^2 with pi = c + d w primary, i.e.
    pi = 2 mod 3 (w^2 + w + 1 = 0). Then y^2 = x^3 + B has N + 1 - t
    points with t = -Tr(conj(chi) pi), where chi = (4 B / pi)_6 is the
    unit congruent to (4 B)^((N-1)/6) mod pi.

    So the right twist for a given t is found with one or two
    exponentiations, instead of trying the 4 or 6 twists with a scalar
    multiplication each.
*/

/* c with c^e = zeta (zeta of order dividing ord, e = (N-1)/ord) */
static int
_root_of_unity_preimage(fmpz_t c, const fmpz_t zeta, ulong ord,
    const fmpz_t N, flint_rand_t state)
{
    fmpz_t e, r, z, zj;
    slong iter;
    ulong j;
    int found = 0;

    if (fmpz_is_one(zeta))
    {
        fmpz_one(c);
        return 1;
    }

    fmpz_init(e); fmpz_init(r); fmpz_init(z); fmpz_init(zj);
    fmpz_sub_ui(e, N, 1);
    fmpz_divexact_ui(e, e, ord);

    for (iter = 0; iter < 100 && !found; iter++)
    {
        fmpz_randm(r, state, N);
        if (fmpz_cmp_ui(r, 2) < 0)
            continue;
        fmpz_powm(z, r, e, N);
        fmpz_set(zj, z);
        fmpz_set(c, r);
        for (j = 1; j < ord && !found; j++)
        {
            if (fmpz_equal(zj, zeta))
                found = 1;
            else
            {
                fmpz_mul(zj, zj, z);
                fmpz_mod(zj, zj, N);
                fmpz_mul(c, c, r);
                fmpz_mod(c, c, N);
            }
        }
    }

    fmpz_clear(e); fmpz_clear(r); fmpz_clear(z); fmpz_clear(zj);
    return found;
}

/* A such that y^2 = x^3 + A x has N + 1 - t points */
static int
_twist_j1728(fmpz_t A, const fmpz_t N, const fmpz_t t, flint_rand_t state)
{
    fmpz_t a, b, al, zeta, u;
    int ok = 0;

    fmpz_init(a); fmpz_init(b); fmpz_init(al); fmpz_init(zeta); fmpz_init(u);

    if (!fmpz_is_even(t) || fmpz_mod_ui(u, N, 4) != 1)
        goto cleanup;

    /* N = al^2 + b^2 */
    fmpz_tdiv_q_2exp(al, t, 1);
    fmpz_mul(u, al, al);
    fmpz_sub(u, N, u);
    if (fmpz_sgn(u) <= 0)
        goto cleanup;
    fmpz_sqrtrem(b, a, u);
    if (!fmpz_is_zero(a))
        goto cleanup;
    if (fmpz_is_odd(al))
        fmpz_abs(a, al);
    else
    {
        fmpz_swap(a, b);
        fmpz_abs(b, al);
    }
    /* now a odd, b even, b > 0; make a + b i primary */
    if (fmpz_fdiv_ui(a, 4) != (fmpz_fdiv_ui(b, 4) == 0 ? 1 : 3))
        fmpz_neg(a, a);

    /* the image of i mod pi: -a / b */
    fmpz_mul_2exp(u, a, 1);
    if (fmpz_equal(t, u))
        fmpz_one(zeta);
    else if (fmpz_neg(u, u), fmpz_equal(t, u))
        fmpz_sub_ui(zeta, N, 1);
    else
    {
        if (!fmpz_invmod(zeta, b, N))
            goto cleanup;
        fmpz_mul(zeta, zeta, a);
        fmpz_neg(zeta, zeta);
        fmpz_mod(zeta, zeta, N);        /* the image of i */
        fmpz_mul_2exp(u, b, 1);
        if (fmpz_equal(t, u))
            ;
        else if (fmpz_neg(u, u), fmpz_equal(t, u))
            fmpz_sub(zeta, N, zeta);
        else
            goto cleanup;
    }

    /* -A = c with c^((N-1)/4) = zeta */
    if (!_root_of_unity_preimage(u, zeta, 4, N, state))
        goto cleanup;
    fmpz_sub(A, N, u);
    ok = 1;

cleanup:
    fmpz_clear(a); fmpz_clear(b); fmpz_clear(al); fmpz_clear(zeta); fmpz_clear(u);
    return ok;
}

/* (x0 + x1 w) (y0 + y1 w) with w^2 = -1 - w */
static void
_eis_mul(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    const fmpz_t y0, const fmpz_t y1)
{
    fmpz_t s0, s1;
    fmpz_init(s0); fmpz_init(s1);
    fmpz_mul(s0, x0, y0);
    fmpz_submul(s0, x1, y1);
    fmpz_mul(s1, x0, y1);
    fmpz_addmul(s1, x1, y0);
    fmpz_submul(s1, x1, y1);
    fmpz_swap(r0, s0);
    fmpz_swap(r1, s1);
    fmpz_clear(s0); fmpz_clear(s1);
}

/* B such that y^2 = x^3 + B has N + 1 - t points */
static int
_twist_j0(fmpz_t B, const fmpz_t N, const fmpz_t t, flint_rand_t state)
{
    fmpz_t c, d, v, u, g0, g1, x0, x1, zeta, gw;
    slong k;
    int ok = 0;

    fmpz_init(c); fmpz_init(d); fmpz_init(v); fmpz_init(u);
    fmpz_init(g0); fmpz_init(g1); fmpz_init(x0); fmpz_init(x1);
    fmpz_init(zeta); fmpz_init(gw);

    if (fmpz_fdiv_ui(N, 6) != 1)
        goto cleanup;

    /* 4 N = t^2 + 3 v^2 */
    fmpz_mul(u, t, t);
    fmpz_mul_2exp(v, N, 2);
    fmpz_sub(u, v, u);
    if (fmpz_sgn(u) <= 0 || !fmpz_divisible_si(u, 3))
        goto cleanup;
    fmpz_divexact_ui(u, u, 3);
    fmpz_sqrtrem(v, c, u);
    if (!fmpz_is_zero(c) || fmpz_is_odd(t) != fmpz_is_odd(v))
        goto cleanup;

    /* pi = c + d w with c = (t + v) / 2, d = v has norm N; find the
       primary associate (multiplying by the unit 1 + w) */
    fmpz_add(c, t, v);
    fmpz_tdiv_q_2exp(c, c, 1);
    fmpz_set(d, v);
    fmpz_one(g0);
    fmpz_one(g1);
    for (k = 0; k < 6; k++)
    {
        if (fmpz_fdiv_ui(c, 3) == 2 && fmpz_fdiv_ui(d, 3) == 0)
            break;
        _eis_mul(c, d, c, d, g0, g1);
    }
    if (k == 6 || fmpz_is_zero(d))
        goto cleanup;

    /* the image of w mod pi: -c / d; gw = image of 1 + w */
    if (!fmpz_invmod(gw, d, N))
        goto cleanup;
    fmpz_mul(gw, gw, c);
    fmpz_neg(gw, gw);
    fmpz_add_ui(gw, gw, 1);
    fmpz_mod(gw, gw, N);

    /* chi = (1 + w)^k; conj(chi) = (1 + w^2)^k = (-w)^k */
    fmpz_set(x0, c);
    fmpz_set(x1, d);
    fmpz_one(zeta);
    fmpz_zero(g0);
    fmpz_set_si(g1, -1);
    for (k = 0; k < 6; k++)
    {
        /* x = conj(chi) pi; trace -Tr(x) = -(2 x0 - x1) */
        fmpz_mul_2exp(u, x0, 1);
        fmpz_sub(u, x1, u);
        if (fmpz_equal(u, t))
            break;
        _eis_mul(x0, x1, x0, x1, g0, g1);
        fmpz_mul(zeta, zeta, gw);
        fmpz_mod(zeta, zeta, N);
    }
    if (k == 6)
        goto cleanup;

    /* 4 B = c with c^((N-1)/6) = zeta */
    if (!_root_of_unity_preimage(u, zeta, 6, N, state))
        goto cleanup;
    fmpz_set_ui(v, 4);
    if (!fmpz_invmod(v, v, N))
        goto cleanup;
    fmpz_mul(B, u, v);
    fmpz_mod(B, B, N);
    ok = 1;

cleanup:
    fmpz_clear(c); fmpz_clear(d); fmpz_clear(v); fmpz_clear(u);
    fmpz_clear(g0); fmpz_clear(g1); fmpz_clear(x0); fmpz_clear(x1);
    fmpz_clear(zeta); fmpz_clear(gw);
    return ok;
}

int
ecpp_up_step(ecpp_step_struct * st, const ecpp_down_struct * d, flint_rand_t state)
{
    const fmpz * N = d->n;
    fmpz_t j, A, B, k, x, w, t, a, b;
    ecpp_fp_ctx_t ctx;
    nn_ptr tmp, Px, Py, Pa, Qx, Qy;
    slong n, iter;
    int ok = 0, twist = 0, r, fixed = 0;

    fmpz_init(j); fmpz_init(A); fmpz_init(B); fmpz_init(k);
    fmpz_init(x); fmpz_init(w); fmpz_init(t); fmpz_init(a); fmpz_init(b);

    /* the down-run only produces steps with these properties; check them
       again, since the proof depends on them (q | m and q large enough;
       q < N so that the chain terminates) */
    if (fmpz_sgn(d->q) <= 0 || !fmpz_divisible(d->m, d->q) ||
        fmpz_cmp(d->q, N) >= 0 || !ecpp_q_large_enough(d->q, N))
    {
        if (ecpp_verbose)
            flint_printf("ecpp: invalid step from the down-run\n");
        goto cleanup;
    }

    if (!_cm_j_invariant(j, d, state))
    {
        if (ecpp_verbose)
            flint_printf("ecpp: no j-invariant for D = %wd\n", d->D);
        goto cleanup;
    }

    /* base curve y^2 = x^3 + A x + B with j-invariant j */
    if (d->D == -3)
    {
        fmpz_zero(A);
        fmpz_one(B);
    }
    else if (d->D == -4)
    {
        fmpz_one(A);
        fmpz_zero(B);
    }
    else
    {
        /* c = j / (1728 - j), A = 3c, B = 2c */
        fmpz_set_ui(t, 1728);
        fmpz_sub(t, t, j);
        fmpz_mod(t, t, N);
        if (!fmpz_invmod(t, t, N))
            goto cleanup;
        fmpz_mul(t, t, j);
        fmpz_mod(t, t, N);
        if (fmpz_is_zero(t))
            goto cleanup;
        fmpz_mul_ui(A, t, 3);
        fmpz_mod(A, A, N);
        fmpz_mul_ui(B, t, 2);
        fmpz_mod(B, B, N);
    }

    fmpz_divexact(k, d->m, d->q);

    /* the right twist for D = -3, -4 directly */
    if (d->D == -3 || d->D == -4)
    {
        fmpz_add_ui(t, N, 1);
        fmpz_sub(t, t, d->m);
        if (d->D == -4)
            fixed = _twist_j1728(A, N, t, state);
        else
            fixed = _twist_j0(B, N, t, state);
    }

    ecpp_fp_ctx_init(ctx, N);
    n = ctx->n;
    tmp = flint_malloc(5 * n * sizeof(ulong));
    Px = tmp; Py = tmp + n; Pa = tmp + 2 * n; Qx = tmp + 3 * n; Qy = tmp + 4 * n;

    for (iter = 0; iter < 1000 && !ok; iter++)
    {
        int jw;

        if ((d->D == -3 || d->D == -4) && !fixed)
        {
            /* random twist: random B (D = -3) or A (D = -4) */
            fmpz_randm(t, state, N);
            if (fmpz_is_zero(t))
                continue;
            if (d->D == -3)
                fmpz_set(B, t);
            else
                fmpz_set(A, t);
        }

        /* w = x^3 + A x + B; the point (x w, w^2) is on y^2 = X^3 + A w^2 X + B w^3 */
        fmpz_randm(x, state, N);
        fmpz_mul(w, x, x);
        fmpz_add(w, w, A);
        fmpz_mul(w, w, x);
        fmpz_add(w, w, B);
        fmpz_mod(w, w, N);
        if (fmpz_is_zero(w))
            continue;

        if (d->D != -3 && d->D != -4)
        {
            jw = fmpz_jacobi(w, N);
            if (twist != 0 && jw != twist)
                continue;
        }
        else
        {
            /* the scaling by w below changes the twist class of a
               nonresidue w */
            if (fixed && fmpz_jacobi(w, N) != 1)
                continue;
            jw = 0;
        }

        fmpz_mul(t, w, w);
        fmpz_mod(t, t, N);
        fmpz_mul(a, A, t);
        fmpz_mod(a, a, N);          /* a = A w^2 */
        fmpz_mul(t, t, w);
        fmpz_mul(b, B, t);
        fmpz_mod(b, b, N);          /* b = B w^3 */
        fmpz_mul(x, x, w);
        fmpz_mod(x, x, N);          /* point (x w, w^2) */
        fmpz_mul(w, w, w);
        fmpz_mod(w, w, N);

        ecpp_fp_set_fmpz(Px, x, ctx);
        ecpp_fp_set_fmpz(Py, w, ctx);
        ecpp_fp_set_fmpz(Pa, a, ctx);

        {
            double t0 = ecpp_verbose ? ecpp_wall_time() : 0;
            r = ecpp_check_point(Qx, Qy, Px, Py, Pa, k, d->q, ctx);
            if (ecpp_verbose)
                ecpp_profile.point += ecpp_wall_time() - t0;
        }

        if (r == 1)
        {
            fmpz_set(st->n, N);
            fmpz_set(st->a, a);
            fmpz_set(st->b, b);
            fmpz_set(st->m, d->m);
            fmpz_set(st->q, d->q);
            ecpp_point_set_affine(st->P, x, w);
            st->D = d->D;
            ok = 1;
        }
        else if (r == -1 && jw != 0 && twist == 0)
        {
            /* wrong twist */
            twist = -jw;
        }
        else if (r == -1 && fixed)
        {
            /* should not happen; fall back to random twists */
            if (ecpp_verbose)
                flint_printf("ecpp: unexpected twist for D = %wd\n", d->D);
            fixed = 0;
        }
    }

    flint_free(tmp);
    ecpp_fp_ctx_clear(ctx);

cleanup:
    fmpz_clear(j); fmpz_clear(A); fmpz_clear(B); fmpz_clear(k);
    fmpz_clear(x); fmpz_clear(w); fmpz_clear(t); fmpz_clear(a); fmpz_clear(b);
    return ok;
}
