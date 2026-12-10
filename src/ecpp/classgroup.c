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
#include "ecpp/impl.h"

/*
    Class group of a negative fundamental discriminant D as the set of
    reduced forms (a, b, c), |b| <= a <= c, b >= 0 if |b| = a or a = c,
    with composition of forms. Coefficients fit comfortably in an slong
    for the discriminants used here (|D| < 2^40).
*/

void
ecpp_qf_reduce(ecpp_qf_struct * f)
{
    slong a = f->a, b = f->b, c = f->c, D = b * b - 4 * a * c, q, t;

    while (1)
    {
        /* normalize: -a < b <= a */
        if (b <= -a || b > a)
        {
            q = (a - b) / (2 * a);
            if ((a - b) % (2 * a) < 0)
                q--;
            /* q = floor((a - b) / (2a)) */
            b += 2 * a * q;
            c = (b * b - D) / (4 * a);
        }

        if (a > c)
        {
            t = a;
            a = c;
            c = t;
            b = -b;
            continue;
        }

        if ((a == c || b == -a) && b < 0)
            b = -b;
        break;
    }

    f->a = a;
    f->b = b;
    f->c = c;
}

slong
ecpp_xgcd_si(slong * u, slong * v, slong x, slong y)
{
    ulong A, B, g;
    if (x >= y)
    {
        g = n_xgcd(&A, &B, x, y);       /* A x - B y = g */
        *u = A; *v = -(slong) B;
    }
    else
    {
        g = n_xgcd(&A, &B, y, x);       /* A y - B x = g */
        *u = -(slong) B; *v = A;
    }
    return g;
}

static slong
_mods(slong x, slong m)
{
    x %= m;
    if (x < 0)
        x += m;
    return x;
}

/* Composition of primitive forms of the same discriminant (Cohen 5.4.7) */
static void
_qf_compose(ecpp_qf_struct * r, const ecpp_qf_struct * f1, const ecpp_qf_struct * f2, slong D)
{
    slong a1, b1, c2, a2, b2, s, n, y1, d, u, v, y2, x2, d1, v1, v2, rr, a3, b3;

    if (f1->a > f2->a)
    {
        const ecpp_qf_struct * t = f1;
        f1 = f2;
        f2 = t;
    }

    a1 = f1->a; b1 = f1->b;
    a2 = f2->a; b2 = f2->b; c2 = f2->c;

    s = (b1 + b2) / 2;
    n = b2 - s;

    if (a2 % a1 == 0)
    {
        y1 = 0;
        d = a1;
    }
    else
    {
        d = ecpp_xgcd_si(&u, &v, a2, a1);
        y1 = u;
    }

    if (s % d == 0)
    {
        y2 = -1;
        x2 = 0;
        d1 = d;
    }
    else
    {
        d1 = ecpp_xgcd_si(&u, &v, _mods(s, d), d);
        /* u (s mod d) + v d = d1  =>  u s + v' d = d1 */
        x2 = u;
        y2 = -(v - u * ((s - _mods(s, d)) / d));
    }

    v1 = a1 / d1;
    v2 = a2 / d1;
    rr = _mods(_mods(_mods(y1, v1) * _mods(y2, v1), v1) * _mods(n, v1)
                - _mods(x2, v1) * _mods(c2, v1), v1);
    b3 = b2 + 2 * v2 * rr;
    a3 = v1 * v2;

    r->a = a3;
    r->b = b3;
    r->c = (b3 * b3 - D) / (4 * a3);
    ecpp_qf_reduce(r);
}

static ulong
_hash(slong a, slong b)
{
#if FLINT_BITS == 64
    return (ulong) a * UWORD(0x9E3779B97F4A7C15) + (ulong) (b + 0x12345) * UWORD(0xC2B2AE3D27D4EB4F);
#else
    return (ulong) a * UWORD(0x9E3779B9) + (ulong) (b + 0x12345) * UWORD(0xC2B2AE3D);
#endif
}

void
ecpp_clgrp_init(ecpp_clgrp_t G, slong D)
{
    slong a, b, c, ac, h = 0, alloc = 16, i, d = -D;

    G->D = D;
    G->forms = flint_malloc(alloc * sizeof(ecpp_qf_struct));

    for (b = d & 1; 3 * b * b <= d; b += 2)
    {
        ac = (b * b + d) / 4;
        for (a = FLINT_MAX(b, 1); a * a <= ac; a++)
        {
            if (ac % a != 0)
                continue;
            c = ac / a;
            if (n_gcd(n_gcd(a, b), c) != 1)
                continue;

            if (h + 2 > alloc)
            {
                alloc *= 2;
                G->forms = flint_realloc(G->forms, alloc * sizeof(ecpp_qf_struct));
            }

            G->forms[h].a = a;
            G->forms[h].b = b;
            G->forms[h].c = c;
            h++;

            if (b != 0 && a != b && a != c)
            {
                G->forms[h].a = a;
                G->forms[h].b = -b;
                G->forms[h].c = c;
                h++;
            }
        }
    }

    G->h = h;

    G->table_size = 1;
    while (G->table_size < 2 * h)
        G->table_size *= 2;
    G->table = flint_malloc(G->table_size * sizeof(slong));
    for (i = 0; i < G->table_size; i++)
        G->table[i] = -1;

    for (i = 0; i < h; i++)
    {
        ulong k = _hash(G->forms[i].a, G->forms[i].b) & (G->table_size - 1);
        while (G->table[k] != -1)
            k = (k + 1) & (G->table_size - 1);
        G->table[k] = i;
    }
}

void
ecpp_clgrp_clear(ecpp_clgrp_t G)
{
    flint_free(G->forms);
    flint_free(G->table);
}

slong
ecpp_clgrp_index(const ecpp_clgrp_t G, slong a, slong b)
{
    ulong k = _hash(a, b) & (G->table_size - 1);

    while (G->table[k] != -1)
    {
        slong i = G->table[k];
        if (G->forms[i].a == a && G->forms[i].b == b)
            return i;
        k = (k + 1) & (G->table_size - 1);
    }

    return -1;
}

slong
ecpp_clgrp_mul(const ecpp_clgrp_t G, slong i, slong j)
{
    ecpp_qf_struct r;
    slong k;

    _qf_compose(&r, G->forms + i, G->forms + j, G->D);
    k = ecpp_clgrp_index(G, r.a, r.b);
    if (k < 0)
        flint_throw(FLINT_ERROR, "ecpp_clgrp_mul: form not found\n");
    return k;
}

slong
ecpp_clgrp_inv(const ecpp_clgrp_t G, slong i)
{
    ecpp_qf_struct r = G->forms[i];
    r.b = -r.b;
    ecpp_qf_reduce(&r);
    return ecpp_clgrp_index(G, r.a, r.b);
}

/* value of the genus character for the prime discriminant pd on the form */
int
ecpp_qf_genus_char(const ecpp_qf_struct * f, slong pd)
{
    slong p = (pd == -4 || pd == 8 || pd == -8) ? 2 : FLINT_ABS(pd);
    slong m;

    if (f->a % p != 0)
        m = f->a;
    else if (f->c % p != 0)
        m = f->c;
    else
        m = f->a + f->b + f->c;

    if (p == 2)
    {
        slong r = m & 7;
        if (pd == -4)
            return (r % 4 == 1) ? 1 : -1;
        if (pd == 8)
            return (r == 1 || r == 7) ? 1 : -1;
        return (r == 1 || r == 3) ? 1 : -1;
    }
    else
    {
        return n_jacobi(_mods(m, p), p);
    }
}
