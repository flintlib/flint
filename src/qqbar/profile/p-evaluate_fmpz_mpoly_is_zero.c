/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Whether an integer polynomial vanishes at algebraic numbers, by three
    routes:

      exactification  qqbar_evaluate_fmpz_mpoly without limits, then
                      qqbar_is_zero
      enclosure       qqbar_evaluate_fmpz_mpoly_is_zero_enclosure
      dispatch        qqbar_evaluate_fmpz_mpoly_is_zero

    Usage: p-evaluate_fmpz_mpoly_is_zero [-long] [LIMIT]

    LIMIT is the time in seconds (default 10) after which a route is given
    up. The cases where a route takes more than a second run only with
    -long, so that the default run stays short enough to be repeated while
    the dispatch is modified. The output is a table with one row per case: the degree bound D
    passed to the zero tests (0 leaves the choice of a proved bound to
    them), the answer, the time of each route, the route by which the
    dispatch decides (balls or exact) and the ratio of the dispatch to the
    faster of the two other routes that decide.

    Each cell is measured in a child process (POSIX fork): a qqbar
    operation cannot be interrupted, so a route that exceeds the limit is
    ended by the SIGALRM that kills its process, and every measurement
    starts from a fresh heap.
*/

#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#include <sys/wait.h>
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpz_mpoly.h"
#include "acb.h"
#include "qqbar.h"

#define PREC_MAX (WORD(1) << 20)

/* A call shorter than this is repeated until the calls add up to it, and
   the least time is kept. */
#define MIN_SECONDS 0.2

#define MAX_VARS 64

typedef struct
{
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    qqbar_ptr x;
    slong n;
    slong D;
}
instance_struct;

typedef instance_struct instance_t[1];

static void
instance_init(instance_t I, slong n, slong D)
{
    fmpz_mpoly_ctx_init(I->ctx, n, ORD_LEX);
    fmpz_mpoly_init(I->f, I->ctx);
    I->x = _qqbar_vec_init(n);
    I->n = n;
    I->D = D;
}

static void
instance_clear(instance_t I)
{
    _qqbar_vec_clear(I->x, I->n);
    fmpz_mpoly_clear(I->f, I->ctx);
    fmpz_mpoly_ctx_clear(I->ctx);
}

/* Sets the polynomial from an expression in the variables PREFIX1, ...,
   PREFIXn. */
static void
instance_set_str(instance_t I, const char * expression, const char * prefix)
{
    char names[MAX_VARS][8];
    const char * ptr[MAX_VARS];
    slong i;

    if (I->n > MAX_VARS)
        flint_throw(FLINT_ERROR, "more than %d variables\n", MAX_VARS);

    for (i = 0; i < I->n; i++)
    {
        snprintf(names[i], sizeof(names[i]), "%s%d", prefix, (int) (i + 1));
        ptr[i] = names[i];
    }

    if (fmpz_mpoly_set_str_pretty(I->f, expression, ptr, I->ctx) != 0)
        flint_throw(FLINT_ERROR, "cannot parse %s\n", expression);
}

/* sqrt 2 sqrt 3 - sqrt 6 = 0 */
static void
sqrt_product(instance_t I)
{
    instance_init(I, 3, 4);
    qqbar_sqrt_ui(I->x + 0, 2);
    qqbar_sqrt_ui(I->x + 1, 3);
    qqbar_sqrt_ui(I->x + 2, 6);
    instance_set_str(I, "x1*x2 - x3", "x");
}

/* sqrt 2 sqrt 12 - sqrt 3 sqrt 8 = 0 */
static void
sqrt_determinant(instance_t I)
{
    instance_init(I, 4, 4);
    qqbar_sqrt_ui(I->x + 0, 2);
    qqbar_sqrt_ui(I->x + 1, 3);
    qqbar_sqrt_ui(I->x + 2, 8);
    qqbar_sqrt_ui(I->x + 3, 12);
    instance_set_str(I, "x1*x4 - x2*x3", "x");
}

/* 3 - sqrt 2 - sqrt(11 - 6 sqrt 2) = 0 */
static void
nested_sqrt(instance_t I)
{
    instance_init(I, 2, 2);
    qqbar_sqrt_ui(I->x + 0, 2);
    qqbar_mul_si(I->x + 1, I->x + 0, -6);
    qqbar_add_ui(I->x + 1, I->x + 1, 11);
    qqbar_sqrt(I->x + 1, I->x + 1);
    instance_set_str(I, "3 - x1 - x2", "x");
}

/* A sum of square roots of integers, with signs, minus an integer: nonzero.
   The radicands end with 0; D is the degree of the field of the roots. */
static void
sqrt_sum(instance_t I, const char * expression, const ulong * radicands,
    slong D)
{
    slong n, k;

    for (n = 0; radicands[n] != 0; n++)
        ;

    instance_init(I, n, D);
    for (k = 0; k < n; k++)
        qqbar_sqrt_ui(I->x + k, radicands[k]);
    instance_set_str(I, expression, "x");
}

static const ulong radicands4[] = {10, 11, 5, 18, 0};
static const ulong radicands3[] = {3, 20, 23, 0};
static const ulong radicands6[] = {29, 1097, 3153, 226, 2324, 987, 0};

/* The roots of x^d - x - 1, which is irreducible with Galois group S_d. */
static void
trinomial_roots(qqbar_ptr roots, slong d)
{
    fmpz_poly_t P;

    fmpz_poly_init(P);
    fmpz_poly_set_coeff_si(P, d, 1);
    fmpz_poly_set_coeff_si(P, 1, -1);
    fmpz_poly_set_coeff_si(P, 0, -1);
    qqbar_roots_fmpz_poly(roots, P, 0);
    fmpz_poly_clear(P);
}

/* The positive root of x^d - x - 1. */
static void
trinomial_positive_root(qqbar_t res, slong d)
{
    qqbar_ptr roots;
    slong i;

    roots = _qqbar_vec_init(d);
    trinomial_roots(roots, d);
    for (i = 0; i < d; i++)
        if (qqbar_is_real(roots + i) && qqbar_sgn_re(roots + i) > 0)
            qqbar_set(res, roots + i);
    _qqbar_vec_clear(roots, d);
}

/* The Swinnerton-Dyer polynomial of the first n primes, expanded at x1 +
   ... + xn, plus the expression tail, in n + extra variables of which the
   first n are set to the square roots of these primes. */
static void
swinnerton_dyer_tail(instance_t I, slong n, slong extra, slong D,
    const char * tail)
{
    fmpz_poly_t S;
    char * expression, * sum, * c, * p;
    slong k, len;
    ulong prime;

    instance_init(I, n + extra, D);

    prime = 1;
    for (k = 0; k < n; k++)
    {
        prime = n_nextprime(prime, 1);
        qqbar_sqrt_ui(I->x + k, prime);
    }

    sum = flint_malloc(8 * n + 8);
    p = sum;
    for (k = 0; k < n; k++)
        p += sprintf(p, "%sx%d", k ? " + " : "", (int) (k + 1));

    fmpz_poly_init(S);
    fmpz_poly_swinnerton_dyer(S, n);

    len = 2 + strlen(tail);
    for (k = 0; k < fmpz_poly_length(S); k++)
        len += fmpz_sizeinbase(S->coeffs + k, 10) + strlen(sum) + 40;
    expression = flint_malloc(len);

    p = expression;
    p += sprintf(p, "0");
    for (k = 0; k < fmpz_poly_length(S); k++)
    {
        if (fmpz_is_zero(S->coeffs + k))
            continue;
        c = fmpz_get_str(NULL, 10, S->coeffs + k);
        p += sprintf(p, " + (%s)*(%s)^%d", c, sum, (int) k);
        flint_free(c);
    }
    sprintf(p, "%s", tail);

    instance_set_str(I, expression, "x");

    flint_free(expression);
    flint_free(sum);
    fmpz_poly_clear(S);
}

/* The Swinnerton-Dyer polynomial of the first n primes at the sum of
   their square roots: zero. */
static void
swinnerton_dyer(instance_t I, slong n)
{
    swinnerton_dyer_tail(I, n, 0, WORD(1) << n, "");
}

/* The same plus y^5 - y - 1 at the positive root y of it: zero. All the
   terms but three lie in the field of the square roots, and the entry y
   takes the evaluation out of it. */
static void
swinnerton_dyer_quintic(instance_t I, slong n)
{
    char tail[64];

    snprintf(tail, sizeof(tail), " + x%d^5 - x%d - 1", (int) (n + 1),
        (int) (n + 1));
    swinnerton_dyer_tail(I, n, 1, 5 * (WORD(1) << n), tail);
    trinomial_positive_root(I->x + n, 5);
}

/* The quadratic Gauss sum of the prime p = 1 mod 4: sum_j (j/p) 2 cos(2 pi
   j / p) - sqrt p = 0, j from 1 to (p-1)/2. The entries lie in the real
   subfield of the cyclotomic field, of degree (p-1)/2: D is that degree,
   or 0. */
static void
gauss_sum(instance_t I, ulong p, slong D)
{
    slong h = (p - 1) / 2, j;
    char * expression, * q;

    instance_init(I, h + 1, D);

    expression = flint_malloc(16 * h + 16);
    q = expression;
    q += sprintf(q, "-x%d", (int) (h + 1));
    for (j = 1; j <= h; j++)
    {
        qqbar_cos_pi(I->x + j - 1, 2 * j, p);
        q += sprintf(q, " %c 2*x%d", n_jacobi(j, p) > 0 ? '+' : '-', (int) j);
    }
    qqbar_sqrt_ui(I->x + h, p);

    instance_set_str(I, expression, "x");
    flint_free(expression);
}

/* 2^(n-1) prod_k sin(k pi / n)^2 - n = 0, k from 1 to n/2, the sine of
   pi/2 (n even) not being squared. D is the degree of the field of the
   sines, or 0. */
static void
sine_product(instance_t I, ulong n, slong D)
{
    slong h = n / 2, k;
    char * expression, * q;

    instance_init(I, h, D);

    expression = flint_malloc(16 * h + 64);
    q = expression;
    q += sprintf(q, "2^%d", (int) (n - 1));
    for (k = 1; k <= h; k++)
    {
        qqbar_sin_pi(I->x + k - 1, k, n);
        q += sprintf(q, "*x%d^%d", (int) k, 2 * (ulong) k == n ? 1 : 2);
    }
    sprintf(q, " - %d", (int) n);

    instance_set_str(I, expression, "x");
    flint_free(expression);
}

/* 2 cos(2 pi / 17) = T(2 sin(2 pi / 17)), T the polynomial of degree 14
   that writes 2 cos(14 t) in 2 sin(t), as 14 = -3 mod 17: zero. */
static void
heptadecagon(instance_t I)
{
    instance_init(I, 2, 16);
    qqbar_cos_pi(I->x + 0, 2, 17);
    qqbar_sin_pi(I->x + 1, 2, 17);
    qqbar_mul_ui(I->x + 1, I->x + 1, 2);
    instance_set_str(I, "2*x1 - x2^14 + 15*x2^12 - 90*x2^10 + 275*x2^8"
        " - 450*x2^6 + 378*x2^4 - 140*x2^2 + 15", "x");
}

/* Sets r[0] < r[1] to the two close real roots of x^d - 2 (a x - 1)^2, d
   even: they lie near 1/a, at a distance of order a^-(d/2+1). */
static void
mignotte_roots(qqbar_ptr r, slong d, const fmpz_t a)
{
    fmpz_poly_t P;
    fmpz_t c;
    qqbar_ptr roots;
    slong i, real;

    fmpz_poly_init(P);
    fmpz_init(c);
    fmpz_poly_set_coeff_si(P, d, 1);
    fmpz_mul(c, a, a);
    fmpz_mul_si(c, c, -2);
    fmpz_poly_set_coeff_fmpz(P, 2, c);
    fmpz_mul_ui(c, a, 4);
    fmpz_poly_set_coeff_fmpz(P, 1, c);
    fmpz_poly_set_coeff_si(P, 0, -2);

    roots = _qqbar_vec_init(d);
    qqbar_roots_fmpz_poly(roots, P, 0);

    /* the second and third of the four real roots, in increasing order */
    for (i = 0; i < 2; i++)
    {
        slong j, below;

        real = 0;
        for (j = 0; j < d; j++)
        {
            slong k;

            if (!qqbar_is_real(roots + j))
                continue;
            real++;
            below = 0;
            for (k = 0; k < d; k++)
                if (qqbar_is_real(roots + k) && qqbar_cmp_re(roots + k, roots + j) < 0)
                    below++;
            if (below == i + 1)
                qqbar_set(r + i, roots + j);
        }
        if (real != 4)
            flint_throw(FLINT_ERROR, "%wd real roots, not 4\n", real);
    }

    _qqbar_vec_clear(roots, d);
    fmpz_clear(c);
    fmpz_poly_clear(P);
}

/* The close roots r1 < r2 of x^d - 2 (101 x - 1)^2 and the nonzero value
   100 101^(d/2+1) (r2 - r1) - 99 sqrt 2. */
static void
mignotte(instance_t I, slong d)
{
    fmpz_t a;
    char expression[64];

    instance_init(I, 3, d * d / 2);

    fmpz_init_set_ui(a, 101);
    mignotte_roots(I->x, d, a);
    fmpz_clear(a);
    qqbar_sqrt_ui(I->x + 2, 2);

    snprintf(expression, sizeof(expression), "100*101^%d*(x2 - x1) - 99*x3",
        (int) (d / 2 + 1));
    instance_set_str(I, expression, "x");
}

/* r2^k - r1^k at the close roots r1 < r2 of x^d - 2 (2^e x - 1)^2: nonzero,
   and below the radius of the first balls when e is large. D bounds the
   degree of the field of two roots. */
static void
close_roots(instance_t I, slong d, slong e, slong k)
{
    fmpz_t a;
    char expression[64];

    instance_init(I, 2, d * (d - 1));

    fmpz_init(a);
    fmpz_one(a);
    fmpz_mul_2exp(a, a, e);
    mignotte_roots(I->x, d, a);
    fmpz_clear(a);

    snprintf(expression, sizeof(expression), "x2^%d - x1^%d", (int) k, (int) k);
    instance_set_str(I, expression, "x");
}

/* 10^20000 (sqrt 2 + sqrt 3 - sqrt(5 + 2 sqrt 6)) + 1 = 1: the value of a
   polynomial with a large coefficient. */
static void
large_coefficient(instance_t I)
{
    instance_init(I, 3, 4);
    qqbar_sqrt_ui(I->x + 0, 2);
    qqbar_sqrt_ui(I->x + 1, 3);
    qqbar_sqrt_ui(I->x + 2, 6);
    qqbar_mul_ui(I->x + 2, I->x + 2, 2);
    qqbar_add_ui(I->x + 2, I->x + 2, 5);
    qqbar_sqrt(I->x + 2, I->x + 2);
    instance_set_str(I, "10^20000*(x1 + x2 - x3) + 1", "x");
}

/* Symmetric functions of the d roots of x^d - x - 1, d >= 4, all zero:

     sum      x1 + ... + xd
     product  x1 ... xd - (-1)^(d+1)
     squares  x1^2 + ... + xd^2

   D is the degree d! of the splitting field. */
#define SYMMETRIC_SUM 0
#define SYMMETRIC_PRODUCT 1
#define SYMMETRIC_SQUARES 2

static void
symmetric(instance_t I, slong d, int which)
{
    char * expression, * q;
    slong k, D;

    D = 1;
    for (k = 2; k <= d; k++)
        D *= k;

    instance_init(I, d, D);
    trinomial_roots(I->x, d);

    expression = flint_malloc(16 * d + 16);
    q = expression;
    for (k = 1; k <= d; k++)
    {
        if (which == SYMMETRIC_PRODUCT)
            q += sprintf(q, "%sx%d", k > 1 ? "*" : "", (int) k);
        else
            q += sprintf(q, "%sx%d%s", k > 1 ? " + " : "", (int) k,
                which == SYMMETRIC_SQUARES ? "^2" : "");
    }
    if (which == SYMMETRIC_PRODUCT)
        sprintf(q, " %c 1", (d % 2) ? '-' : '+');

    instance_set_str(I, expression, "x");
    flint_free(expression);
}

/* y^k - z = 0, y the positive root of x^d - x - 1 and z = y^k: two entries
   of degree d in a field of degree d. */
static void
power_entry(instance_t I, slong d, ulong k)
{
    char expression[64];

    instance_init(I, 2, d);
    trinomial_positive_root(I->x + 0, d);
    qqbar_pow_ui(I->x + 1, I->x + 0, k);

    snprintf(expression, sizeof(expression), "x1^%d - x2", (int) k);
    instance_set_str(I, expression, "x");
}

/* y^d - y - 1 = 0 at the positive root y of this polynomial. */
static void
minimal_polynomial(instance_t I, slong d)
{
    char expression[64];

    instance_init(I, 1, d);
    trinomial_positive_root(I->x, d);

    snprintf(expression, sizeof(expression), "x1^%d - x1 - 1", (int) d);
    instance_set_str(I, expression, "x");
}

/* x^N (x^4 - 10 x^2 + 1) + c = c at x = sqrt 2 + sqrt 3: terms of about
   1.65 N bits that cancel. */
static void
high_power(instance_t I, slong N, slong c)
{
    char expression[128];
    qqbar_t t;

    instance_init(I, 1, 4);
    qqbar_init(t);
    qqbar_sqrt_ui(I->x, 2);
    qqbar_sqrt_ui(t, 3);
    qqbar_add(I->x, I->x, t);
    qqbar_clear(t);

    snprintf(expression, sizeof(expression), "x1^%d - 10*x1^%d + x1^%d + %d",
        (int) (N + 4), (int) (N + 2), (int) N, (int) c);
    instance_set_str(I, expression, "x");
}

/* sqrt(10^e + 1) - sqrt(10^e): nonzero, of relative size 10^-e / 2. */
static void
sqrt_gap(instance_t I, ulong e)
{
    fmpz_t N;
    qqbar_t t;

    instance_init(I, 2, 4);
    fmpz_init(N);
    qqbar_init(t);

    fmpz_ui_pow_ui(N, 10, e);
    qqbar_set_fmpz(t, N);
    qqbar_sqrt(I->x + 1, t);
    fmpz_add_ui(N, N, 1);
    qqbar_set_fmpz(t, N);
    qqbar_sqrt(I->x + 0, t);
    instance_set_str(I, "x1 - x2", "x");

    fmpz_clear(N);
    qqbar_clear(t);
}

/* z^3 z^5 - z^8 = 0 at three entries, z = exp(2 pi i / n). D is the degree
   of the cyclotomic field. */
static void
unity_product(instance_t I, ulong n)
{
    instance_init(I, 3, n_euler_phi(n));
    qqbar_root_of_unity(I->x + 0, 3, n);
    qqbar_root_of_unity(I->x + 1, 5, n);
    qqbar_root_of_unity(I->x + 2, 8, n);
    instance_set_str(I, "x1*x2 - x3", "x");
}

/* 1 + z + ... + z^(p-1) = 0, z = exp(2 pi i / p), p prime: with the
   powers of z as p - 1 entries (entries nonzero), or as a polynomial in
   the entry z. */
static void
unity_sum(instance_t I, ulong p, int entries)
{
    char * expression, * q;
    ulong k;

    instance_init(I, entries ? p - 1 : 1, p - 1);

    expression = flint_malloc(16 * p + 16);
    q = expression;
    q += sprintf(q, "1");
    for (k = 1; k < p; k++)
    {
        if (entries)
        {
            qqbar_root_of_unity(I->x + k - 1, k, p);
            q += sprintf(q, " + x%d", (int) k);
        }
        else
            q += sprintf(q, " + x1^%d", (int) k);
    }
    if (!entries)
        qqbar_root_of_unity(I->x, 1, p);

    instance_set_str(I, expression, "x");
    flint_free(expression);
}

/* Geometric predicates on roots z1, ..., zk of an integer polynomial, as
   polynomials in the roots and their conjugates c1, ..., ck:

     re           2 re(z1 - z2)
     orientation  2 i im((z2 - z1) conj(z3 - z1))
     incircle     2 i im(u conj(v)),  u = (z1 - z3)(z2 - z4),
                                      v = (z1 - z4)(z2 - z3)

   The variables are x1, ..., x2k: the roots, then the conjugates. */
static const char * predicate_re = "x1 + x3 - x2 - x4";
static const char * predicate_orientation =
    "(x2 - x1)*(x6 - x4) - (x5 - x4)*(x3 - x1)";
static const char * predicate_incircle =
    "(x1 - x3)*(x2 - x4)*(x5 - x8)*(x6 - x7)"
    " - (x5 - x7)*(x6 - x8)*(x1 - x4)*(x2 - x3)";

/* The predicate at the roots of the polynomial of degree d with the
   coefficients coeffs (from the constant one) whose indices are given,
   the roots being sorted by real part, then imaginary part, both rounded
   to 9 decimals. D is the degree of the splitting field. */
static void
predicate(instance_t I, const char * expression, slong arity,
    const slong * coeffs, slong d, slong D, const slong * indices)
{
    fmpz_poly_t P;
    qqbar_ptr roots;
    double * re, * im;
    acb_t z;
    slong i, j;

    instance_init(I, 2 * arity, D);

    fmpz_poly_init(P);
    for (i = 0; i <= d; i++)
        fmpz_poly_set_coeff_si(P, i, coeffs[i]);

    roots = _qqbar_vec_init(d);
    qqbar_roots_fmpz_poly(roots, P, 0);

    re = flint_malloc(d * sizeof(double));
    im = flint_malloc(d * sizeof(double));
    acb_init(z);
    for (i = 0; i < d; i++)
    {
        qqbar_get_acb(z, roots + i, 128);
        re[i] = round(1e9 * arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR));
        im[i] = round(1e9 * arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    }

    for (i = 1; i < d; i++)
    {
        for (j = i; j > 0 && (re[j - 1] > re[j]
                || (re[j - 1] == re[j] && im[j - 1] > im[j])); j--)
        {
            double t;
            t = re[j]; re[j] = re[j - 1]; re[j - 1] = t;
            t = im[j]; im[j] = im[j - 1]; im[j - 1] = t;
            qqbar_swap(roots + j, roots + j - 1);
        }
    }

    for (i = 0; i < arity; i++)
    {
        qqbar_set(I->x + i, roots + indices[i]);
        qqbar_conj(I->x + arity + i, roots + indices[i]);
    }

    instance_set_str(I, expression, "x");

    acb_clear(z);
    flint_free(re);
    flint_free(im);
    _qqbar_vec_clear(roots, d);
    fmpz_poly_clear(P);
}

/* x^5 - x - 1, with splitting field of degree 120 */
static const slong quintic[] = {-1, -1, 0, 0, 0, 1};
/* x^10 + 5 x^4 + 2, with splitting field of degree 3840 */
static const slong decic[] = {2, 0, 0, 0, 5, 0, 0, 0, 0, 0, 1};

static const slong i01[] = {0, 1}, i02[] = {0, 2}, i012[] = {0, 1, 2},
    i019[] = {0, 1, 9}, i0123[] = {0, 1, 2, 3}, i0124[] = {0, 1, 2, 4};

/* A case is slow when one of the routes takes more than a second on it
   (or exceeds the limit): it runs only with -long. */
typedef struct
{
    const char * name;
    int slow;
}
case_t;

static const case_t cases[] = {
    {"sqrt product", 0},
    {"sqrt determinant", 0},
    {"nested sqrt", 0},
    {"sqrt sum 4", 0},
    {"sqrt sum 3", 0},
    {"sqrt sum 6", 0},
    {"sqrt gap 1e60", 0},
    {"sqrt gap 1e6000", 0},
    {"Swinnerton-Dyer 2", 0},
    {"Swinnerton-Dyer 3", 0},
    {"Swinnerton-Dyer 4", 0},
    {"Swinnerton-Dyer 5", 1},
    {"Swinnerton-Dyer 3 + quintic", 0},
    {"Swinnerton-Dyer 4 + quintic", 0},
    {"Gauss sum 5", 0},
    {"Gauss sum 13", 0},
    {"Gauss sum 13", 0},
    {"Gauss sum 17", 0},
    {"Gauss sum 17", 0},
    {"Gauss sum 29", 0},
    {"Gauss sum 29", 0},
    {"sine product 7", 0},
    {"sine product 7", 0},
    {"sine product 12", 0},
    {"sine product 12", 0},
    {"sine product 30", 0},
    {"sine product 30", 0},
    {"sine product 66", 0},
    {"sine product 66", 1},
    {"sine product 70", 1},
    {"sine product 70", 1},
    {"heptadecagon", 0},
    {"unity product 101", 0},
    {"unity product 1009", 1},
    {"unity sum 31, entries", 0},
    {"unity sum 101", 1},
    {"power entry 30, k = 2", 0},
    {"power entry 30, k = 20", 0},
    {"minimal polynomial 30", 0},
    {"minimal polynomial 100", 0},
    {"high power 1000", 0},
    {"high power 3000 + 1", 0},
    {"high power 10000 + 1", 0},
    {"symmetric sum 6", 0},
    {"symmetric sum 7", 0},
    {"symmetric sum 8", 0},
    {"symmetric product 7", 0},
    {"symmetric squares 7", 0},
    {"Mignotte 20", 1},
    {"close roots 6, e = 100", 0},
    {"close roots 8, e = 200", 0},
    {"close roots 8, k = 16", 0},
    {"close roots 12, k = 8", 0},
    {"large coefficient", 0},
    {"quintic re 0-1", 0},
    {"quintic re 0-2", 0},
    {"quintic orientation 0-1-2", 1},
    {"quintic incircle 0-1-2-3", 1},
    {"decic orientation 0-1-9", 0},
    {"decic incircle 0-1-2-3", 1},
    {"decic incircle 0-1-2-4", 1},
};

#define NUM_CASES ((slong) (sizeof(cases) / sizeof(cases[0])))

/* In the order of cases. */
static void
case_init(instance_t I, slong c)
{
    switch (c)
    {
        case 0: sqrt_product(I); break;
        case 1: sqrt_determinant(I); break;
        case 2: nested_sqrt(I); break;
        case 3: sqrt_sum(I, "x1 + x2 - x3 - x4", radicands4, 8); break;
        case 4: sqrt_sum(I, "x1 + x2 + x3 - 11", radicands3, 8); break;
        case 5: sqrt_sum(I, "x1 + x2 + x3 - x4 - x5 - x6", radicands6, 64); break;
        case 6: sqrt_gap(I, 60); break;
        case 7: sqrt_gap(I, 6000); break;
        case 8: swinnerton_dyer(I, 2); break;
        case 9: swinnerton_dyer(I, 3); break;
        case 10: swinnerton_dyer(I, 4); break;
        case 11: swinnerton_dyer(I, 5); break;
        case 12: swinnerton_dyer_quintic(I, 3); break;
        case 13: swinnerton_dyer_quintic(I, 4); break;
        case 14: gauss_sum(I, 5, 2); break;
        case 15: gauss_sum(I, 13, 6); break;
        case 16: gauss_sum(I, 13, 0); break;
        case 17: gauss_sum(I, 17, 8); break;
        case 18: gauss_sum(I, 17, 0); break;
        case 19: gauss_sum(I, 29, 14); break;
        case 20: gauss_sum(I, 29, 0); break;
        case 21: sine_product(I, 7, 6); break;
        case 22: sine_product(I, 7, 0); break;
        case 23: sine_product(I, 12, 4); break;
        case 24: sine_product(I, 12, 0); break;
        case 25: sine_product(I, 30, 8); break;
        case 26: sine_product(I, 30, 0); break;
        case 27: sine_product(I, 66, 20); break;
        case 28: sine_product(I, 66, 0); break;
        case 29: sine_product(I, 70, 48); break;
        case 30: sine_product(I, 70, 0); break;
        case 31: heptadecagon(I); break;
        case 32: unity_product(I, 101); break;
        case 33: unity_product(I, 1009); break;
        case 34: unity_sum(I, 31, 1); break;
        case 35: unity_sum(I, 101, 0); break;
        case 36: power_entry(I, 30, 2); break;
        case 37: power_entry(I, 30, 20); break;
        case 38: minimal_polynomial(I, 30); break;
        case 39: minimal_polynomial(I, 100); break;
        case 40: high_power(I, 1000, 0); break;
        case 41: high_power(I, 3000, 1); break;
        case 42: high_power(I, 10000, 1); break;
        case 43: symmetric(I, 6, SYMMETRIC_SUM); break;
        case 44: symmetric(I, 7, SYMMETRIC_SUM); break;
        case 45: symmetric(I, 8, SYMMETRIC_SUM); break;
        case 46: symmetric(I, 7, SYMMETRIC_PRODUCT); break;
        case 47: symmetric(I, 7, SYMMETRIC_SQUARES); break;
        case 48: mignotte(I, 20); break;
        case 49: close_roots(I, 6, 100, 1); break;
        case 50: close_roots(I, 8, 200, 1); break;
        case 51: close_roots(I, 8, 60, 16); break;
        case 52: close_roots(I, 12, 40, 8); break;
        case 53: large_coefficient(I); break;
        case 54: predicate(I, predicate_re, 2, quintic, 5, 120, i01); break;
        case 55: predicate(I, predicate_re, 2, quintic, 5, 120, i02); break;
        case 56: predicate(I, predicate_orientation, 3, quintic, 5, 120, i012); break;
        case 57: predicate(I, predicate_incircle, 4, quintic, 5, 120, i0123); break;
        case 58: predicate(I, predicate_orientation, 3, decic, 10, 3840, i019); break;
        case 59: predicate(I, predicate_incircle, 4, decic, 10, 3840, i0123); break;
        default: predicate(I, predicate_incircle, 4, decic, 10, 3840, i0124); break;
    }
}

#define ROUTE_EXACTIFICATION 0
#define ROUTE_ENCLOSURE 1
#define ROUTE_DISPATCH 2

/* Sets *exact to whether the answer comes from exactification. */
static truth_t
route_call(int * exact, int route, const instance_t I)
{
    *exact = (route == ROUTE_EXACTIFICATION);

    if (route == ROUTE_EXACTIFICATION)
    {
        qqbar_t y;
        truth_t r;

        qqbar_init(y);
        if (!qqbar_evaluate_fmpz_mpoly(y, I->f, I->x, -1, -1, I->ctx))
            flint_throw(FLINT_ERROR, "qqbar_evaluate_fmpz_mpoly failed\n");
        r = qqbar_is_zero(y) ? T_TRUE : T_FALSE;
        qqbar_clear(y);
        return r;
    }
    else if (route == ROUTE_ENCLOSURE)
        return qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(I->f, I->x, I->D,
            PREC_MAX, I->ctx);
    else
    {
        /* as qqbar_evaluate_fmpz_mpoly_is_zero, which hides the route */
        qqbar_t y;
        truth_t r;

        qqbar_init(y);
        r = _qqbar_evaluate_fmpz_mpoly_dispatch(exact, y, NULL, I->f, I->x, 0,
            I->D, PREC_MAX, I->ctx);
        if (*exact)
            r = qqbar_is_zero(y) ? T_TRUE : T_FALSE;
        qqbar_clear(y);
        return r;
    }
}

static double
now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

typedef struct
{
    double seconds;
    slong D;
    int answer;
    int exact;
}
cell_t;

/* Measures one route on one case in a child process. Returns 1 with the
   cell set, or 0 when the first call exceeds limit seconds. */
static int
measure(cell_t * cell, slong c, int route, unsigned int limit)
{
    int fd[2], status;
    pid_t pid;
    ssize_t got;

    if (pipe(fd) != 0)
        flint_throw(FLINT_ERROR, "pipe failed\n");

    fflush(stdout);
    pid = fork();
    if (pid < 0)
        flint_throw(FLINT_ERROR, "fork failed\n");

    if (pid == 0)
    {
        instance_t I;
        cell_t res;
        double t, total, best;
        int exact;

        close(fd[0]);
        case_init(I, c);
        res.D = I->D;

        signal(SIGALRM, SIG_DFL);
        alarm(limit);
        t = now();
        res.answer = route_call(&res.exact, route, I);
        best = now() - t;
        alarm(0);

        for (total = best; total < MIN_SECONDS; total += t)
        {
            t = now();
            if ((int) route_call(&exact, route, I) != res.answer)
                flint_throw(FLINT_ERROR, "the answer changed\n");
            t = now() - t;
            best = FLINT_MIN(best, t);
        }
        res.seconds = best;

        if (write(fd[1], &res, sizeof(res)) != sizeof(res))
            _exit(1);
        instance_clear(I);
        _exit(0);
    }

    close(fd[1]);
    got = read(fd[0], cell, sizeof(*cell));
    close(fd[0]);
    waitpid(pid, &status, 0);

    if (WIFSIGNALED(status) && WTERMSIG(status) == SIGALRM)
        return 0;
    if (got != sizeof(*cell) || !WIFEXITED(status) || WEXITSTATUS(status) != 0)
        flint_throw(FLINT_ERROR, "%s: the measure of route %d failed\n",
            cases[c].name, route);
    return 1;
}

static void
format_seconds(char * s, size_t size, double t)
{
    if (t < 1e-3)
        snprintf(s, size, "%.1f us", 1e6 * t);
    else if (t < 1)
        snprintf(s, size, "%.2f ms", 1e3 * t);
    else
        snprintf(s, size, "%.2f s", t);
}

static const char *
answer_name(int answer)
{
    return answer == T_TRUE ? "zero" : (answer == T_FALSE ? "nonzero" : "unknown");
}

int
main(int argc, char * argv[])
{
    unsigned int limit = 10;
    int slow = 0, i;
    slong c;

    for (i = 1; i < argc; i++)
    {
        if (!strcmp(argv[i], "-long"))
            slow = 1;
        else if (atoi(argv[i]) >= 1)
            limit = atoi(argv[i]);
        else
        {
            flint_printf("usage: %s [-long] [LIMIT]\n", argv[0]);
            return 1;
        }
    }

    flint_printf("| %-27s | %5s | %-7s | %10s | %10s | %10s | %-5s | %6s |\n",
        "case", "D", "value", "exact", "enclosure", "dispatch", "by", "ratio");
    flint_printf("|-----------------------------|-------|---------|------------|"
        "------------|------------|-------|--------|\n");

    for (c = 0; c < NUM_CASES; c++)
    {
        cell_t cell[3];
        int done[3], route;
        char text[3][32], ratio[32];
        double best;

        if (cases[c].slow && !slow)
            continue;

        for (route = 0; route < 3; route++)
        {
            done[route] = measure(&cell[route], c, route, limit);
            if (done[route])
                format_seconds(text[route], sizeof(text[route]),
                    cell[route].seconds);
            else
                snprintf(text[route], sizeof(text[route]), "> %u s", limit);
        }

        if (!done[ROUTE_DISPATCH])
            flint_throw(FLINT_ERROR, "%s: the dispatch exceeds the limit\n",
                cases[c].name);

        /* the faster of the two other routes, among those that decide */
        best = -1;
        for (route = 0; route < 2; route++)
        {
            if (!done[route] || cell[route].answer == T_UNKNOWN)
                continue;
            if (cell[ROUTE_DISPATCH].answer != T_UNKNOWN
                    && cell[route].answer != cell[ROUTE_DISPATCH].answer)
                flint_throw(FLINT_ERROR, "%s: the routes disagree\n",
                    cases[c].name);
            if (best < 0 || cell[route].seconds < best)
                best = cell[route].seconds;
        }

        if (best < 0)
            snprintf(ratio, sizeof(ratio), "-");
        else
            snprintf(ratio, sizeof(ratio), "%.2f",
                cell[ROUTE_DISPATCH].seconds / best);

        flint_printf("| %-27s | %5wd | %-7s | %10s | %10s | %10s | %-5s | %6s |\n",
            cases[c].name, cell[ROUTE_DISPATCH].D,
            answer_name(cell[ROUTE_DISPATCH].answer), text[0], text[1],
            text[2], cell[ROUTE_DISPATCH].exact ? "exact" : "balls", ratio);
        fflush(stdout);
    }

    return 0;
}
