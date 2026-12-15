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

    Usage: p-evaluate_fmpz_mpoly_is_zero [LIMIT]

    LIMIT is the time in seconds (default 10) after which a route is given
    up. The output is a table with one row per case: the degree bound D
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

#define MAX_VARS 16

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

/* The Swinnerton-Dyer polynomial of the first n primes, expanded at x1 +
   ... + xn, at the square roots of these primes: zero. */
static void
swinnerton_dyer(instance_t I, slong n)
{
    fmpz_poly_t S;
    char * expression, * sum, * c, * p;
    slong k, len;
    ulong prime;

    instance_init(I, n, WORD(1) << n);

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

    len = 1;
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

    instance_set_str(I, expression, "x");

    flint_free(expression);
    flint_free(sum);
    fmpz_poly_clear(S);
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

/* The two close real roots r1 < r2 of x^d - 2 (101 x - 1)^2, d even, and
   the nonzero value 100 101^(d/2+1) (r2 - r1) - 99 sqrt 2. */
static void
mignotte(instance_t I, slong d)
{
    fmpz_poly_t P;
    qqbar_ptr roots;
    char expression[64];
    slong i, real;

    instance_init(I, 3, d * d / 2);

    fmpz_poly_init(P);
    fmpz_poly_set_coeff_si(P, d, 1);
    fmpz_poly_set_coeff_si(P, 2, -20402);
    fmpz_poly_set_coeff_si(P, 1, 404);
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
                qqbar_set(I->x + i, roots + j);
        }
        if (real != 4)
            flint_throw(FLINT_ERROR, "%wd real roots, not 4\n", real);
    }
    qqbar_sqrt_ui(I->x + 2, 2);

    snprintf(expression, sizeof(expression), "100*101^%d*(x2 - x1) - 99*x3",
        (int) (d / 2 + 1));
    instance_set_str(I, expression, "x");

    _qqbar_vec_clear(roots, d);
    fmpz_poly_clear(P);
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

static const char * case_names[] = {
    "sqrt product",
    "sqrt determinant",
    "nested sqrt",
    "sqrt sum 4",
    "sqrt sum 3",
    "sqrt sum 6",
    "Swinnerton-Dyer 2",
    "Swinnerton-Dyer 3",
    "Swinnerton-Dyer 4",
    "Swinnerton-Dyer 5",
    "Gauss sum 5",
    "Gauss sum 13",
    "Gauss sum 13",
    "Gauss sum 17",
    "Gauss sum 17",
    "Gauss sum 29",
    "Gauss sum 29",
    "sine product 7",
    "sine product 7",
    "sine product 12",
    "sine product 12",
    "sine product 30",
    "sine product 30",
    "heptadecagon",
    "Mignotte 20",
    "large coefficient",
    "quintic re 0-1",
    "quintic re 0-2",
    "quintic orientation 0-1-2",
    "quintic incircle 0-1-2-3",
    "decic orientation 0-1-9",
    "decic incircle 0-1-2-3",
    "decic incircle 0-1-2-4",
};

#define NUM_CASES ((slong) (sizeof(case_names) / sizeof(case_names[0])))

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
        case 6: swinnerton_dyer(I, 2); break;
        case 7: swinnerton_dyer(I, 3); break;
        case 8: swinnerton_dyer(I, 4); break;
        case 9: swinnerton_dyer(I, 5); break;
        case 10: gauss_sum(I, 5, 2); break;
        case 11: gauss_sum(I, 13, 6); break;
        case 12: gauss_sum(I, 13, 0); break;
        case 13: gauss_sum(I, 17, 8); break;
        case 14: gauss_sum(I, 17, 0); break;
        case 15: gauss_sum(I, 29, 14); break;
        case 16: gauss_sum(I, 29, 0); break;
        case 17: sine_product(I, 7, 6); break;
        case 18: sine_product(I, 7, 0); break;
        case 19: sine_product(I, 12, 4); break;
        case 20: sine_product(I, 12, 0); break;
        case 21: sine_product(I, 30, 8); break;
        case 22: sine_product(I, 30, 0); break;
        case 23: heptadecagon(I); break;
        case 24: mignotte(I, 20); break;
        case 25: large_coefficient(I); break;
        case 26: predicate(I, predicate_re, 2, quintic, 5, 120, i01); break;
        case 27: predicate(I, predicate_re, 2, quintic, 5, 120, i02); break;
        case 28: predicate(I, predicate_orientation, 3, quintic, 5, 120, i012); break;
        case 29: predicate(I, predicate_incircle, 4, quintic, 5, 120, i0123); break;
        case 30: predicate(I, predicate_orientation, 3, decic, 10, 3840, i019); break;
        case 31: predicate(I, predicate_incircle, 4, decic, 10, 3840, i0123); break;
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
            case_names[c], route);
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
    slong c;

    if (argc > 1)
        limit = atoi(argv[1]);
    if (limit < 1)
    {
        flint_printf("usage: %s [LIMIT]\n", argv[0]);
        return 1;
    }

    flint_printf("| %-25s | %4s | %-7s | %10s | %10s | %10s | %-5s | %6s |\n",
        "case", "D", "value", "exact", "enclosure", "dispatch", "by", "ratio");
    flint_printf("|---------------------------|------|---------|------------|"
        "------------|------------|-------|--------|\n");

    for (c = 0; c < NUM_CASES; c++)
    {
        cell_t cell[3];
        int done[3], route;
        char text[3][32], ratio[32];
        double best;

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
                case_names[c]);

        /* the faster of the two other routes, among those that decide */
        best = -1;
        for (route = 0; route < 2; route++)
        {
            if (!done[route] || cell[route].answer == T_UNKNOWN)
                continue;
            if (cell[ROUTE_DISPATCH].answer != T_UNKNOWN
                    && cell[route].answer != cell[ROUTE_DISPATCH].answer)
                flint_throw(FLINT_ERROR, "%s: the routes disagree\n",
                    case_names[c]);
            if (best < 0 || cell[route].seconds < best)
                best = cell[route].seconds;
        }

        if (best < 0)
            snprintf(ratio, sizeof(ratio), "-");
        else
            snprintf(ratio, sizeof(ratio), "%.2f",
                cell[ROUTE_DISPATCH].seconds / best);

        flint_printf("| %-25s | %4wd | %-7s | %10s | %10s | %10s | %-5s | %6s |\n",
            case_names[c], cell[ROUTE_DISPATCH].D,
            answer_name(cell[ROUTE_DISPATCH].answer), text[0], text[1],
            text[2], cell[ROUTE_DISPATCH].exact ? "exact" : "balls", ratio);
        fflush(stdout);
    }

    return 0;
}
