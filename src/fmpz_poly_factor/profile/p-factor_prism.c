/*
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Benchmark problems from the Prism comparison of Ye and Zhang,
    "Factoring integer polynomials by random projections" (2026),
    https://hexagonmath.org/2612.07225v1.

    The generators reproduce those of the Prism benchmark client (same
    pseudorandom source and parameters), so that the inputs of a setting
    are the polynomials of the paper: input j of a setting is generated
    from the seed start + j.

    Usage:

        p-factor_prism [-n N] [setting ...]

    runs N inputs (default 4) of each of the ten settings of Table 3 in
    the paper, or of the named settings, and prints the median and mean
    times. With

        p-factor_prism -g family d b seed

    the generated polynomial is printed instead (coefficients in
    increasing order, as by fmpz_poly_print).
*/

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "ulong_extras.h"
#include "nmod_poly.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"
#include "profiler.h"

/* pseudorandom source of the Prism generators (splitmix64) */

static uint64_t
mix(uint64_t v)
{
    v += UINT64_C(0x9e3779b97f4a7c15);
    v = (v ^ (v >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    v = (v ^ (v >> 27)) * UINT64_C(0x94d049bb133111eb);
    return v ^ (v >> 31);
}

typedef struct
{
    uint64_t seed;
}
source_t;

static uint64_t
src_word(source_t * src)
{
    return mix(src->seed++);
}

/* uniform in [0, x) */
static uint64_t
src_below(source_t * src, uint64_t x)
{
    uint64_t cutoff = (0 - x) % x, z;

    do {
        z = src_word(src);
    } while (z < cutoff);

    return z % x;
}

static void
fmpz_set_u64(fmpz_t x, uint64_t w)
{
    fmpz_set_ui(x, (ulong) (w >> 32));
    fmpz_mul_2exp(x, x, 32);
    fmpz_add_ui(x, x, (ulong) (w & UINT64_C(0xffffffff)));
}

/* random integer of at most bits bits with a random sign */
static void
src_integer(fmpz_t out, source_t * src, slong bits)
{
    slong k, i;
    uint64_t * w;
    fmpz_t t;

    if (bits == 0)
    {
        fmpz_zero(out);
        return;
    }

    k = (bits + 63) / 64;
    w = flint_malloc(k * sizeof(uint64_t));
    for (i = 0; i < k; i++)
        w[i] = src_word(src);
    if (bits % 64)
        w[k - 1] &= (UINT64_C(1) << (bits % 64)) - 1;

    fmpz_init(t);
    fmpz_zero(out);
    for (i = k - 1; i >= 0; i--)
    {
        fmpz_mul_2exp(out, out, 64);
        fmpz_set_u64(t, w[i]);
        fmpz_add(out, out, t);
    }
    fmpz_clear(t);
    flint_free(w);

    if (src_word(src) & 1)
        fmpz_neg(out, out);
}

/* random integer with exactly bits bits, positive */
static void
src_top_integer(fmpz_t out, source_t * src, slong bits)
{
    src_integer(out, src, bits - 1);
    fmpz_abs(out, out);
    fmpz_setbit(out, bits - 1);
}

/* monic of degree n with b-bit coefficients (Eisenstein at 2 if eis) */
static void
gen_dense(fmpz_poly_t x, source_t * src, slong n, slong b, int eis)
{
    slong i;
    fmpz_t a;

    fmpz_init(a);
    fmpz_poly_zero(x);
    for (i = 0; i < n; i++)
    {
        src_integer(a, src, eis ? b - 1 : b);
        if (eis)
        {
            if (i == 0 && fmpz_is_even(a))
                fmpz_add_ui(a, a, 1);
            fmpz_mul_2exp(a, a, 1);
        }
        fmpz_poly_set_coeff_fmpz(x, i, a);
    }
    fmpz_poly_set_coeff_ui(x, n, 1);
    fmpz_clear(a);
}

/* the minimal polynomial of a sum of square roots of distinct random
   primes (Swinnerton-Dyer type), translated */
static void
gen_sd(fmpz_poly_t f, source_t * src, slong n, slong b)
{
    ulong primes[64], p = 1;
    slong step, j;
    fmpz_poly_t a, c, t;
    fmpz_t shift;

    for (j = 0; j < 64; j++)
        primes[j] = p = n_nextprime(p, 0);

    fmpz_poly_init(a);
    fmpz_poly_init(c);
    fmpz_poly_init(t);
    fmpz_init(shift);

    fmpz_poly_zero(f);
    fmpz_poly_set_coeff_ui(f, 1, 1);

    for (step = 0; fmpz_poly_degree(f) < n; step++)
    {
        slong k = step + src_below(src, 64 - step);
        ulong u = primes[step];
        primes[step] = primes[k];
        primes[k] = u;
        p = primes[step];

        fmpz_poly_zero(a);
        fmpz_poly_zero(c);
        for (j = fmpz_poly_degree(f); j >= 0; j--)
        {
            fmpz_poly_shift_left(t, a, 1);
            fmpz_poly_scalar_addmul_ui(t, c, p);
            fmpz_poly_add_fmpz(t, t, f->coeffs + j);
            fmpz_poly_shift_left(c, c, 1);
            fmpz_poly_add(c, c, a);
            fmpz_poly_swap(t, a);
        }

        fmpz_poly_sqr(f, a);
        fmpz_poly_sqr(t, c);
        fmpz_poly_scalar_mul_ui(t, t, p);
        fmpz_poly_sub(f, f, t);
    }

    if (b != 0)
    {
        src_integer(shift, src, b);
        fmpz_abs(shift, shift);
        fmpz_setbit(shift, b);
    }
    else
        fmpz_set_ui(shift, 1 + src_below(src, 31));
    if (src_word(src) & 1)
        fmpz_neg(shift, shift);
    fmpz_poly_taylor_shift(f, f, shift);

    fmpz_poly_clear(a);
    fmpz_poly_clear(c);
    fmpz_poly_clear(t);
    fmpz_clear(shift);
}

/*
    Polynomials with prescribed images modulo three primes, each a product
    of n/2 distinct irreducible quadratics (Eisenstein at 2 unless the
    family name starts with "split"; for "split", the small odd primes
    are bad). "splitpair" and "splitmix" are products of two such
    polynomials of degree n/2.
*/
static void
gen_controlled(fmpz_poly_t res, source_t * src, slong n, slong b,
               const char * family)
{
    int sloped = !strcmp(family, "slope");
    int neutral = !strncmp(family, "split", 5);
    int pair = !strcmp(family, "splitpair") || !strcmp(family, "splitmix");
    ulong p = 3, skip = 1;
    slong i, j, which, nchoices;
    fmpz * residues;
    fmpz_t M, a;
    fmpz_poly_t f, h;

    if ((n & 1) || n > 256 || n < 4 || (pair && (n % 4 || n < 8)))
        flint_throw(FLINT_ERROR, "controlled degree must be even (divisible by four for products)\n");

    while (p < 7 || p * (p - 1) < (ulong) (n + 4))
    {
        skip *= p;
        p = n_nextprime(p, 0);
    }

    residues = _fmpz_vec_init(n);
    fmpz_init_set_ui(M, 4);
    fmpz_init(a);
    fmpz_set_ui(residues + 0, 2);

    if (neutral)
    {
        fmpz_set_ui(M, 2 * skip);
        for (j = 0; j < n; j++)
        {
            slong k = j % (pair ? n / 2 : n);
            fmpz_set_ui(residues + j, k < 2 ? 0 : k == 2 ? 1 : src_below(src, 2 * skip));
        }
    }
    else if (skip != 1)
    {
        fmpz_mul_ui(M, M, skip);
        fmpz_mul_ui(residues + 0, residues + 0, skip);
    }

    for (which = 0; which < 3; which++, p = n_nextprime(p, 0))
    {
        nmod_poly_t F, G, H;
        ulong x, y, * choices;
        char * square;

        nmod_poly_init(F, p);
        nmod_poly_init(G, p);
        nmod_poly_init(H, p);
        nmod_poly_one(F);
        nmod_poly_one(H);
        nmod_poly_set_coeff_ui(G, 2, 1);

        square = flint_calloc(p, 1);
        for (x = 0; x < p; x++)
            square[(x * x) % p] = 1;
        choices = flint_malloc(p * p * sizeof(ulong));
        nchoices = 0;
        for (x = 0; x < p; x++)
            for (y = 1; y < p; y++)
                if (!square[(x * x + 4 * (p - y)) % p])
                    choices[nchoices++] = x * p + y;

        for (j = 0; j < n / 2; j++)
        {
            slong k = j + src_below(src, nchoices - j);
            ulong u = choices[j];
            choices[j] = choices[k];
            choices[k] = u;
            nmod_poly_set_coeff_ui(G, 1, choices[j] / p);
            nmod_poly_set_coeff_ui(G, 0, choices[j] % p);
            if (pair && j >= n / 4)
                nmod_poly_mul(H, H, G);
            else
                nmod_poly_mul(F, F, G);
        }

        for (i = 0; i < n; i++)
        {
            ulong z = (pair && i >= n / 2) ? H->coeffs[i - n / 2] : F->coeffs[i];
            fmpz_CRT_ui(residues + i, residues + i, M, z, p, 0);
        }
        fmpz_mul_ui(M, M, p);

        flint_free(square);
        flint_free(choices);
        nmod_poly_clear(F);
        nmod_poly_clear(G);
        nmod_poly_clear(H);
    }

    fmpz_poly_init(f);
    fmpz_poly_init(h);
    for (j = 0; j < n; j++)
    {
        slong width = sloped ? ((n - j) * b + n - 1) / n : b;
        if (!strcmp(family, "splitmix") && j >= n / 2)
            width = 4;
        src_integer(a, src, width);
        fmpz_mul(a, a, M);
        fmpz_add(a, a, residues + j);
        if (pair && j >= n / 2)
            fmpz_poly_set_coeff_fmpz(h, j - n / 2, a);
        else
            fmpz_poly_set_coeff_fmpz(f, j, a);
    }
    fmpz_poly_set_coeff_ui(f, pair ? n / 2 : n, 1);
    if (pair)
    {
        fmpz_poly_set_coeff_ui(h, n / 2, 1);
        fmpz_poly_mul(f, f, h);
    }
    fmpz_poly_swap(res, f);

    fmpz_poly_clear(f);
    fmpz_poly_clear(h);
    _fmpz_vec_clear(residues, n);
    fmpz_clear(M);
    fmpz_clear(a);
}

/* Returns 0 for an unknown family. */
static int
make_case(fmpz_poly_t f, const char * family, slong d, slong b, uint64_t seed)
{
    source_t src;
    fmpz_poly_t g, h;
    fmpz_t a;
    slong j, count;
    int ok = 1;

    src.seed = mix(seed);
    fmpz_poly_init(g);
    fmpz_poly_init(h);
    fmpz_init(a);

    if (!strcmp(family, "dense") || !strcmp(family, "eisen"))
    {
        gen_dense(f, &src, d, b, !strcmp(family, "eisen"));
    }
    else if (!strcmp(family, "two") || !strcmp(family, "four") || !strcmp(family, "many"))
    {
        /* products of Eisenstein polynomials */
        count = !strcmp(family, "many") ? 8 : !strcmp(family, "two") ? 2 : 4;
        fmpz_poly_one(f);
        for (j = 0; j < count; j++)
        {
            gen_dense(g, &src, (j + 1) * d / count - j * d / count, b, 1);
            fmpz_poly_mul(f, f, g);
        }
    }
    else if (!strcmp(family, "blocks") || !strcmp(family, "blocks8") ||
             !strcmp(family, "blocks32") || !strcmp(family, "lead") ||
             !strcmp(family, "twolead") || !strcmp(family, "plain") ||
             !strcmp(family, "mixed") || !strcmp(family, "uneven"))
    {
        /* products of dense polynomials, some with large leading coefficients */
        int uneven = !strcmp(family, "uneven");
        int lead = !strcmp(family, "lead") || !strcmp(family, "twolead") ||
                   !strcmp(family, "mixed");

        count = !strcmp(family, "blocks") ? 16 : !strcmp(family, "blocks8") ? 8 :
                !strcmp(family, "blocks32") ? 32 : !strcmp(family, "mixed") ? 4 :
                !strcmp(family, "lead") ? 1 : 2;
        fmpz_poly_one(f);
        for (j = 0; j < count; j++)
        {
            slong m = d * (j + 1) / count - d * j / count;
            if (uneven)
                m = j ? d - d / 8 : d / 8;
            gen_dense(g, &src, m, (uneven && j == 0) ? 9 : b, 0);
            if (lead)
            {
                src_top_integer(a, &src, b);
                fmpz_poly_set_coeff_fmpz(g, m, a);
            }
            fmpz_poly_mul(f, f, g);
        }
    }
    else if (!strcmp(family, "quad"))
    {
        /* products of quadratics with negative discriminant */
        fmpz_poly_one(f);
        for (j = 0; j < d / 2; j++)
        {
            src_integer(a, &src, b / 2 - 1);
            fmpz_poly_set_coeff_fmpz(g, 1, a);
            src_top_integer(a, &src, b);
            fmpz_poly_set_coeff_fmpz(g, 0, a);
            fmpz_poly_set_coeff_ui(g, 2, 1);
            fmpz_poly_mul(f, f, g);
        }
    }
    else if (!strcmp(family, "repeated"))
    {
        /* -45 x^(d/6) g^3 h^2 */
        gen_dense(g, &src, d / 6, b, 0);
        gen_dense(h, &src, d / 6, b, 0);
        fmpz_poly_pow(g, g, 3);
        fmpz_poly_sqr(h, h);
        fmpz_poly_mul(g, g, h);
        fmpz_poly_shift_left(f, g, d / 6);
        fmpz_poly_scalar_mul_si(f, f, -45);
    }
    else if (!strcmp(family, "sd"))
    {
        gen_sd(f, &src, d, b);
    }
    else if (!strcmp(family, "ctrl") || !strcmp(family, "slope") ||
             !strcmp(family, "split") || !strcmp(family, "splitpair") ||
             !strcmp(family, "splitmix"))
    {
        gen_controlled(f, &src, d, b, family);
    }
    else
    {
        ok = 0;
    }

    fmpz_poly_clear(g);
    fmpz_poly_clear(h);
    fmpz_clear(a);

    return ok;
}

typedef struct
{
    const char * id;
    const char * family;
    slong d;
    slong b;
    uint64_t start;
}
setting_t;

/* Table 3 of the paper */
static const setting_t settings[] = {
    { "dense44k",   "dense",    44,   4096, UINT64_C(458500000) },
    { "w_b48",      "blocks",   48,   1024, UINT64_C(454700000) },
    { "split96",    "split",    96,   16,   UINT64_C(458300000) },
    { "rep96h",     "repeated", 96,   1024, UINT64_C(457200000) },
    { "two256",     "two",      256,  24,   UINT64_C(450000000) },
    { "q256",       "quad",     256,  16,   UINT64_C(453000000) },
    { "sd256",      "sd",       256,  0,    UINT64_C(452400000) },
    { "blocks1024", "blocks",   1024, 16,   UINT64_C(450700000) },
    { "b32_1024",   "blocks32", 1024, 16,   UINT64_C(450900000) },
    { "d2048",      "dense",    2048, 32,   UINT64_C(451300000) },
};

#define NUM_SETTINGS (sizeof(settings) / sizeof(settings[0]))

static int
cmp_double(const void * x, const void * y)
{
    double a = *(const double *) x, b = *(const double *) y;
    return (a > b) - (a < b);
}

static void
run_setting(const setting_t * S, slong count)
{
    fmpz_poly_t f, prod, t;
    fmpz_poly_factor_t fac;
    double * times = flint_malloc(count * sizeof(double));
    double total = 0.0;
    slong j, i, nf = 0;

    fmpz_poly_init(f);
    fmpz_poly_init(prod);
    fmpz_poly_init(t);
    fmpz_poly_factor_init(fac);

    for (j = 0; j < count; j++)
    {
        double tcpu, twall;

        make_case(f, S->family, S->d, S->b, S->start + j);

        TIMEIT_START;
        fmpz_poly_factor(fac, f);
        TIMEIT_STOP_VALUES(tcpu, twall);
        (void) tcpu;

        times[j] = twall;
        total += twall;
        nf += fac->num;

        /* check the product */
        fmpz_poly_set_fmpz(prod, &fac->c);
        for (i = 0; i < fac->num; i++)
        {
            fmpz_poly_pow(t, fac->p + i, fac->exp[i]);
            fmpz_poly_mul(prod, prod, t);
        }
        if (!fmpz_poly_equal(prod, f))
        {
            flint_printf("FAIL: %s, input %wd: wrong product\n", S->id, j);
            flint_abort();
        }
    }

    qsort(times, count, sizeof(double), cmp_double);
    flint_printf("%12s  %-9s d = %5wd  b = %5wd  factors %6.1f  median %9.4f s  mean %9.4f s\n",
        S->id, S->family, S->d, S->b, (double) nf / count,
        (count % 2) ? times[count / 2] : 0.5 * (times[count / 2 - 1] + times[count / 2]),
        total / count);

    flint_free(times);
    fmpz_poly_clear(f);
    fmpz_poly_clear(prod);
    fmpz_poly_clear(t);
    fmpz_poly_factor_clear(fac);
}

int main(int argc, char * argv[])
{
    slong count = 4, i, k;
    int any = 0;

    if (argc == 6 && !strcmp(argv[1], "-g"))
    {
        fmpz_poly_t f;
        fmpz_poly_init(f);
        if (!make_case(f, argv[2], atol(argv[3]), atol(argv[4]), strtoull(argv[5], NULL, 10)))
        {
            flint_printf("unknown family %s\n", argv[2]);
            return 1;
        }
        fmpz_poly_print(f);
        flint_printf("\n");
        fmpz_poly_clear(f);
        return 0;
    }

    for (i = 1; i < argc; i++)
    {
        if (!strcmp(argv[i], "-n") && i + 1 < argc)
        {
            count = atol(argv[++i]);
            count = FLINT_MAX(count, 1);
            continue;
        }

        any = 1;
        for (k = 0; k < (slong) NUM_SETTINGS; k++)
            if (!strcmp(argv[i], settings[k].id))
                run_setting(settings + k, count);
    }

    if (!any)
        for (k = 0; k < (slong) NUM_SETTINGS; k++)
            run_setting(settings + k, count);

    return 0;
}
