/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Further families of structured factoring inputs, generated on the fly
    (several are megabytes as text):

    sk        S_k(x) S_k(x + 1) for the Swinnerton-Dyer polynomials S_k
              (2^k local factors of each part: knapsack with many leaves).
    cos       the polynomials factored by qqbar arithmetic on sums of
              cosines: stage 0 is the composed sum of the minimal
              polynomials of cos(2 pi / a) and cos(2 pi / b), stage 1 that
              of the minimal polynomial of their sum and cos(2 pi / c).
              The leading coefficients are powers of two (root scaling).
    rad       the same for sums of k-th roots of 2, 3 (stage 0) and 5
              (stage 1), with equal or mixed k.
    random    composed sums and products of two random monic polynomials
              of degrees d1, d2 with b-bit coefficients (as in qqbar_add,
              qqbar_mul of random algebraic numbers).
    repeated  g^e1 h^e2 with random g, h of degrees d, d / 2 and b-bit
              coefficients (squarefree decomposition).

    Usage:

        p-factor_families [-n N] [group or case ...]

    times each case of the named groups (or the named cases; default: all),
    with N seeds (default 1) for the random families, and prints the
    degree, number of factors and time. With

        p-factor_families -g case [seed]

    the polynomial is printed instead (coefficients in increasing order,
    as by fmpz_poly_print).
*/

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"
#include "qqbar.h"
#include "profiler.h"

/* splitmix64 */
static uint64_t
mix(uint64_t v)
{
    v += UINT64_C(0x9e3779b97f4a7c15);
    v = (v ^ (v >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    v = (v ^ (v >> 27)) * UINT64_C(0x94d049bb133111eb);
    return v ^ (v >> 31);
}

/* random integer of at most bits bits with a random sign */
static void
rand_integer(fmpz_t out, uint64_t * state, slong bits)
{
    slong b;

    fmpz_zero(out);
    for (b = 0; b < bits; b += 32)
    {
        slong w = FLINT_MIN(32, bits - b);
        fmpz_mul_2exp(out, out, w);
        fmpz_add_ui(out, out, (ulong) (mix((*state)++) & ((UINT64_C(1) << w) - 1)));
    }
    if (mix((*state)++) & 1)
        fmpz_neg(out, out);
}

/* degree n, b-bit coefficients, nonzero constant term; monic or not */
static void
rand_poly(fmpz_poly_t f, uint64_t * state, slong n, slong b, int monic)
{
    slong i;

    fmpz_poly_zero(f);
    fmpz_poly_fit_length(f, n + 1);
    for (i = 0; i <= n; i++)
        rand_integer(f->coeffs + i, state, b);
    if (monic)
        fmpz_one(f->coeffs + n);
    else if (fmpz_is_zero(f->coeffs + n))
        fmpz_one(f->coeffs + n);
    if (fmpz_is_zero(f->coeffs))
        fmpz_one(f->coeffs);
    _fmpz_poly_set_length(f, n + 1);
}

typedef struct
{
    const char * id;
    const char * group;
    slong a, b, c, stage;
}
case_t;

static const case_t cases[] = {
    { "2xS6", "sk", 6, 0, 0, 0 },
    { "2xS7", "sk", 7, 0, 0, 0 },
    { "2xS8", "sk", 8, 0, 0, 0 },

    { "cos_7_11_13_1", "cos", 7, 11, 13, 1 },
    { "cos_17_19_23_0", "cos", 17, 19, 23, 0 },
    { "cos_17_19_23_1", "cos", 17, 19, 23, 1 },
    { "cos_31_37_41_0", "cos", 31, 37, 41, 0 },
    { "cos_31_37_41_1", "cos", 31, 37, 41, 1 },
    { "cos_60_84_90_0", "cos", 60, 84, 90, 0 },
    { "cos_60_84_90_1", "cos", 60, 84, 90, 1 },
    { "cos_105_77_66_0", "cos", 105, 77, 66, 0 },
    { "cos_105_77_66_1", "cos", 105, 77, 66, 1 },
    { "cos_64_96_81_0", "cos", 64, 96, 81, 0 },
    { "cos_64_96_81_1", "cos", 64, 96, 81, 1 },

    { "rad_8_8", "rad", 8, 8, 0, 0 },
    { "rad_12_12", "rad", 12, 12, 0, 0 },
    { "rad_16_16", "rad", 16, 16, 0, 0 },
    { "rad_20_20", "rad", 20, 20, 0, 0 },
    { "rad_24_24", "rad", 24, 24, 0, 0 },
    { "rad_32_32", "rad", 32, 32, 0, 0 },
    { "rad_4_4_4", "rad", 4, 4, 4, 1 },
    { "rad_5_5_5", "rad", 5, 5, 5, 1 },
    { "rad_6_6_6", "rad", 6, 6, 6, 1 },
    { "rad_8_8_8", "rad", 8, 8, 8, 1 },
    { "rad_4_5_6", "rad", 4, 5, 6, 1 },
    { "rad_5_7_8", "rad", 5, 7, 8, 1 },
    { "rad_8_9_10", "rad", 8, 9, 10, 1 },
    { "rad_3_16_5", "rad", 3, 16, 5, 1 },

    { "rsum_8x8_b4", "random", 8, 8, 4, 0 },
    { "rsum_8x8_b256", "random", 8, 8, 256, 0 },
    { "rsum_16x16_b4", "random", 16, 16, 4, 0 },
    { "rsum_16x16_b32", "random", 16, 16, 32, 0 },
    { "rsum_16x16_b256", "random", 16, 16, 256, 0 },
    { "rsum_24x24_b32", "random", 24, 24, 32, 0 },
    { "rsum_32x32_b4", "random", 32, 32, 4, 0 },
    { "rsum_32x32_b32", "random", 32, 32, 32, 0 },
    { "rsum_32x32_b256", "random", 32, 32, 256, 0 },
    { "rsum_16x48_b32", "random", 16, 48, 32, 0 },
    { "rsum_16x48_b256", "random", 16, 48, 256, 0 },
    { "rmul_8x8_b256", "random", 8, 8, 256, 2 },
    { "rmul_16x16_b32", "random", 16, 16, 32, 2 },
    { "rmul_16x16_b256", "random", 16, 16, 256, 2 },
    { "rmul_24x24_b256", "random", 24, 24, 256, 2 },
    { "rmul_32x32_b32", "random", 32, 32, 32, 2 },
    { "rmul_32x32_b256", "random", 32, 32, 256, 2 },
    { "rmul_16x48_b256", "random", 16, 48, 256, 2 },

    /* a = d, b = bits, c = 10 e1 + e2 */
    { "rep_50_64_21", "repeated", 50, 64, 21, 0 },
    { "rep_100_64_23", "repeated", 100, 64, 23, 0 },
    { "rep_100_256_21", "repeated", 100, 256, 21, 0 },
    { "rep_150_128_22", "repeated", 150, 128, 22, 0 },
    { "rep_200_32_21", "repeated", 200, 32, 21, 0 },
    { "rep_300_16_31", "repeated", 300, 16, 31, 0 },
    { "rep_400_8_21", "repeated", 400, 8, 21, 0 },
    { "rep_60_512_41", "repeated", 60, 512, 41, 0 },
};

#define NUM_CASES (sizeof(cases) / sizeof(cases[0]))

/* sums: minimal polynomials of cos(2 pi / n) or k-th roots of p */
static void
_elem(qqbar_t x, const char * group, slong n, ulong p)
{
    if (!strcmp(group, "cos"))
        qqbar_cos_pi(x, 2, n);
    else
    {
        qqbar_set_ui(x, p);
        qqbar_root_ui(x, x, n);
    }
}

static void
make_case(fmpz_poly_t f, const case_t * C, ulong seed)
{
    if (!strcmp(C->group, "sk"))
    {
        fmpz_poly_t t;
        fmpz_t one;
        fmpz_poly_init(t);
        fmpz_init_set_ui(one, 1);
        fmpz_poly_swinnerton_dyer(f, C->a);
        fmpz_poly_taylor_shift(t, f, one);
        fmpz_poly_mul(f, f, t);
        fmpz_poly_clear(t);
        fmpz_clear(one);
    }
    else if (!strcmp(C->group, "cos") || !strcmp(C->group, "rad"))
    {
        qqbar_t x, y, z;
        qqbar_init(x);
        qqbar_init(y);
        qqbar_init(z);
        _elem(x, C->group, C->a, 2);
        _elem(y, C->group, C->b, 3);
        if (C->stage == 0)
        {
            qqbar_fmpz_poly_composed_op(f, QQBAR_POLY(x), QQBAR_POLY(y), 0);
        }
        else
        {
            qqbar_add(z, x, y);
            _elem(x, C->group, C->c, 5);
            qqbar_fmpz_poly_composed_op(f, QQBAR_POLY(z), QQBAR_POLY(x), 0);
        }
        qqbar_clear(x);
        qqbar_clear(y);
        qqbar_clear(z);
    }
    else if (!strcmp(C->group, "random"))
    {
        fmpz_poly_t A, B;
        uint64_t state = mix(seed) ^ (uint64_t) (C->a * 1000003 + C->b * 1009 + C->c);
        fmpz_poly_init(A);
        fmpz_poly_init(B);
        rand_poly(A, &state, C->a, C->c, 1);
        rand_poly(B, &state, C->b, C->c, 1);
        qqbar_fmpz_poly_composed_op(f, A, B, C->stage);
        fmpz_poly_clear(A);
        fmpz_poly_clear(B);
    }
    else
    {
        fmpz_poly_t g, h;
        uint64_t state = mix(seed) ^ (uint64_t) (C->a * 1000003 + C->b * 1009 + C->c);
        fmpz_poly_init(g);
        fmpz_poly_init(h);
        rand_poly(g, &state, C->a, C->b, 0);
        rand_poly(h, &state, C->a / 2, C->b, 0);
        fmpz_poly_pow(g, g, C->c / 10);
        fmpz_poly_pow(h, h, C->c % 10);
        fmpz_poly_mul(f, g, h);
        fmpz_poly_clear(g);
        fmpz_poly_clear(h);
    }
}

static int
is_random(const case_t * C)
{
    return !strcmp(C->group, "random") || !strcmp(C->group, "repeated");
}

static void
run_case(const case_t * C, slong count)
{
    fmpz_poly_t f, prod, t;
    fmpz_poly_factor_t fac;
    slong j, i, nf = 0, n = is_random(C) ? count : 1;
    double total = 0.0;

    fmpz_poly_init(f);
    fmpz_poly_init(prod);
    fmpz_poly_init(t);

    for (j = 0; j < n; j++)
    {
        double tcpu, twall;

        make_case(f, C, j);

        TIMEIT_START;
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, f);
        nf = fac->num;
        fmpz_poly_factor_clear(fac);
        TIMEIT_STOP_VALUES(tcpu, twall);
        (void) tcpu;
        total += twall;

        /* check the product */
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, f);
        fmpz_poly_set_fmpz(prod, &fac->c);
        for (i = 0; i < fac->num; i++)
        {
            fmpz_poly_pow(t, fac->p + i, fac->exp[i]);
            fmpz_poly_mul(prod, prod, t);
        }
        if (!fmpz_poly_equal(prod, f))
        {
            flint_printf("FAIL: %s, seed %wd: wrong product\n", C->id, j);
            flint_abort();
        }
        fmpz_poly_factor_clear(fac);
    }

    flint_printf("%18s  %-8s  d = %5wd  bits = %6wd  factors %3wd  time %10.6f s\n",
        C->id, C->group, fmpz_poly_degree(f), FLINT_ABS(fmpz_poly_max_bits(f)),
        nf, total / n);

    fmpz_poly_clear(f);
    fmpz_poly_clear(prod);
    fmpz_poly_clear(t);
}

int main(int argc, char * argv[])
{
    slong count = 1, i, k;
    int any = 0;

    if ((argc == 3 || argc == 4) && !strcmp(argv[1], "-g"))
    {
        fmpz_poly_t f;
        for (k = 0; k < (slong) NUM_CASES; k++)
            if (!strcmp(argv[2], cases[k].id))
                break;
        if (k == (slong) NUM_CASES)
        {
            flint_printf("unknown case %s\n", argv[2]);
            return 1;
        }
        fmpz_poly_init(f);
        make_case(f, cases + k, argc == 4 ? strtoul(argv[3], NULL, 10) : 0);
        fmpz_poly_print(f);
        flint_printf("\n");
        fmpz_poly_clear(f);
        flint_cleanup_master();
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
        for (k = 0; k < (slong) NUM_CASES; k++)
            if (!strcmp(argv[i], cases[k].id) || !strcmp(argv[i], cases[k].group))
                run_case(cases + k, count);
    }

    if (!any)
        for (k = 0; k < (slong) NUM_CASES; k++)
            run_case(cases + k, count);

    flint_cleanup_master();
    return 0;
}
