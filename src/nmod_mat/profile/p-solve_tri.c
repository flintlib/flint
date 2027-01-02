/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Timings of triangular solves, for an r x r matrix and k right-hand sides.

    Usage: p-solve_tri [kind] [bits] [unit] [r] [k]

      kind = tril (default), triu, tril_right, triu_right
      bits = comma-separated list of bit sizes of the prime (default:
             3,8,20,26,30,31,32,40,50,52,60,64)
      unit = 0 (default) or 1
      r, k = comma-separated lists of dimensions (default: 4 to 512 for r,
             4 to 1024 for k)

    Columns, in nanoseconds per r^2 k / 2 (the number of products):
      default      nmod_mat_solve_*
      tiles        _nmod_mat_solve_tri_tiles ("-" if it declines)
      copy         the same, in a contiguous copy of blocks of B
      classical    nmod_mat_solve_*_classical (up to r = 256)
      recursive    nmod_mat_solve_*_recursive
      mul          nmod_mat_mul for an r x r/2 by r/2 x k product (left) or a
                   k x r/2 by r/2 x r product (right): as many products
    then the ratios default / best of the first five and default / mul.
*/

#include <stdlib.h>
#include <string.h>
#include "profiler.h"
#include "ulong_extras.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

#define NUM_ALGOS 6

typedef void (* solve_func)(nmod_mat_t, const nmod_mat_t, const nmod_mat_t, int);

static const char * kind_name[4] = { "tril", "triu", "tril_right", "triu_right" };

static const solve_func solve[4][3] =
{
    { nmod_mat_solve_tril, nmod_mat_solve_tril_classical,
      nmod_mat_solve_tril_recursive },
    { nmod_mat_solve_triu, nmod_mat_solve_triu_classical,
      nmod_mat_solve_triu_recursive },
    { nmod_mat_solve_tril_right, nmod_mat_solve_tril_right_classical,
      nmod_mat_solve_tril_right_recursive },
    { nmod_mat_solve_triu_right, nmod_mat_solve_triu_right_classical,
      nmod_mat_solve_triu_right_recursive },
};

/* algo: 0 default, 1 tiles, 2 tiles with copies, 3 classical, 4 recursive,
   5 mul; returns 0 if the tiles decline */
static int
run_algo(int algo, slong reps, nmod_mat_t X, const nmod_mat_t T,
         const nmod_mat_t B, int kind, int unit)
{
    const int right = (kind >= 2);
    nmod_mat_t T2, B2;
    int res = 1;
    slong i, h;

    if (algo == 5)
    {
        h = FLINT_MAX(T->r / 2, 1);
        nmod_mat_window_init(T2, T, 0, 0, right ? h : T->r, right ? T->r : h);
        nmod_mat_window_init(B2, B, 0, 0, right ? B->r : h, right ? h : B->c);
    }

    for (i = 0; i < reps; i++)
    {
        if (algo == 0)
            solve[kind][0](X, T, B, unit);
        else if (algo <= 2)
            res = _nmod_mat_solve_tri_tiles(X, T, B, unit, kind & 1, right,
                                            algo - 1);
        else if (algo < 5)
            solve[kind][algo - 2](X, T, B, unit);
        else if (right)
            nmod_mat_mul(X, B2, T2);
        else
            nmod_mat_mul(X, T2, B2);
    }

    return res;
}

/* nanoseconds per call (negative: not timed): batches of at least 1 ms,
   interleaved, the smallest of nine rounds */
static void
time_algos(double * t, nmod_mat_t X, const nmod_mat_t T, const nmod_mat_t B,
           int kind, int unit)
{
    slong reps[NUM_ALGOS];
    timeit_t timer;
    int a, round;

    for (a = 0; a < NUM_ALGOS; a++)
    {
        t[a] = -1.0;
        reps[a] = 0;

        if ((a == 3 && T->r > 256) || !run_algo(a, 1, X, T, B, kind, unit))
            continue;

        for (reps[a] = 1; ; reps[a] *= 2)
        {
            timeit_start_us(timer);
            run_algo(a, reps[a], X, T, B, kind, unit);
            timeit_stop_us(timer);
            if (timer->wall >= 1000)
                break;
        }
    }

    for (round = 0; round < 9; round++)
    {
        for (a = 0; a < NUM_ALGOS; a++)
        {
            double tt;

            if (reps[a] == 0)
                continue;

            timeit_start_us(timer);
            run_algo(a, reps[a], X, T, B, kind, unit);
            timeit_stop_us(timer);

            tt = 1000.0 * (double) timer->wall / (double) reps[a];
            if (t[a] < 0 || tt < t[a])
                t[a] = tt;
        }
    }
}

/* a comma-separated list of integers in [lo, hi]; returns its length, 0 if
   invalid */
static slong
parse_list(slong * v, slong len, const char * s, slong lo, slong hi)
{
    slong n = 0;
    char * e;

    while (*s != '\0' && n < len)
    {
        slong x = strtol(s, &e, 10);

        if (e == s || x < lo || x > hi)
            return 0;
        v[n++] = x;
        s = (*e == ',') ? e + 1 : e;
    }

    return n;
}

static ulong
prime_of_bits(slong bits)
{
    if (bits <= 2)
        return bits + 1;
    if (bits >= FLINT_BITS)
#if FLINT_BITS == 64
        return UWORD(18446744073709551557);
#else
        return UWORD(4294967291);
#endif
    return n_nextprime(UWORD(3) << (bits - 2), 0);
}

int main(int argc, char ** argv)
{
    slong bits[64] = { 3, 8, 20, 26, 30, 31, 32, 40, 50, 52, 60, 64 };
    slong rr[64] = { 4, 8, 12, 16, 24, 32, 64, 128, 256, 512 };
    slong kk[64] = { 4, 8, 16, 24, 32, 64, 128, 1024 };
    slong nbits = 12, nr = 10, nk = 8, b, i, j, l;
    int kind = 0, unit = 0, a;
    flint_rand_t state;

    if (argc > 1)
        for (kind = 0; kind < 4 && strcmp(argv[1], kind_name[kind]) != 0; kind++)
            ;
    if (argc > 2)
        nbits = parse_list(bits, 64, argv[2], 1, FLINT_BITS);
    if (argc > 3)
        unit = (atoi(argv[3]) != 0);
    if (argc > 4)
        nr = parse_list(rr, 64, argv[4], 1, 100000);
    if (argc > 5)
        nk = parse_list(kk, 64, argv[5], 1, 100000);

    if (kind == 4 || nbits == 0 || nr == 0 || nk == 0)
    {
        flint_printf("usage: %s [tril|triu|tril_right|triu_right] [bits] [unit] [r] [k]\n", argv[0]);
        return 1;
    }

    flint_rand_init(state);

    for (b = 0; b < nbits; b++)
    {
        const ulong n = prime_of_bits(bits[b]);

        flint_printf("%s, unit %d, n = %wu (%wd bits)\n", kind_name[kind], unit, n, bits[b]);
        flint_printf("    r     k   default     tiles      copy classical recursive       mul   def/best  def/mul\n");

        for (i = 0; i < nr; i++)
        {
            for (j = 0; j < nk; j++)
            {
                const slong r = rr[i], k = kk[j];
                double t[NUM_ALGOS], best, u;
                nmod_mat_t T, B, X;

                nmod_mat_init(T, r, r, n);
                nmod_mat_init(B, (kind >= 2) ? k : r, (kind >= 2) ? r : k, n);
                nmod_mat_init(X, B->r, B->c, n);
                nmod_mat_rand(T, state);
                nmod_mat_rand(B, state);
                for (l = 0; l < r; l++)
                    nmod_mat_entry(T, l, l) = 1 + n_randint(state, n - 1);

                time_algos(t, X, T, B, kind, unit);

                u = 2.0 / ((double) r * (double) r * (double) k);
                best = t[0];
                for (a = 1; a < 5; a++)
                    if (t[a] > 0)
                        best = FLINT_MIN(best, t[a]);

                flint_printf("%5wd %5wd", r, k);
                for (a = 0; a < NUM_ALGOS; a++)
                {
                    if (t[a] < 0)
                        flint_printf(" %9s", "-");
                    else
                        flint_printf(" %9.4f", t[a] * u);
                }
                flint_printf("   %8.2f %8.2f\n", t[0] / best, t[0] / t[5]);

                nmod_mat_clear(T);
                nmod_mat_clear(B);
                nmod_mat_clear(X);
            }
        }
    }

    flint_rand_clear(state);
    flint_cleanup_master();
    return 0;
}
