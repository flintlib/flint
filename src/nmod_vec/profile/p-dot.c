/*
    Copyright 2024 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <ulong_extras.h>
#include <stdlib.h>  // for atoi
#include <string.h>  // for strcmp

#include "profiler.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_mat.h"
#include "nmod_poly.h"
#include "gr_poly.h"

/*------------------------------------*/
/* input sets and timings             */
/*------------------------------------*/

/* Each point is the least of NUM_RUNS timings (TIMEIT, wall time) of calls
   that take NUM_SETS input sets in turn. Each operand of the sets lives in
   one buffer: one operand per call is shifted by 8 entries from one set to
   the next, so that the sets pair different entries and the branch
   predictors do not learn one input (as in p-mul.c), and the operand j of
   the set k starts OFF(k, j) words past a 64-byte boundary, 0, 2, 4 or 6
   as from malloc. The SIMD dot products depend on that placement: off a
   64-byte boundary, loads that cross cache lines slowed the 512-bit
   kernels 1.4-2.2x at 64-192 terms on Ice Lake, and some of them are only
   chosen when both operands are aligned (see
   doc/src/algorithms/linear-algebra/dot-products.md). With -a, all operands
   are on 64-byte boundaries, the best case. */
#define NUM_SETS 8
#define NUM_RUNS 3

static int aligned_only = 0;

#define OFF(k, j) (aligned_only ? 0 : 2 * (((k) + (j)) % 4))

/* the number of entries of size esize from n on, rounded up to a multiple
   of 64 bytes, as flint_aligned_alloc wants (with 32-bit words too) */
#define ROUND64(n, esize) ((((n) * (esize) + 63) & ~(slong) 63) / (esize))

/* room for len entries from up to 8 * NUM_SETS + 7 words past the start,
   random */
static nn_ptr buf_init(slong len, nmod_t mod, flint_rand_t state)
{
    const slong size = ROUND64(len + 8 * NUM_SETS + 8, (slong) sizeof(ulong));
    nn_ptr buf = flint_aligned_alloc(64, size * sizeof(ulong));
    _nmod_vec_rand(buf, state, size, mod);
    return buf;
}

/* the r x c matrix stored row after row from e */
static void mat_set_entries(nmod_mat_t mat, nn_ptr e, slong r, slong c, nmod_t mod)
{
    mat->entries = e;
    mat->r = r;
    mat->c = c;
    mat->stride = c;
    mat->mod = mod;
}

/* least wall time of NUM_RUNS timings of BODY, which uses the set k */
#define TIME_LEAST(twall, BODY)                                           \
    do {                                                                  \
        double tcpu_, twall_;                                             \
        ulong count_ = 0;                                                 \
        for (int run_ = 0; run_ < NUM_RUNS; run_++)                       \
        {                                                                 \
            TIMEIT_START;                                                 \
            const ulong k = count_++ % NUM_SETS;                          \
            BODY;                                                         \
            TIMEIT_STOP_VALUES(tcpu_, twall_);                            \
            (twall) = (run_ == 0) ? twall_ : FLINT_MIN((twall), twall_);  \
        }                                                                 \
        (void) tcpu_;                                                     \
    } while (0)

/*------------------------------------*/
/* direct: dot / dot_rev / dot_ptr    */
/*------------------------------------*/

#define DOT 0
#define DOT_REV 1
#define DOT_PTR 2

static void time_dot_form(ulong len, ulong n, flint_rand_t state, int form, int incparams)
{
    nmod_t mod;
    nmod_init(&mod, n);
    const dot_params_t params = _nmod_vec_dot_params(len, mod);

    // the ptr form reads vec2[i][offset[k]] = buf2[OFF(k, 2) + i + offset[k]]
    nn_ptr buf1 = buf_init(len, mod, state);
    nn_ptr buf2 = buf_init(len, mod, state);
    nn_ptr * ptrbuf = flint_aligned_alloc(64, ROUND64(len + 8, (slong) sizeof(nn_ptr)) * sizeof(nn_ptr));
    nn_srcptr v1[NUM_SETS], v2[NUM_SETS];
    const nn_ptr * ptr[NUM_SETS];
    slong offset[NUM_SETS];

    for (ulong i = 0; i < len + 6; i++)
        ptrbuf[i] = buf2 + i;
    for (slong j = 0; j < NUM_SETS; j++)
    {
        v1[j] = buf1 + OFF(j, 0);
        v2[j] = buf2 + 8 * j + OFF(j, 1);
        ptr[j] = (const nn_ptr *) ptrbuf + OFF(j, 2);
        offset[j] = 8 * j + 7;
    }

    // store results in volatile variable to avoid that they
    // are "optimized away" (especially for inlined part)
    volatile ulong FLINT_SET_BUT_UNUSED(res);

    double twall;

    if (form == DOT && !incparams)
        TIME_LEAST(twall, res = _nmod_vec_dot(v1[k], v2[k], len, mod, params));
    else if (form == DOT)
        TIME_LEAST(twall, res = _nmod_vec_dot(v1[k], v2[k], len, mod, _nmod_vec_dot_params(len, mod)));
    else if (form == DOT_REV && !incparams)
        TIME_LEAST(twall, res = _nmod_vec_dot_rev(v1[k], v2[k], len, mod, params));
    else if (form == DOT_REV)
        TIME_LEAST(twall, res = _nmod_vec_dot_rev(v1[k], v2[k], len, mod, _nmod_vec_dot_params(len, mod)));
    else if (!incparams)
        TIME_LEAST(twall, res = _nmod_vec_dot_ptr(v1[k], ptr[k], offset[k], len, mod, params));
    else
        TIME_LEAST(twall, res = _nmod_vec_dot_ptr(v1[k], ptr[k], offset[k], len, mod, _nmod_vec_dot_params(len, mod)));

    printf("%.2e", twall);

    flint_aligned_free(buf1);
    flint_aligned_free(buf2);
    flint_aligned_free(ptrbuf);
}

// timings excluding dot_params
void time_dot(ulong len, ulong n, flint_rand_t state)
{
    time_dot_form(len, n, state, DOT, 0);
}

void time_dot_rev(ulong len, ulong n, flint_rand_t state)
{
    time_dot_form(len, n, state, DOT_REV, 0);
}

void time_dot_ptr(ulong len, ulong n, flint_rand_t state)
{
    time_dot_form(len, n, state, DOT_PTR, 0);
}

// timings including dot_params
void time_dot_incparams(ulong len, ulong n, flint_rand_t state)
{
    time_dot_form(len, n, state, DOT, 1);
}

void time_dot_rev_incparams(ulong len, ulong n, flint_rand_t state)
{
    time_dot_form(len, n, state, DOT_REV, 1);
}

void time_dot_ptr_incparams(ulong len, ulong n, flint_rand_t state)
{
    time_dot_form(len, n, state, DOT_PTR, 1);
}

/*-------------------------*/
/* indirect: poly          */
/*-------------------------*/

void time_dot_poly_mul(ulong len, ulong n, flint_rand_t state)
{
    if (len > 10000)
    {
        printf("        ");
        return;
    }

    nmod_t mod;
    nmod_init(&mod, n);

    nn_ptr buf1 = buf_init(len, mod, state);
    nn_ptr buf2 = buf_init(len, mod, state);
    nn_ptr bufr = buf_init(2*len, mod, state);
    nn_ptr p1[NUM_SETS], p2[NUM_SETS], res[NUM_SETS];
    for (slong j = 0; j < NUM_SETS; j++)
    {
        p1[j] = buf1 + OFF(j, 0);
        p2[j] = buf2 + 8 * j + OFF(j, 1);
        res[j] = bufr + OFF(j, 2);
    }

    double twall;

    TIME_LEAST(twall, _nmod_poly_mul_classical(res[k], p1[k], len, p2[k], len, mod));

    printf("%.2e", twall);

    flint_aligned_free(buf1);
    flint_aligned_free(buf2);
    flint_aligned_free(bufr);
}

void time_dot_poly_inv_series(ulong len, ulong n, flint_rand_t state)
{
    if (len > 10000 || n % 2 == 0)
    {
        printf("        ");
        return;
    }

    nmod_t mod;
    nmod_init(&mod, n);

    nn_ptr buf = buf_init(len, mod, state);
    nn_ptr bufr = buf_init(len, mod, state);
    nn_ptr p[NUM_SETS], res[NUM_SETS];
    for (slong j = 0; j < NUM_SETS; j++)
    {
        p[j] = buf + 8 * j + OFF(j, 0);
        res[j] = bufr + OFF(j, 1);
        if (p[j][0] == 0)
            p[j][0] = 1;
    }

    double twall;

    TIME_LEAST(twall, _nmod_poly_inv_series_basecase(res[k], p[k], len, len, mod));

    printf("%.2e", twall);

    flint_aligned_free(buf);
    flint_aligned_free(bufr);
}

void time_dot_poly_exp_series(ulong len, ulong n, flint_rand_t state)
{
    if (len > 10000 || n % 2 == 0)
    {
        printf("        ");
        return;
    }

    nmod_t mod;
    nmod_init(&mod, n);
    gr_ctx_t ctx;
    gr_ctx_init_nmod(ctx, n);
    int FLINT_SET_BUT_UNUSED(status) = GR_SUCCESS;

    nn_ptr buf = buf_init(len, mod, state);
    nn_ptr bufr = buf_init(len, mod, state);
    nn_ptr p[NUM_SETS], res[NUM_SETS];
    for (slong j = 0; j < NUM_SETS; j++)
    {
        p[j] = buf + 8 * j + OFF(j, 0);
        res[j] = bufr + OFF(j, 1);
        p[j][0] = 0;
    }

    double twall;

    TIME_LEAST(twall, status |= _gr_poly_exp_series_basecase(res[k], p[k], len, len, ctx));

    printf("%.2e", twall);

    flint_aligned_free(buf);
    flint_aligned_free(bufr);
    gr_ctx_clear(ctx);
}

/*-------------------------*/
/* indirect: mat           */
/*-------------------------*/

void time_dot_mat_mul(ulong len, ulong n, flint_rand_t state)
{
    if (len > 2000)
    {
        printf("        ");
        return;
    }

    nmod_t mod;
    nmod_init(&mod, n);

    nn_ptr buf1 = buf_init(len*len, mod, state);
    nn_ptr buf2 = buf_init(len*len, mod, state);
    nn_ptr bufr = buf_init(len*len, mod, state);
    nmod_mat_t mat1[NUM_SETS], mat2[NUM_SETS], mat[NUM_SETS];
    for (slong j = 0; j < NUM_SETS; j++)
    {
        mat_set_entries(mat1[j], buf1 + OFF(j, 0), len, len, mod);
        mat_set_entries(mat2[j], buf2 + 8 * j + OFF(j, 1), len, len, mod);
        mat_set_entries(mat[j], bufr + OFF(j, 2), len, len, mod);
    }

    double twall;

    TIME_LEAST(twall, _nmod_mat_mul_classical_op(mat[k], mat[k], mat1[k], mat2[k], 1));

    printf("%.2e", twall);

    flint_aligned_free(buf1);
    flint_aligned_free(buf2);
    flint_aligned_free(bufr);
}

void time_dot_mat_mul_vec(ulong len, ulong n, flint_rand_t state)
{
    if (len > 10000)
    {
        printf("        ");
        return;
    }

    nmod_t mod;
    nmod_init(&mod, n);

    nn_ptr bufm = buf_init(len*len, mod, state);
    nn_ptr bufv = buf_init(len, mod, state);
    nn_ptr bufu = buf_init(len, mod, state);
    nmod_mat_t mat[NUM_SETS];
    nn_ptr v[NUM_SETS], u[NUM_SETS];
    for (slong j = 0; j < NUM_SETS; j++)
    {
        mat_set_entries(mat[j], bufm + OFF(j, 0), len, len, mod);
        v[j] = bufv + 8 * j + OFF(j, 1);
        u[j] = bufu + OFF(j, 2);
    }

    double twall;

    TIME_LEAST(twall, nmod_mat_mul_nmod_vec(u[k], mat[k], v[k], len));

    printf("%.2e", twall);

    flint_aligned_free(bufm);
    flint_aligned_free(bufv);
    flint_aligned_free(bufu);
}

/* X = T^(-1) B for T lower or upper triangular of size len x len and B of
   size len x ncols; only the triangle of T is read, and its diagonal entries
   must be invertible */
static void time_dot_mat_solve(ulong len, ulong n, flint_rand_t state, int upper, slong ncols)
{
    nmod_t mod;
    nmod_init(&mod, n);

    nn_ptr buft = buf_init(len*len, mod, state);
    nn_ptr bufb = buf_init(len*ncols, mod, state);
    nn_ptr bufx = buf_init(len*ncols, mod, state);
    nmod_mat_t tri[NUM_SETS], rhs[NUM_SETS], sol[NUM_SETS];
    for (slong j = 0; j < NUM_SETS; j++)
    {
        mat_set_entries(tri[j], buft + OFF(j, 0), len, len, mod);
        mat_set_entries(rhs[j], bufb + 8 * j + OFF(j, 1), len, ncols, mod);
        mat_set_entries(sol[j], bufx + OFF(j, 2), len, ncols, mod);
        for (ulong i = 0; i < len; i++)
            if (nmod_mat_entry(tri[j], i, i) == 0)
                nmod_mat_entry(tri[j], i, i) = 1;
    }

    double twall;

    if (upper)
        TIME_LEAST(twall, nmod_mat_solve_triu_classical(sol[k], tri[k], rhs[k], 0));
    else
        TIME_LEAST(twall, nmod_mat_solve_tril_classical(sol[k], tri[k], rhs[k], 0));

    printf("%.2e", twall);

    flint_aligned_free(buft);
    flint_aligned_free(bufb);
    flint_aligned_free(bufx);
}

void time_dot_mat_solve_tril(ulong len, ulong n, flint_rand_t state)
{
    if (len > 4000 || n % 2 == 0)
    {
        printf("        ");
        return;
    }

    time_dot_mat_solve(len, n, state, 0, len);
}

void time_dot_mat_solve_tril_vec(ulong len, ulong n, flint_rand_t state)
{
    if (len > 10000 || n % 2 == 0)
    {
        printf("        ");
        return;
    }

    time_dot_mat_solve(len, n, state, 0, 1);
}

void time_dot_mat_solve_triu(ulong len, ulong n, flint_rand_t state)
{
    if (len > 4000 || n % 2 == 0)
    {
        printf("        ");
        return;
    }

    time_dot_mat_solve(len, n, state, 1, len);
}

void time_dot_mat_solve_triu_vec(ulong len, ulong n, flint_rand_t state)
{
    if (len > 10000 || n % 2 == 0)
    {
        printf("        ");
        return;
    }

    time_dot_mat_solve(len, n, state, 1, 1);
}


/*-------------------------*/
/*  main                   */
/*-------------------------*/

int main(int argc, char ** argv)
{
    flint_rand_t state;
    flint_rand_init(state);
    flint_rand_set_seed(state, time(NULL), time(NULL)+129384125L);

    if (argc > 1 && strcmp(argv[1], "-a") == 0)
    {
        aligned_only = 1;
        argv++;
        argc--;
    }

    // modulus bitsize
    const slong nbits = 14;
    const ulong bits[] = {12, 28, 30, 31, 32, 40, 50, 60, 61, 62, 63, 64, 232, 263};

    // vector lengths
    const slong nlens = 20;
    const ulong lens[] = {1, 2, 3, 4, 5, 7, 10, 15, 25, 35, 50, 100, 250, 500, 1000, 2500, 5000, 10000, 100000, 1000000};

    // bench functions
    const slong nfuns = 15;
    typedef void (*timefun) (ulong, ulong, flint_rand_t);
    const timefun funs[] = {
        time_dot,                    // 0
        time_dot_incparams,          // 1
        time_dot_rev,                // 2
        time_dot_rev_incparams,      // 3
        time_dot_ptr,                // 4
        time_dot_ptr_incparams,      // 5
        time_dot_poly_mul,           // 6
        time_dot_poly_inv_series,    // 7
        time_dot_poly_exp_series,    // 8
        time_dot_mat_mul,            // 9
        time_dot_mat_solve_tril,     // 10
        time_dot_mat_solve_triu,     // 11
        time_dot_mat_mul_vec,        // 12
        time_dot_mat_solve_tril_vec, // 13
        time_dot_mat_solve_triu_vec, // 14
    };

    const char * description[] = {
        "#0  --> vec dot               ",
        "#1  --> vec dot inc params    ",
        "#2  --> vec dot rev           ",
        "#3  --> vec dot rev inc params",
        "#4  --> vec dot ptr           ",
        "#5  --> vec dot ptr inc params",
        "#6  --> poly_mul              ",
        "#7  --> poly_inv_series       ",
        "#8  --> poly_exp_series       ",
        "#9  --> mat_mul               ",
        "#10 --> mat_solve_tril        ",
        "#11 --> mat_solve_triu        ",
        "#12 --> mat_mul_vec           ",
        "#13 --> mat_solve_tril_vec    ",
        "#14 --> mat_solve_triu_vec    "
    };

    if (argc == 1)  // show usage
    {
        printf("Usage: `%s [-a] [fun] [nbits] [len]`\n", argv[0]);
        printf("   Each argument is optional; no argument shows this help.\n");
        printf("   - -a: all operands on 64-byte boundaries (default: 0, 2, 4 or 6\n");
        printf("          words past one, in turn)\n");
        printf("   - fun: id number of the timed function (see below),\n");
        printf("          exception: fun == -1 times all available functions successively\n");
        printf("   - nbits: number of bits for the modulus, chosen as nextprime(2**(nbits-1))\n");
        printf("          exception: nbits == 232 and 263 (moduli 2**32, 2**63)\n");
        printf("   - len: length for the vector, row and column dimension for the matrices\n");
        printf("   Each time (seconds) is the least of %d timings over %d input sets.\n",
               NUM_RUNS, NUM_SETS);
        printf("\nAvailable functions:\n");
        for (slong j = 0; j < nfuns; j++)
            printf("   %s\n", description[j]);

        return 0;
    }

    printf("#warmup... ");
    for (slong i = 0; i < 10; i++)
    {
        time_dot(1000000, (UWORD(1)<<40)+5, state);
        printf(" ");
    }
    printf("\n");

    printf("#operands %s; least of %d timings over %d input sets\n",
           aligned_only ? "on 64-byte boundaries"
                        : "0, 2, 4 or 6 words past 64-byte boundaries",
           NUM_RUNS, NUM_SETS);

    if (argc == 2 && atoi(argv[1]) == -1)  // launching full suite
    {
        for (slong ifun = 0; ifun < nfuns; ifun++)
        {
            const timefun tfun = funs[ifun];

            printf("\n%s\n", description[ifun]);
            printf("#bits\\len");
            for (slong i = 0; i < nlens; i++)
                printf("%9ld", lens[i]);
            printf("\n");

            for (slong j = 0; j < nbits; j++)
            {
                const slong b = bits[j];

                printf("%-10ld", b);
                ulong n;
                if (b == 232)
                    n = UWORD(1) << 32;
                else if (b == 263)
                    n = UWORD(1) << 63;
                else
                    n = n_nextprime(UWORD(1) << (b-1), 0);
                for (slong i = 0; i < nlens; i++)
                {
                    tfun(lens[i], n, state);
                    printf(" ");
                }
                printf("\n");
            }
        }
    }
    else if (argc == 2)  // function is given
    {
        const timefun tfun = funs[atoi(argv[1])];

        printf("\n%s\n", description[atoi(argv[1])]);
        printf("#bits\\len");
        for (slong i = 0; i < nlens; i++)
            printf("%9ld", lens[i]);
        printf("\n");

        for (slong j = 0; j < nbits; j++)
        {
            const slong b = bits[j];

            printf("%-10ld", b);
            ulong n;
            if (b == 232)
                n = UWORD(1) << 32;
            else if (b == 263)
                n = UWORD(1) << 63;
            else
                n = n_nextprime(UWORD(1) << (b-1), 0);
            for (slong i = 0; i < nlens; i++)
            {
                tfun(lens[i], n, state);
                printf(" ");
            }
            printf("\n");
        }
    }
    else if (argc == 3)  // function + nbits given
    {
        const timefun tfun = funs[atoi(argv[1])];
        const slong b = atoi(argv[2]);

        printf("\n%s\n", description[atoi(argv[1])]);
        printf("#bits\\len");
        for (slong i = 0; i < nlens; i++)
            printf("%9ld", lens[i]);
        printf("\n");

        printf("%-10ld", b);
        ulong n;
        if (b == 232)
            n = UWORD(1) << 32;
        else if (b == 263)
            n = UWORD(1) << 63;
        else
            n = n_nextprime(UWORD(1) << (b-1), 0);
        for (slong i = 0; i < nlens; i++)
        {
            tfun(lens[i], n, state);
            printf(" ");
        }
        printf("\n");
    }
    else if (argc == 4)  // function + nbits + len given
    {
        const timefun tfun = funs[atoi(argv[1])];
        const slong b = atoi(argv[2]);
        const slong len = atoi(argv[3]);

        printf("\n%s\n", description[atoi(argv[1])]);
        printf("#bits\\len");
        for (slong i = 0; i < nlens; i++)
            printf("%9ld", lens[i]);
        printf("\n");

        printf("%-10ld", b);
        ulong n;
        if (b == 232)
            n = UWORD(1) << 32;
        else if (b == 263)
            n = UWORD(1) << 63;
        else
            n = n_nextprime(UWORD(1) << (b-1), 0);

        tfun(len, n, state);
        printf("\n");
    }

    flint_rand_clear(state);
    return 0;
}
