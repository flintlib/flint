/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Internal functions of the ecpp module (not part of the public interface) */

#ifndef ECPP_IMPL_H
#define ECPP_IMPL_H

#include <stdint.h>
#include <gmp.h>
#include "fmpz_types.h"
#include "longlong.h"
#include "ulong_extras/ll_mont2.h"
#include "acb_types.h"
#include "ecpp.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Internal: arithmetic modulo n *********************************************/

/*
    Residues x are stored as x 2^norm modulo the normalised d = N 2^norm, in
    n limbs, so that products use flint_mpn_mulmod_preinvn; except for an
    odd N of two limbs, where they are stored in Montgomery form x 2^128
    modulo N (with 2^64 limbs; x 2^64 with 2^32 limbs).
*/

#define ECPP_FP_MAX_LIMBS 512

typedef struct
{
    slong n;            /* number of limbs */
    nn_ptr N;           /* modulus, N[n-1] != 0 */
    nn_ptr d;           /* N 2^norm */
    nn_ptr dinv;        /* inverse of d for the preinvn functions */
    nn_ptr one;         /* 1 in this representation */
    nn_srcptr mod;      /* the modulus of the residues: d, or N (Montgomery) */
    ulong norm;
    int mont;           /* Montgomery form (n = 2, N odd) */
    ulong ninv;         /* -1/N mod 2^FLINT_BITS (Montgomery form) */
}
ecpp_fp_ctx_struct;

typedef ecpp_fp_ctx_struct ecpp_fp_ctx_t[1];

void ecpp_fp_ctx_init(ecpp_fp_ctx_t ctx, const fmpz_t N);
void ecpp_fp_ctx_clear(ecpp_fp_ctx_t ctx);

void _ecpp_fp_mul_n(nn_ptr r, nn_srcptr a, nn_srcptr b, const ecpp_fp_ctx_t ctx);
void ecpp_fp_neg(nn_ptr r, nn_srcptr a, const ecpp_fp_ctx_t ctx);

/*
    Two limbs (N of 65 to 128 bits): the operations are inlined, and the
    product is the Montgomery multiplication of ulong_extras/ll_mont2.h
    (two rounds of word-by-word reduction: 8 multiplications instead of the
    12 of the preinverted product, and about 40% faster). For these sizes
    the function call overhead is also a large part of an operation.
*/
FLINT_FORCE_INLINE void
_ecpp_fp_mul_2(nn_ptr r, nn_srcptr a, nn_srcptr b, const ecpp_fp_ctx_struct * ctx)
{
    ulong r1, r0;
    LL_MULMOD(r1, r0, a[1], a[0], b[1], b[0], ctx->N[1], ctx->N[0], ctx->ninv);
    r[0] = r0;
    r[1] = r1;
}

FLINT_FORCE_INLINE void
_ecpp_fp_add_2(nn_ptr r, nn_srcptr a, nn_srcptr b, nn_srcptr d)
{
    ulong r1, r0;
    LL_ADDMOD(r1, r0, a[1], a[0], b[1], b[0], d[1], d[0]);
    r[0] = r0;
    r[1] = r1;
}

FLINT_FORCE_INLINE void
_ecpp_fp_sub_2(nn_ptr r, nn_srcptr a, nn_srcptr b, nn_srcptr d)
{
    ulong r1, r0;
    LL_SUBMOD(r1, r0, a[1], a[0], b[1], b[0], d[1], d[0]);
    r[0] = r0;
    r[1] = r1;
}

static inline void
ecpp_fp_mul(nn_ptr r, nn_srcptr a, nn_srcptr b, const ecpp_fp_ctx_t ctx)
{
    if (ctx->mont)
        _ecpp_fp_mul_2(r, a, b, ctx);
    else
        _ecpp_fp_mul_n(r, a, b, ctx);
}

static inline void
ecpp_fp_sqr(nn_ptr r, nn_srcptr a, const ecpp_fp_ctx_t ctx)
{
    ecpp_fp_mul(r, a, a, ctx);
}

/* additive operations are inlined: they are short next to products */
static inline void
ecpp_fp_add(nn_ptr r, nn_srcptr a, nn_srcptr b, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;
    if (n == 2)
        _ecpp_fp_add_2(r, a, b, ctx->mod);
    else if (mpn_add_n(r, a, b, n) || mpn_cmp(r, ctx->d, n) >= 0)
        mpn_sub_n(r, r, ctx->d, n);
}

static inline void
ecpp_fp_dbl(nn_ptr r, nn_srcptr a, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;
    if (n == 2)
        _ecpp_fp_add_2(r, a, a, ctx->mod);
    else if (mpn_lshift(r, a, n, 1) || mpn_cmp(r, ctx->d, n) >= 0)
        mpn_sub_n(r, r, ctx->d, n);
}

static inline void
ecpp_fp_sub(nn_ptr r, nn_srcptr a, nn_srcptr b, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;
    if (n == 2)
        _ecpp_fp_sub_2(r, a, b, ctx->mod);
    else if (mpn_sub_n(r, a, b, n))
        mpn_add_n(r, r, ctx->d, n);
}
void ecpp_fp_set_fmpz(nn_ptr r, const fmpz_t x, const ecpp_fp_ctx_t ctx);
void ecpp_fp_get_fmpz(fmpz_t x, nn_srcptr a, const ecpp_fp_ctx_t ctx);
int ecpp_fp_is_zero(nn_srcptr a, const ecpp_fp_ctx_t ctx);
int ecpp_fp_equal(nn_srcptr a, nn_srcptr b, const ecpp_fp_ctx_t ctx);

/* Internal: elliptic curves over Z/NZ in Jacobian coordinates ****************/

/*
    Point (X : Y : Z) represents (X/Z^2, Y/Z^3); stored as 3 n-limb blocks.
    R = k P for the affine point P and k > 0 (returns 0 for k <= 0, or if
    the precomputation hits a non-invertible Z).
*/
int ecpp_jac_mul_fmpz(nn_ptr R, nn_srcptr Px, nn_srcptr Py, const fmpz_t k, nn_srcptr a, const ecpp_fp_ctx_t ctx);

/*
    Check the conditions of a certificate step for the curve with
    coefficient a and the affine point P = (Px, Py) (all in the ecpp_fp
    representation): Q = k P has Z coprime to N, and (q - 1) Q = -Q with the final Z
    coprime to N. Returns 1 if this holds, 0 if k P fails (Z not a unit),
    and -1 if (q - 1) Q != -Q. If Qx, Qy are non-NULL, the affine
    coordinates of Q are stored there on success.
*/
int ecpp_check_point(nn_ptr Qx, nn_ptr Qy, nn_srcptr Px, nn_srcptr Py,
    nn_srcptr a, const fmpz_t k, const fmpz_t q, const ecpp_fp_ctx_t ctx);

/* q > (n^(1/4) + 1)^2, the size condition for a step from n to q */
int ecpp_q_large_enough(const fmpz_t q, const fmpz_t n);

/* Internal: square roots of small integers modulo a probable prime **********/

/*
    A thin layer over flint_mpn_sqrtmod_preinv (whose cost, unlike that of
    plain Tonelli-Shanks, does not grow with the power of 2 dividing N - 1;
    for two limbs it uses the Montgomery arithmetic of n_ll_sqrtmod), with
    the roots checked so that a composite N cannot slip through.
*/
typedef struct
{
    fmpz_t N;
    slong n;            /* limbs of N */
    nn_ptr d;           /* N (n limbs) */
    nn_ptr dinv;        /* inverse of N 2^norm for the preinvn functions */
    flint_bitcnt_t norm;
}
ecpp_sqrt_ctx_struct;

typedef ecpp_sqrt_ctx_struct ecpp_sqrt_ctx_t[1];

/* returns 0 if N is detected to be composite */
int ecpp_sqrt_ctx_init(ecpp_sqrt_ctx_t ctx, const fmpz_t N);
void ecpp_sqrt_ctx_clear(ecpp_sqrt_ctx_t ctx);
/* returns 1 on success, 0 if x is a nonresidue or N is detected composite */
/* 1: r is a square root of x; 0: x is not a square mod N, or the root
   found is wrong (both prove N composite if x must be a square);
   -1: the algorithm failed (inconclusive) */
int ecpp_sqrt_si(fmpz_t r, slong x, const ecpp_sqrt_ctx_t ctx);
int ecpp_sqrt_fmpz(fmpz_t r, const fmpz_t x, const ecpp_sqrt_ctx_t ctx);

/* Internal: Cornacchia ******************************************************/

/* Solve 4N = t^2 + |D| v^2 given s with s^2 = D mod N. */
int ecpp_solve_norm_equation(fmpz_t t, fmpz_t v, const fmpz_t N, slong D, const fmpz_t s);

/* Internal: fundamental discriminants and prime discriminants ****************/

/* Prime discriminants -4, 8, -8, -3, 5, -7, -11, 13, ... (by |p*|) */
#define ECPP_PRIME_DISC_MAX 2048

typedef struct
{
    slong D;            /* the discriminant (fundamental, negative) */
    int nprimes;        /* number of prime discriminant factors (t) */
    uint16_t p[12];     /* indices of the prime discriminant factors */
    int h;              /* class number */
    double cost;        /* expected cost of the root finding step */
    int deg;            /* degree after the genus reduction: h / 2^(t-1) */
}
ecpp_disc_struct;

slong ecpp_prime_disc(slong i);
slong ecpp_disc_table(const ecpp_disc_struct ** tab, slong Dmax);
int ecpp_class_number(slong D);
double ecpp_root_cost_estimate(int h, int t);
double ecpp_level_cost(ulong l, int radical);
double ecpp_root_cost(int h, int t, const int * rad);

/* Internal: class groups ****************************************************/

typedef struct
{
    slong a;
    slong b;
    slong c;
}
ecpp_qf_struct;

typedef struct
{
    slong D;
    slong h;
    ecpp_qf_struct * forms;     /* reduced forms; forms[0] principal */
    slong * table;              /* hash table for lookup */
    slong table_size;
}
ecpp_clgrp_struct;

typedef ecpp_clgrp_struct ecpp_clgrp_t[1];

void ecpp_clgrp_init(ecpp_clgrp_t G, slong D);
void ecpp_clgrp_clear(ecpp_clgrp_t G);
slong ecpp_clgrp_index(const ecpp_clgrp_t G, slong a, slong b);
slong ecpp_clgrp_mul(const ecpp_clgrp_t G, slong i, slong j);
slong ecpp_clgrp_inv(const ecpp_clgrp_t G, slong i);
void ecpp_qf_reduce(ecpp_qf_struct * f);

/* u x + v y = g = gcd(x, y) for x, y >= 0 (signed wrapper of n_xgcd) */
slong ecpp_xgcd_si(slong * u, slong * v, slong x, slong y);
int ecpp_qf_genus_char(const ecpp_qf_struct * f, slong pd);

/* Internal: class invariants ************************************************/

/*
    A class invariant of "Weber type": u = zeta48^k * f_i(tau)^e where f_0 = f,
    f_1 = f_1, f_2 = f_2 are Weber's functions, or u = j (type j), or
    u = gamma2 = j^(1/3), all evaluated at the root tau0 of the principal form.
*/
#define ECPP_INV_J 0
#define ECPP_INV_GAMMA2 1
#define ECPP_INV_WEBER 2
#define ECPP_INV_GAMMA3 3

typedef struct
{
    int type;
    int i;          /* Weber function index */
    int e;          /* exponent */
    int k;          /* root of unity exponent (zeta48^k) */
    int sqrtD;      /* multiply by sqrt(D) */
}
ecpp_invariant_struct;

void ecpp_invariant_choose(ecpp_invariant_struct * inv, slong D);
void ecpp_invariant_conjugate(int * fi, int * zk, const ecpp_invariant_struct * inv,
    const ecpp_qf_struct * f, slong D);
void ecpp_invariant_eval(acb_t res, const ecpp_invariant_struct * inv,
    const ecpp_qf_struct * f, slong D, slong prec);
double ecpp_invariant_height_factor(const ecpp_invariant_struct * inv);
/* given a root u of the class polynomial mod N, compute j(u) mod N; 0 on failure */
int ecpp_invariant_to_j(fmpz_t j, const fmpz_t u, const ecpp_invariant_struct * inv, slong D, const fmpz_t N);

/* Internal: class field towers **********************************************/

/*
    Exact data describing the Hilbert class field (via the class invariant)
    as a tower: genus field (handled through square roots of prime
    discriminants), followed by relative extensions of prime degree.
*/
typedef struct
{
    slong D;
    ecpp_invariant_struct inv;
    slong h;
    int t;                  /* number of prime discriminant factors */
    slong pd[12];           /* the prime discriminants dividing D */
    slong ngenus;           /* 2^(t-1) */
    int nlevels;            /* number of prime degree levels */
    int deg[64];            /* degrees of the levels */
    /*
        For level i (0 <= i < nlevels) the polynomial is monic of degree
        deg[i]; its deg[i] low coefficients are elements of the field at
        level i, each given by a node: a node at level 0 holds the
        coordinates (times 2^t, integers) on the basis e_S of the real
        genus field, a node at level i > 0 holds deg[i - 1] nodes of level
        i - 1 (Hecke representation). Everything is stored contiguously in
        data. If nlevels = 0, data holds the level 0 node of u itself.
    */
    fmpz * data;
    slong data_len;
    slong * sub;            /* the subsets S (bit masks), ngenus of them */
    /*
        For levels of prime degree l in [ECPP_RADICAL_MIN_DEG,
        ECPP_RADICAL_MAX_DEG], data + rad_offset[i] holds (l - 1)^2 nodes of
        level i describing the Lagrange resolvents (see tower.c); otherwise
        rad_offset[i] = -1.
    */
    slong rad_offset[64];
    int radicals;           /* whether radical data was computed */
}
ecpp_tower_struct;

typedef ecpp_tower_struct ecpp_tower_t[1];

#define ECPP_RADICAL_MIN_DEG 5
#define ECPP_RADICAL_MAX_DEG 23

void ecpp_tower_init(ecpp_tower_t T);
void ecpp_tower_clear(ecpp_tower_t T);
int ecpp_tower_compute(ecpp_tower_t T, slong D, int radicals);
const ecpp_tower_struct * ecpp_tower_cached(slong D, int radicals);
/* whether the tower of D is in this thread's cache */
int ecpp_tower_is_cached(slong D);

/*
    Solving levels by radicals needs the tower at a much higher precision
    (the Lagrange resolvents raised to the power l), which only pays off
    for large n: radicals are used from this size on.
*/
FLINT_DLL extern slong ecpp_radical_min_bits;

/*
    Find a root mod N of the class polynomial using the tower and the given
    square roots of the prime discriminants. Returns 1 on success.
*/
int ecpp_tower_root(fmpz_t u, const ecpp_tower_struct * T, const fmpz * sqrtpd,
    const fmpz_t N, flint_rand_t state);

/* Internal: l-th roots in F_N^* and in the norm one torus of F_(N^2) ********/

typedef struct
{
    const fmpz * N;
    const fmpz * s;     /* F_(N^2) = F_N(w), w^2 = s (torus only) */
    int torus;          /* 0: F_N^*, 1: norm one torus of F_(N^2) */
}
ecpp_grp_struct;

void ecpp_fq2_mul(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    const fmpz_t y0, const fmpz_t y1, const fmpz_t s, const fmpz_t N);
void ecpp_fq2_pow(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    const fmpz_t e, const fmpz_t s, const fmpz_t N);
int ecpp_grp_nonpower(fmpz_t g0, fmpz_t g1, fmpz_t h0, fmpz_t h1, ulong l,
    const ecpp_grp_struct * G);
int ecpp_grp_root(fmpz_t u0, fmpz_t u1, const fmpz_t A0, const fmpz_t A1,
    ulong l, const fmpz_t g0, const fmpz_t g1, const ecpp_grp_struct * G);
int ecpp_fq2_root(fmpz_t u0, fmpz_t u1, const fmpz_t A0, const fmpz_t A1, ulong l,
    const fmpz_t g0, const fmpz_t g1, const fmpz_t s, const fmpz_t N);
/*
    The l-th roots (Pohlig-Hellman in the l-Sylow subgroup of F_N^* or of
    the norm one torus) cost O(v^2) group operations for v = v_l(N - 1),
    respectively v_l(N + 1); they are only used for v <= ECPP_ROOT_MAX_VAL
    (roots are found by splitting otherwise), so that numbers like
    k 3^m + 1 do not make the root finding slow. ecpp_grp_valuation returns
    min(v, ECPP_ROOT_MAX_VAL + 1).
*/
#define ECPP_ROOT_MAX_VAL 32
slong ecpp_grp_valuation(const fmpz_t N, ulong l, int torus);

int ecpp_nonresidue(fmpz_t s, const fmpz_t N);

/* Internal: root finding mod a probable prime *******************************/

int ecpp_poly_find_root(fmpz_t r, const fmpz * poly, slong len, const fmpz_t N,
    flint_rand_t state);

/* Internal: sieving of candidate orders ************************************/

typedef struct
{
    ulong B;
    slong nprimes;
    slong nchunks;
    ulong * primes;
    ulong * pinv;
    ulong * plim;
    ulong * chunk;          /* normalized chunk products */
    ulong * chunk_inv;
    int * chunk_norm;
    slong * chunk_start;
}
ecpp_sieve_struct;

typedef ecpp_sieve_struct ecpp_sieve_t[1];

void ecpp_sieve_init(ecpp_sieve_t S, ulong B);
void ecpp_sieve_clear(ecpp_sieve_t S);
void ecpp_sieve_residues(ulong * res, const fmpz_t x, const ecpp_sieve_t S);
void ecpp_sieve_remove(fmpz_t m, fmpz_t s, const ulong * mres, const ecpp_sieve_t S);
void ecpp_sieve_sub(ulong * res, const ulong * a, const ulong * b, const ecpp_sieve_t S);
void ecpp_sieve_add(ulong * res, const ulong * a, const ulong * b, const ecpp_sieve_t S);
void ecpp_sieve_residues_range(ulong * res, const fmpz_t x, const ecpp_sieve_t S, slong c0, slong c1);
void ecpp_sieve_remove_range(fmpz_t m, fmpz_t s, const ulong * mres, const ecpp_sieve_t S, slong c0, slong c1);
void ecpp_sieve_sub_range(ulong * res, const ulong * a, const ulong * b, const ecpp_sieve_t S, slong c0, slong c1);
void ecpp_sieve_add_range(ulong * res, const ulong * a, const ulong * b, const ecpp_sieve_t S, slong c0, slong c1);
slong ecpp_sieve_chunks_below(const ecpp_sieve_t S, ulong B1);

/*
    Smooth parts of many integers at once (Bernstein's batch method): P is
    the product of all primes <= B; s[i] is the largest divisor of m[i]
    composed of primes <= B.
*/
typedef struct
{
    ulong B;
    fmpz_t P;
}
ecpp_smooth_struct;

typedef ecpp_smooth_struct ecpp_smooth_t[1];

void ecpp_smooth_init(ecpp_smooth_t S, ulong B);
void ecpp_smooth_clear(ecpp_smooth_t S);
void ecpp_smooth_parts(fmpz * s, const fmpz * m, slong k, const ecpp_smooth_t S);

/* the down-run uses batch smoothness from this size on (tuning, tests) */
FLINT_DLL extern slong ecpp_smooth_batch_bits;

/* Internal: result of a step of the down-run ********************************/

typedef struct
{
    fmpz_t n;
    fmpz_t m;
    fmpz_t q;
    slong D;
    int nprimes;
    slong pd[12];           /* prime discriminants dividing D */
    fmpz sqrtpd[12];        /* their square roots mod n */
    int radicals;           /* use radicals in the tower of D */
}
ecpp_down_struct;

void ecpp_down_init(ecpp_down_struct * d);
void ecpp_down_clear(ecpp_down_struct * d);

/* Internal: the main steps **************************************************/

/* BPSW probable prime test (exact for one limb, and for two limbs below 2^81) */
int ecpp_is_probabprime(const fmpz_t q);

/* returns 1 on success, 0 if n is found composite, -1 on failure */
int ecpp_down_step(ecpp_down_struct * res, const fmpz_t n, int effort,
    const fmpz * exclude, slong nexclude, flint_rand_t state);
/* returns 1 on success, 0 on failure */
int ecpp_up_step(ecpp_step_struct * s, const ecpp_down_struct * d, flint_rand_t state);

FLINT_DLL extern int ecpp_verbose;

/* profiling counters (only updated when ecpp_verbose is set) */
typedef struct
{
    double down, sqrt, corn, sieve, prp, up, tower, root, point;
    slong nsqrt, ncorn, nsieve, nprp, nsteps;
    double root_deg[64];
    slong root_cnt[64];
    slong nradical, nradical_fail;
}
ecpp_profile_struct;

FLINT_DLL extern ecpp_profile_struct ecpp_profile;
double ecpp_wall_time(void);

#ifdef __cplusplus
}
#endif

#endif
