/*
    Copyright (C) 2022 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef FFT_SMALL_H
#define FFT_SMALL_H

#include "longlong.h"

/* alignment for transform data buffers */
#define FLINT_FFT_SMALL_ALIGNMENT 4096

/* Upper bound, in bytes, on the transform storage a single transformed
   ring or context may plan for (its expected number of simultaneously
   live elements times the per-element data size). Constructors decline
   above the bound so drivers fall back to slower algorithms rather than
   exhaust memory; mutable for tuning. A future FLINT-wide project may
   replace this with allocation-failure interception. */
FLINT_DLL extern ulong flint_fft_small_max_transformed_ring_size;

#if FLINT_HAVE_FFT_SMALL

#include "machine_vectors.h"

#if FLINT_USES_PTHREAD
# include <pthread.h>
# include <stdatomic.h>
#endif

#define LG_BLK_SZ 8
#define BLK_SZ 256

#ifdef __cplusplus
extern "C" {
#endif

/* Check that a modulus n satisfies the assumptions for mulmod
   documented in machine_vectors.h */
int fft_small_mulmod_satisfies_bounds(ulong n);

/* Whether a transform of the given depth can be run directly modulo n,
   rather than through several of the fixed primes: n has to be small enough
   for the double arithmetic, and n - 1 divisible by 2^depth for a primitive
   root of that order to exist. Primality of n is assumed, not checked. */
int fft_small_prime_supports_depth(ulong n, ulong depth);

/* Whether the products modulo n with operands of length up to bn and a
   transform of length 2^depth are computed modulo n itself, without CRT:
   bn >= 100, n of at least 20 bits, fft_small_prime_supports_depth and n
   prime (the last prime and the last composite seen are cached). */
int _nmod_poly_should_directly_fft(ulong bn, ulong depth, ulong n);

FLINT_FORCE_INLINE ulong n_pow2(int k)
{
    return UWORD(1) << k;
}

FLINT_FORCE_INLINE ulong n_min(ulong a, ulong b)
{
    return FLINT_MIN(a, b);
}

FLINT_FORCE_INLINE ulong n_max(ulong a, ulong b)
{
    return FLINT_MAX(a, b);
}

FLINT_FORCE_INLINE ulong n_cdiv(ulong a, ulong b)
{
    /* not technically correct because the addition can overflow */
    return (a + b - 1)/b;
}

FLINT_FORCE_INLINE ulong n_round_up(ulong a, ulong b)
{
    return n_cdiv(a, b)*b;
}

FLINT_FORCE_INLINE ulong n_round_down(ulong a, ulong b)
{
    return a/b*b;
}

/* 0 -> 0, 1 -> 1, [2,3] -> 3, [4,7] -> 7, [8,15] -> 15, ... */
FLINT_FORCE_INLINE ulong n_next_pow2m1(ulong a)
{
    a |= a >> 1;
    a |= a >> 2;
    a |= a >> 4;
    a |= a >> 8;
    a |= a >> 16;
#if FLINT64
    a |= a >> 32;
#endif
    return a;
}

FLINT_FORCE_INLINE ulong n_leading_zeros(ulong x) {
    return x == 0 ? FLINT_BITS : flint_clz(x);
}

FLINT_FORCE_INLINE ulong n_trailing_zeros(ulong x) {
    return x == 0 ? FLINT_BITS : flint_ctz(x);
}

FLINT_FORCE_INLINE ulong n_nbits(ulong x) {
    return FLINT_BIT_COUNT(x);
}

FLINT_FORCE_INLINE ulong n_nbits_nz(ulong x) {
    FLINT_ASSERT(x != 0);
    return (flint_clz(x)^(FLINT_BITS-1)) + 1;
}

FLINT_FORCE_INLINE ulong n_clog2(ulong x) {
    return (x <= 2) ? (x == 2) : FLINT_BITS - flint_clz(x - 1);
}

/* floor(log2(x)) for x >= 1, and 0 for x == 0 */
FLINT_FORCE_INLINE ulong n_flog2(ulong x) {
    return (x <= 1) ? 0 : FLINT_BITS - 1 - flint_clz(x);
}

FLINT_FORCE_INLINE slong z_min(slong a, slong b) {return FLINT_MIN(a, b);}

FLINT_FORCE_INLINE slong z_max(slong a, slong b) {return FLINT_MAX(a, b);}

int fft_small_mulmod_satisfies_bounds(ulong n);

/*
    Let `e(theta) = exp(2*pi*i*theta)`, let `++` denotes concatenation, and `*`
    denotes pointwise multiplication.
    Consider an infinite sequence `w` of complex numbers defined as follows.

        w_0 = {1}
        w_i = w_{i-1} ++ e(2^-i) * w_{i-1}

    For example

        w_1 = {1, -1}
        w_2 = {1, -1, i, -i}
        w_3 = {1, -1, i, -i, e(1/8), e(5/8), e(3/8), e(7/8)}

    Note that the `2i+1`-th element of `w` is the negation of the `2i`-th element,
    so we only need to store every other element of `w`. Specific elements of `w`
    can be directly accessed with `sd_fft_ctx_w`.

    In actual implementation, we work modulo a prime `p` such that `p-1` has
    high, but finite, 2-valuation. Most of the calculation works there as well,
    except the sequence `w` cannot be infinite.

    The twiddle factors are split across SD_FFT_CTX_W2TAB_SIZE tables:

        [0] = {e(0)}                                original index 0
        [1] = {e(1/4)}                              original index 1
        [2] = {e(1/8), e(3/8)}                      original index 2,3
        [3] = {e(1/16), e(5/16), e(3/16), e(7/16)}  original index 4,5,6,7
        ...

    The unallocated ones start out as NULL, and once they are filled in, they
    never have to move. This simplifies thread safe enlargement but complicates
    random access into the original table. If j is the index into the original
    table, the new indices are

        [j_bits][j_r]  where j_bits = nbits(j), j_r = j - 2^(j_bits-1)

    with the special case j_bits = j_r = 0 for j = 0.
    Up to the first SD_FFT_CTX_W2TAB_INIT tables are stored consecutively to ease
    the lookup of small indices, which must currently be at least max(4,
    LG_BLK_SZ).
*/

/* for the fft look up of powers of w */
#define SET_J_BITS_AND_J_R(j_bits, j_r, j) \
do { \
    if (j == 0) \
    { \
        j_bits = 0; \
        j_r = 0; \
    } \
    else \
    { \
        j_bits = n_nbits_nz(j); \
        j_r = j - n_pow2(j_bits - 1); \
    } \
} while (0)

/* for the ifft look up of powers of w^-1: the remainder has to be flipped */
#define SET_J_BITS_AND_J_MR(j_bits, j_mr, j) \
do { \
    if (j == 0) \
    { \
        j_bits = 0; \
        j_mr = 0; \
    } \
    else \
    { \
        j_bits = n_nbits_nz(j); \
        j_mr = n_pow2(j_bits) - 1 - j; \
    } \
} while (0)


#define SD_FFT_CTX_W2TAB_INIT 12
#define SD_FFT_CTX_W2TAB_SIZE 40

/*
    This context is the one expected to sit in a global position.
    One container of this context is the thread_local storage for mpn_ctx_t.
    See sd_fft_ctx_init_prime for the meaning of each field.
*/
typedef struct {
    double p;   /* the FFT prime */
    double pinv;
    nmod_t mod;
    ulong primitive_2power_root; /* primitive 2^v-th root, v = valuation(p - 1, 2) */
#if FLINT_USES_PTHREAD
    _Atomic(unsigned int) w2tab_depth;
#else
    unsigned int w2tab_depth;
#endif
    double* w2tab[SD_FFT_CTX_W2TAB_SIZE];
    /* see above for the layout of w2tab. Each entry is an integer
       in the range [-p/2, p/2]. */
#if FLINT_USES_PTHREAD
    pthread_mutex_t mutex;
#endif
} sd_fft_ctx_struct;

typedef sd_fft_ctx_struct sd_fft_ctx_t[1];

FLINT_FORCE_INLINE ulong sd_fft_ctx_blk_offset(ulong I)
{
    return I << LG_BLK_SZ;
}

FLINT_FORCE_INLINE ulong sd_fft_ctx_data_size(ulong L)
{
    return n_pow2(L);
}

/* Return the address of block `I` in `d`, where each block has `BLK_SZ` entries. */
FLINT_FORCE_INLINE double* sd_fft_ctx_blk_index(double* d, ulong I)
{
    return d + sd_fft_ctx_blk_offset(I);
}

/*
location of the bit-reversed eval:
    with out_data = fft(in_data) of length 2^L, then
    eval_poly(in_data, sd_fft_ctx_w(Q, i)) = out_data[sd_fft_ctx_trunc_index(L, i)]
*/
FLINT_FORCE_INLINE ulong sd_fft_ctx_trunc_index(ulong L, ulong i)
{
    /* 4x4 transposed blocks in basecases if depth >= 4 */
    if (L >= 4)
        i = (i&(-16)) | ((i>>2)&3) | ((i&3)<<2);
    return i;
}

/* sd_fft.c */
void sd_fft_trunc(sd_fft_ctx_t Q, double* d, ulong L, ulong itrunc, ulong otrunc);

/* sd_ifft.c */
void sd_ifft_trunc(sd_fft_ctx_t Q, double* d, ulong L, ulong trunc);

/* sd_fft_tr.c */
void sd_fft_trunc_tr(sd_fft_ctx_t Q, double* d, ulong L, ulong itrunc, ulong otrunc);

/* sd_ifft_tr.c */
void sd_ifft_trunc_tr(sd_fft_ctx_t Q, double* d, ulong L, ulong trunc);

/* sd_fft_ctx.c */
void sd_fft_ctx_clear(sd_fft_ctx_t Q);
void sd_fft_ctx_init_prime(sd_fft_ctx_t Q, ulong pp);
void sd_fft_ctx_fit_depth_with_lock(sd_fft_ctx_t Q, ulong k);

FLINT_FORCE_INLINE void sd_fft_ctx_fit_depth(sd_fft_ctx_t Q, ulong depth)
{
#if FLINT_USES_PTHREAD
    /* acquire pairs with the store in sd_fft_ctx_fit_depth_with_lock: a
       thread that sees the new depth also sees the tables w2tab[k] filled
       before it (a relaxed load does not order them on weak-memory
       machines such as AArch64) */
    ulong tdepth = (ulong)atomic_load_explicit(&Q->w2tab_depth, memory_order_acquire);
#else
    ulong tdepth = (ulong)Q->w2tab_depth;
#endif
    if (FLINT_UNLIKELY(tdepth < depth))
        sd_fft_ctx_fit_depth_with_lock(Q, depth);
}

void sd_fft_ctx_point_mul(const sd_fft_ctx_t Q,
                            double* a, const double* b, ulong m_, ulong depth);
void sd_fft_ctx_point_sqr(const sd_fft_ctx_t Q,
                            double* a, ulong m_, ulong depth);


/*
    The bit reversed table is
        w = {e(0), e(1/2), e(1/4), e(3/4), e(1/8), e(5/8), e(3/8), e(7/8), ...}
    Only the terms of even index are explicitly stored, and they are split
    among several tables.
    The recursive definition of the infinite sequence `w` can be found above.
*/

/* look up w[2*j] */
FLINT_FORCE_INLINE double sd_fft_ctx_w2(const sd_fft_ctx_t Q, ulong j)
{
    ulong j_bits, j_r;
    SET_J_BITS_AND_J_R(j_bits, j_r, j);
    return Q->w2tab[j_bits][j_r];
}

/* look up -w[2*j]^-1 */
FLINT_FORCE_INLINE double sd_fft_ctx_w2inv(const sd_fft_ctx_t Q, ulong j)
{
    ulong j_bits, j_mr;
    SET_J_BITS_AND_J_MR(j_bits, j_mr, j);
    return (j == 0) ? -1.0 : Q->w2tab[j_bits][j_mr];
}

/* look up w[j]. Definition of w above */
FLINT_FORCE_INLINE double sd_fft_ctx_w(const sd_fft_ctx_t Q, ulong j)
{
    double r = sd_fft_ctx_w2(Q, j/2);
    return (j&1) ? -r : r;
}

typedef struct {
    ulong prime;
    ulong coeff_len;
    ulong nprimes;
    ulong* data;
} crt_data_struct;

typedef crt_data_struct crt_data_t[1];

void crt_data_init(crt_data_t C, ulong prime, ulong coeff_len, ulong nprimes);

void crt_data_clear(crt_data_t C);

/* return mpn of length C->coeff_len */
FLINT_FORCE_INLINE ulong* crt_data_co_prime(const crt_data_t C, ulong i)
{
    FLINT_ASSERT(i < C->nprimes);
    return C->data + i*C->coeff_len;
}

FLINT_FORCE_INLINE ulong* _crt_data_co_prime(const crt_data_t C, ulong i, ulong n)
{
    FLINT_ASSERT(i < C->nprimes);
    FLINT_ASSERT(n == C->coeff_len);
    return C->data + i*n;
}

/* return mpn of length C->coeff_len */
FLINT_FORCE_INLINE ulong* crt_data_prod_primes(const crt_data_t C)
{
    return C->data + C->nprimes*C->coeff_len;
}

/* the reduction of co_prime mod the i^th prime */
FLINT_FORCE_INLINE ulong* crt_data_co_prime_red(const crt_data_t C, ulong i)
{
    FLINT_ASSERT(i < C->nprimes);
    return C->data + C->nprimes*C->coeff_len + C->coeff_len + i;
}


typedef void (*to_ffts_func)(
    sd_fft_ctx_struct* Qffts, double* d, ulong dstride,
    const ulong* a_, ulong an_, ulong atrunc,
    const vec4d* two_pow,
    ulong start_easy, ulong stop_easy,
    ulong start_hard, ulong stop_hard);

typedef struct {
    ulong np;
    ulong bits;
    ulong bn_bound;
    to_ffts_func to_ffts;
} profile_entry_struct;

typedef profile_entry_struct profile_entry_t[1];

#define MPN_CTX_NCRTS 8
#define MAX_NPROFILES 20
#define VEC_SZ 4

/*
    The tables for powers of two each have this fixed length. This has to go up
    linearly with the max number of primes MPN_CTX_NCRTS involved in chinese
    remaindering. This length is checked with asserts in the code.
*/
#define MPN_CTX_TWO_POWER_TAB_SIZE 256

typedef struct {
    sd_fft_ctx_struct ffts[MPN_CTX_NCRTS];
    crt_data_struct crts[MPN_CTX_NCRTS];

    /*
        For each table of tables of powers of two, the whole collection is held
        in one big buffer and the table is an array of pointer into it.
    */
    vec4d* vec_two_pow_tab[(MPN_CTX_NCRTS + VEC_SZ - 1)/VEC_SZ];
    vec4d* vec_two_pow_buffer;
    double* slow_two_pow_tab[MPN_CTX_NCRTS];
    double* slow_two_pow_buffer;

    profile_entry_struct profiles[MAX_NPROFILES];
    ulong profiles_size;
    /* scratch buffer and its reservation state; the contract is with
       the mpn_ctx_fit_buffer declarations below. reserved_head and
       reserved_tail are zero when no reservation is live. */
    void* buffer;
    ulong reserved_head;
    ulong reserved_tail;
    ulong buffer_alloc;
    /* secondary scratch, serving requests that exceed the reserved head
       while a reservation is live; unused otherwise */
    void* spill;
    ulong spill_alloc;

    /* constants of the two-prime pipeline: inv(p1) mod p2 with 2^-d
       folded in per depth, 2^-d mod p1, and the exact bit size of
       p1*p2 for the chunk-size bound */
    ulong np2_s1[32];       /* 2^-d mod p1 */
    ulong np2_s2[32];       /* 2^-d mod p2 */
    ulong np2_ip1;          /* inv(p1) mod p2 */
    ulong np2_prodbits;     /* floor(log2(p1*p2)) */
} mpn_ctx_struct;

typedef mpn_ctx_struct mpn_ctx_t[1];

void _convert_block(ulong* Xs, sd_fft_ctx_struct* Rffts, double* d, ulong dstride, ulong np, ulong Iv);
void _convert_block_1_mod(ulong* Xs, sd_fft_ctx_struct* Rffts, double* d, ulong dstride, ulong I, double p2, double p2inv);
ulong flint_mpn_nbits(const ulong* a, ulong an);
int flint_mpn_cmp_ui_2exp(const ulong* a, ulong an, ulong b, ulong e);
unsigned char flint_mpn_add_inplace_c(ulong* z, ulong zn, ulong* a, ulong an, unsigned char cf);


void mpn_ctx_init(mpn_ctx_t R, ulong p);
void mpn_ctx_clear(mpn_ctx_t R);
/* The context's scratch buffer.

   mpn_ctx_fit_buffer(R, n) returns at least n bytes of scratch, growing
   the buffer geometrically when needed. It is one region: a request may
   reallocate it, invalidating every pointer handed out before, so at
   most one request is outstanding at a time and a returned pointer is
   valid only until the next request. Callers never free what they are
   given. The buffer persists with the context, which is thread-local
   under get_default_mpn_ctx, so a warm thread pays no allocation.

   mpn_ctx_fit_buffer_reserve(R, head, tail) pins the buffer: it is
   grown once to hold head + tail bytes, and the returned tail region
   keeps its address until mpn_ctx_fit_buffer_release. While the
   reservation is live the buffer can neither grow nor move, so
   mpn_ctx_fit_buffer serves requests of up to head bytes from the
   buffer itself and anything larger from a secondary buffer kept in
   the context under the same contract. Like any growth, reserving
   invalidates a fit_buffer pointer still outstanding.

   A reservation is meant for a caller that is the only user of
   fft_small on its thread while it holds one. The gr transformed-mpn
   ring is such a caller: it reserves at construction, performs only
   ring operations, and releases at destruction, so in normal use the
   secondary buffer is never touched. It exists so that an interleaved
   multiplication -- reference arithmetic in a test, or an external
   holder of a ring context across unrelated work -- is served
   correctly rather than aborted; that is a guarantee, not a fast path.

   One reservation at a time: a second requester receives NULL and
   provides its own storage. A stack of regions would be possible --
   release would have to be last-in-first-out or carry an ownership
   token, and no region could grow while any is live -- but no current
   caller needs it. */
void* mpn_ctx_fit_buffer(mpn_ctx_t R, ulong n);
void * mpn_ctx_fit_buffer_reserve(mpn_ctx_t R, ulong head, ulong tail);
void mpn_ctx_fit_buffer_release(mpn_ctx_t R);
void mpn_ctx_mpn_mul(mpn_ctx_t R, ulong* z, const ulong* a, ulong an, const ulong* b, ulong bn);

/* The two-prime version is preferred below this threshold.
   Note: this is accurate for high products on Zen 3; it could be doubled
   for full products. */
#define FLINT_MPN_MUL_NP2_MAX_AN 40000

/* two-prime pipeline for the Toom boundary; an >= bn >= 1 */
void _mpn_ctx_mpn_mul_np2(mpn_ctx_t R, nn_ptr z, nn_srcptr a, ulong an,
                    nn_srcptr b, ulong bn);
/* low zh limbs of a*b, exact */
void _mpn_ctx_mpn_mullow_np2(mpn_ctx_t R, nn_ptr z, ulong zh,
                    nn_srcptr a, ulong an, nn_srcptr b, ulong bn);
/* limbs [zl, zh): exact for zl = 0, lower approximation otherwise */
void _mpn_ctx_mpn_mul_window_np2(mpn_ctx_t R, nn_ptr z, ulong zl,
                    ulong zh, nn_srcptr a, ulong an, nn_srcptr b, ulong bn);
/* the same window with its lowest nlow limbs diverted to zlow */
void _mpn_ctx_mpn_mul_window_np2_split(mpn_ctx_t R, nn_ptr z, nn_ptr zlow,
                    ulong nlow, ulong zl, ulong zh, nn_srcptr a, ulong an,
                    nn_srcptr b, ulong bn);
/* Garner + register-window recomposition of two-prime lanes; see the
   definition for the contract. depth == UWORD_MAX means the lanes are
   already plain residues. */
/* destructive on d0, d1 */
void _fft_small_np2_crt_recompose(const mpn_ctx_struct * R, nn_ptr z,
                    ulong zl, ulong zh, double * d0, double * d1,
                    ulong nchunks, ulong navail8, ulong bits,
                    ulong depth);
void _fft_small_np2_crt_recompose_split(const mpn_ctx_struct * R, nn_ptr z,
                    nn_ptr zlow, ulong nlow, ulong zl, ulong zh,
                    double * d0, double * d1, ulong nchunks,
                    ulong navail8, ulong bits, ulong depth);
int _fft_small_np2_choose(const mpn_ctx_struct * R, ulong an, ulong bn,
                    ulong len_bound, ulong * bits, ulong * depth);
void _fft_small_np2_pack(double * d, double * d2, nn_srcptr x, ulong xn,
                    ulong len, ulong itrunc, ulong bits);

void _mpn_ctx_mpn_mul_range(mpn_ctx_t R, ulong* z, ulong lo, ulong hi, const ulong* a, ulong an, const ulong* b, ulong bn);
/* The window [lo, hi) with its lowest nlow limbs written to zlow and the
   remaining hi - lo - nlow limbs to z: the guard limbs of a high product
   land in a separate buffer, the output in place. */
void _mpn_ctx_mpn_mul_range_split(mpn_ctx_t R, ulong* z, ulong* zlow, ulong nlow, ulong lo, ulong hi, const ulong* a, ulong an, const ulong* b, ulong bn);

/* ------------------------------------------------------------------------ */
/* FFT plans and transformed operands                                       */
/* ------------------------------------------------------------------------ */

/*
    A plan fixes everything two operands must agree on in order to be
    combined pointwise in transform space: the set of CRT primes
    (np primes starting at index offset, or a direct single-prime FFT
    modulo a user prime), the transform depth 2^depth, and the coefficient
    bound the parameters were selected for. It also carries the output
    window [zl, zh) of a length zn convolution for the operation currently
    being performed, where ztrunc is the fft truncation length (equal to
    2^depth when the wraparound trick computes a cyclic convolution).

    The output coefficients (including any pointwise accumulation done in
    transform space) must be bounded by bound_c * 2^bound_e; np is selected
    such that the product of the primes exceeds this bound, or the tighter
    one of _fft_small_plan_set_bound_reduced.

    Forward transforms are unnormalized; the normalization factors
    m[i] = (cop_i * 2^depth)^-1 mod p_i are folded in exactly once per
    pointwise product, as sd_fft_ctx_point_mul does today.
*/
typedef struct
{
    mpn_ctx_struct * R;

    /* CRT configuration */
    ulong np;
    ulong offset;
    sd_fft_ctx_struct * ffts;   /* R->ffts, or direct_fft below */
    crt_data_struct * crts;     /* R->crts */
    sd_fft_ctx_struct * direct_fft;     /* owned, if use_direct_fft is set */
    int use_direct_fft;

    /* transform geometry */
    ulong depth;
    ulong stride;               /* n_round_up(2^depth, 128) */

    /* window of the current operation */
    ulong zl;
    ulong zh;
    ulong zn;
    ulong ztrunc;

    /* output coefficient bound bound_c * 2^bound_e */
    ulong bound_c;
    ulong bound_e;
    ulong bits;     /* mpn plans: chunk size of the bit packing; 0 otherwise */
    int sign;

    /* normalization factors, indexed 0 <= i < np */
    ulong m[MPN_CTX_NCRTS];
} fft_small_plan_struct;

typedef fft_small_plan_struct fft_small_plan_t[1];

/*
    Truncation granularity follows the plan's depth: whole blocks at block
    depths, the full (short) transform length below one block, where
    sd_fft_trunc dispatches to the register basecases.
    _fft_small_len_trunc is the anticipated granularity for a length before
    any plan exists, _fft_small_op_trunc the one a given plan imposes.
*/
#define _fft_small_len_trunc(x) \
    ((n_clog2(x) < LG_BLK_SZ) ? n_pow2(n_max((ulong) 4, n_clog2(x))) \
                              : n_round_up((x), BLK_SZ))
#define _fft_small_op_trunc(x, Pln) \
    (((Pln)->depth < LG_BLK_SZ) ? n_pow2((Pln)->depth) \
                                : n_round_up((x), BLK_SZ))

/* Select np and offset such that prod_primes(np) >= c * 2^e, considering
   only the primes ffts[i] for i < np_max. Returns 0 on failure. */
int _fft_small_plan_set_bound(fft_small_plan_t P, ulong c, ulong e, ulong np_max);

/* Same for sums of at most len_bound products of two entries in [0, mod.n]
   (mod.n included), at most len_bound * mod.n^2: this can take a prime less
   than c = len_bound, e = 2*NMOD_BITS(mod), which are the bound_c and bound_e
   stored in P. */
int _fft_small_plan_set_bound_reduced(fft_small_plan_t P, ulong len_bound, nmod_t mod);

/* Choose depth and ztrunc for the output window [zl, zh) of a length zn
   convolution whose operand truncation lengths are at most xtrunc_max. */
/* min_depth: LG_BLK_SZ for plans whose conversions are block
   structured (the chunked mpn import and export), 4 where the conversions
   handle short transforms (see also next function for nmod) */
void _fft_small_plan_set_window(fft_small_plan_t P,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max, ulong min_depth);

/* Same as _fft_small_plan_set_window with min_depth = 4,
   but without the headroom above zn which the signed exports
   of the mpn plans need and the nmod exports do not. */
void _fft_small_plan_set_window_nmod(fft_small_plan_t P,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max);

/* Same, but with the depth of P fixed. Returns 0 if the window needs a
   transform longer than 2^depth. */
int _fft_small_plan_fit_window(fft_small_plan_t P,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max, ulong min_depth);

/* Compute stride and the normalization factors m[]. Requires the CRT
   configuration and the depth to be set. */
void _fft_small_plan_set_normalizers(fft_small_plan_t P);

/*
    Plan for computing the window [zl, zh) of a convolution of length zn
    over Z/mod.n, where at most len_bound coefficient products, each of
    absolute value less than 2^prod_bits, accumulate onto a single output
    coefficient before reduction mod mod.n. prod_bits = 0 is for the products
    of two entries in [0, mod.n], for which the bound is that of
    _fft_small_plan_set_bound_reduced, tighter than with 2*modbits. For an
    ordinary multiplication of lengths an and bn this means
    len_bound = min(an, bn) (any upper bound such as bn works) and
    prod_bits = 0; a bilinear accumulation of K products computed in
    transform space (e.g. matrix multiplication with inner dimension K)
    passes len_bound = K*min(an, bn), and unreduced inputs can be accounted
    for through prod_bits.

    xtrunc_max is an upper bound for the operand truncation lengths
    (n_round_up(max operand length, BLK_SZ)) and direct_len gates the
    direct FFT branch (pass the length that should be compared against the
    direct FFT cutoff, or 0 to disable the branch).
*/
int fft_small_plan_init_nmod(fft_small_plan_t P, mpn_ctx_t R,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max,
                    ulong len_bound, ulong prod_bits, nmod_t mod,
                    ulong direct_len);

/* Plan for cyclic convolutions modulo x^N - 1, N = 2^depth, writing the
   output coefficients [0, zh). len_bound, prod_bits and direct_len as
   above (a full cyclic convolution accumulates up to N products, so an
   ordinary multiplication passes len_bound = min(an, bn, N)). */
int fft_small_plan_init_nmod_cyclic(fft_small_plan_t P, mpn_ctx_t R,
                    ulong depth, ulong zh,
                    ulong len_bound, ulong prod_bits, nmod_t mod,
                    ulong direct_len);

/* Plan for transforms of nonnegative integers of at most an_max and
   bn_max limbs, with prod_of_primes large enough for len_bound
   accumulated products in transform space. Returns 0 if no admissible
   prime count and chunk size exist. */
/* len_bound counts accumulated elementary products; is_signed adds
   the spare factor of two the centered signed exports require, after
   the pipeline dispatch has keyed on the accumulation count alone,
   so a two-term signed dot product (complex multiplication, 2 x 2
   matrix multiplication) reaches the two-prime plans. */
int fft_small_plan_init_mpn(fft_small_plan_t P, mpn_ctx_t R,
                    ulong an_max, ulong bn_max, ulong len_bound,
                    int is_signed);

/* plan constructor with a selectable prime regime, for profiling and
   test code: np = 0 makes the automatic choice (the same as
   fft_small_plan_init_mpn), np = 2 forces the two-prime geometry
   (failing when its exactness bound or size range cannot be met),
   and any other value forces the wide selection */
int fft_small_plan_init_mpn_np(fft_small_plan_t P, mpn_ctx_t R,
                    ulong an_max, ulong bn_max, ulong len_bound,
                    int is_signed, ulong np);

/* Plan for products of nonnegative integers of at most *nn limbs reduced
   mod 2^(FLINT_BITS * *nn) - 1, rounding *nn up to the nearest length
   admitting an exact chunk splitting (written back). Returns 0 if none
   exists. fft_small_export_mpn yields a nonnegative representative;
   see plan.c for its size bound and the caller-side fold. */
int fft_small_plan_init_mpn_cyclic(fft_small_plan_t P, mpn_ctx_t R,
                    ulong * nn, ulong len_bound);

/* A context made for a direct transform modulo a prime is kept in the
   thread for its next plan modulo this prime; flint_cleanup frees it. */
void fft_small_plan_clear(fft_small_plan_t P);

/*
    A transformed operand: the forward transforms of one operand modulo
    each of the np primes of a plan, stored in the same layout as the
    scratch buffers of the fused multiplication drivers (np per-prime
    buffers of stride doubles each, in sd_fft block order).

    An operand is only compatible with plans agreeing with the
    np/offset/depth/stride fields it was created with, which is checked
    with asserts. domain distinguishes unnormalized forward transforms
    (PRIMAL) from pointwise products carrying one normalization factor
    (PRODUCT); the two must not be mixed linearly.
*/

#define FFT_SMALL_OP_PRIMAL 0
#define FFT_SMALL_OP_PRODUCT 1

typedef struct
{
    double * data;
    ulong stride;
    ulong np;
    ulong offset;
    ulong depth;
    ulong itrunc;
    int domain;
    int owns_data;
} fft_small_op_struct;

typedef fft_small_op_struct fft_small_op_t[1];

void fft_small_op_init(fft_small_op_t X, const fft_small_plan_t P);
void fft_small_op_init_borrowed(fft_small_op_t X, const fft_small_plan_t P,
                    double * data);
ulong fft_small_op_sizeof_data(const fft_small_plan_t P);
void fft_small_op_clear(fft_small_op_t X);

/* pointwise operations; Z may alias A (and B where it makes sense) */
void fft_small_op_mul(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P);
void fft_small_op_sqr(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_plan_t P);
void fft_small_op_addmul(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P);
void fft_small_op_submul(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P);
/* Z +/-= A*A: the B = A cases of the two above, reading one operand
   stream instead of two */
void fft_small_op_addsqr(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_plan_t P);
void fft_small_op_subsqr(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_plan_t P);
void fft_small_op_add(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P);
void fft_small_op_sub(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P);
void fft_small_op_neg(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_plan_t P);

/* inverse transform in place (normalization was already applied by the
   pointwise stage) */
void fft_small_ifft(fft_small_op_t X, const fft_small_plan_t P);

/*
    Shared machinery of the mpn drivers on transformed operands (the
    complex products below and the gr transformed-mpn ring).

    Window plans. fft_small_plan_init_mpn_window is fft_small_plan_init_mpn
    for products of which only the limbs [lo, hi) are needed: only the
    chunk coefficients that can reach those limbs are reconstructed, and
    when a power of two 2^d at least the operand lengths and the highest
    such coefficient exists with the coefficients past 2^d aliasing onto
    ones below the lowest, the transforms are cyclic of length 2^d. The
    slots below the lowest needed coefficient are then not exact values;
    exports must read windows inside [lo, hi). lo = 0 and hi at least
    the product length give the ordinary plan.
    fft_small_plan_mpn_nslots is the number of slots the inverse
    transform computes for operands of at most an_max and bn_max limbs.
*/
int fft_small_plan_init_mpn_window(fft_small_plan_t P, mpn_ctx_t R,
                    ulong an_max, ulong bn_max, ulong len_bound,
                    int is_signed, ulong lo, ulong hi);
ulong fft_small_plan_mpn_nslots(const fft_small_plan_t P, ulong an_max,
                    ulong bn_max);
/* whether the plan's transforms are cyclic (slots alias) */
int fft_small_plan_is_cyclic(const fft_small_plan_t P);

/* limbs the reconstruction of nslots slots writes: signed (centered
   lifts) and unsigned with up to len_bound accumulated products per
   slot; exports into shorter windows stage through scratch */
ulong fft_small_export_mpn_signed_limbs(const fft_small_plan_t P,
                    ulong nslots);
ulong fft_small_export_mpn_limbs(const fft_small_plan_t P,
                    ulong len_bound, ulong nslots);

/* inverse transform of the first itrunc slots in place, threaded over
   the primes; scale (if not NULL) holds per-prime normalizers deferred
   past the pointwise stage, applied after the inverse transform; the
   slots [itrunc, clear_to) are zeroed for exports reading whole chunks
   past the transformed range */
void fft_small_ifft_trunc(fft_small_op_t X, ulong itrunc, ulong clear_to,
                    const ulong * scale, const fft_small_plan_t P);

/*
    Operand storage pools: a block of equal slabs for operand data
    (fft_small_op_init_borrowed) plus an optional staging region for
    conversions, taken from the calling thread's mpn_ctx buffer by a
    reservation (FFT_SMALL_OP_POOL_RESERVE) and/or allocated
    (FFT_SMALL_OP_POOL_ALLOC). Take and give are thread safe, so a pool
    may serve several threads; a reserved pool must be cleared on the
    thread that created it, after every slab has been given back. Take
    returns NULL when no slab is free; callers then allocate.

    Scratch for conversions comes from the staging region when it is
    free and large enough, else from a free slab when use_slabs is set,
    else from a plain allocation; every request is independent, so
    concurrent conversions are safe.
*/
#define FFT_SMALL_OP_POOL_RESERVE 1
#define FFT_SMALL_OP_POOL_ALLOC 2

typedef struct
{
    mpn_ctx_struct * R;         /* holder of the reservation, or NULL */
    char * base;                /* the slabs, then the staging region */
    ulong slab_size;
    slong count;
    slong * free_slots;
    slong navail;
    char * stage;
    ulong stage_size;
    int stage_busy;
    int allocated;              /* base was allocated, not reserved */
#if FLINT_USES_PTHREAD
    pthread_mutex_t mutex;
#endif
} fft_small_op_pool_struct;

typedef fft_small_op_pool_struct fft_small_op_pool_t[1];

void fft_small_op_pool_init(fft_small_op_pool_t pool);
int fft_small_op_pool_fit(fft_small_op_pool_t pool, mpn_ctx_t R,
                    ulong slab_size, slong count, ulong stage_bytes,
                    int flags);
void fft_small_op_pool_clear(fft_small_op_pool_t pool);
double * fft_small_op_pool_take(fft_small_op_pool_t pool);
void fft_small_op_pool_give(fft_small_op_pool_t pool, double * d);
int fft_small_op_pool_owns(const fft_small_op_pool_t pool, const void * d);
ulong * fft_small_op_pool_scratch_take(fft_small_op_pool_t pool,
                    ulong limbs, int use_slabs);
void fft_small_op_pool_scratch_give(fft_small_op_pool_t pool, ulong * t);

/*
    Staged conversion out. A value whose reconstruction needs 'need'
    limbs is exported into a caller window of zn limbs directly when the
    window is wide enough, and otherwise into pool scratch (pool may be
    NULL: plain allocation) and copied out. _begin returns where to
    export; after the export the caller may adjust the value there, and
    _end(len) with its normalized length copies it out, zero pads the
    window and returns 0 when it does not fit (the window is then
    undefined).
*/
ulong * fft_small_stage_begin(ulong * z, ulong zn, ulong need,
                    fft_small_op_pool_struct * pool, int use_slabs);
int fft_small_stage_end(ulong * z, ulong zn, ulong * buf, ulong len,
                    fft_small_op_pool_struct * pool);

/* forward transform of (a, an) reading it zero-padded to length itrunc,
   with fft truncation P->ztrunc */
void fft_small_fft_nmod(fft_small_op_t X, const ulong* a, ulong an,
                    ulong itrunc, nmod_t mod, const fft_small_plan_t P);

/* Transposes of fft_small_fft_nmod and fft_small_ifft, for the transposed
    convolutions (see sd_fft_tr.c and sd_ifft_tr.c) */
void fft_small_ifft_tr_nmod(fft_small_op_t X, const ulong* a, ulong an,
                    nmod_t mod, const fft_small_plan_t P);
void fft_small_fft_tr(fft_small_op_t X, ulong itrunc, const fft_small_plan_t P);

/* forward transform of the integer (a, an), with fft truncation P->ztrunc */
void fft_small_fft_mpn(fft_small_op_t X, const ulong* a, ulong an,
                    const fft_small_plan_t P);
/* the same with the transforms truncated to the first otrunc points
   (otrunc <= P->ztrunc, a multiple of the block size or P->ztrunc),
   for products of at most otrunc slots */
void _fft_small_fft_mpn_trunc(fft_small_op_t X, const ulong* a, ulong an,
                    ulong otrunc, const fft_small_plan_t P);
/* chinese remaindering restricted to the window [zl, zh), which must lie
   inside [P->zl, P->zh); z receives zh - zl coefficients */
void fft_small_export_nmod_range(ulong* z, const fft_small_op_t X,
                    ulong zl, ulong zh, nmod_t mod, const fft_small_plan_t P);

/* Write the low zn limbs of the accumulated integer to z. The true value
   is reduced mod 2^(FLINT_BITS*zn) if it does not fit. */
/* The signed exports reconstruct slot values centered to
   (-P/2, P/2] for the product P of the plan's primes: callers must
   keep true slot values inside that range, one spare factor of two
   against the unsigned exactness bound, e.g. by doubling len_bound
   at plan creation.
   The mpn exports (signed and unsigned) may overwrite the transform data
   of X (they do for two-prime plans), so X is not const; copy X first if
   the transform is needed afterwards. */
void fft_small_export_mpn_signed(ulong* z, ulong zn, int * sign,
                    fft_small_op_t X, ulong nslots,
                    const fft_small_plan_t P);
void fft_small_export_mpn_signed_trunc(ulong* z, ulong zn, int * sign,
                    fft_small_op_t X, ulong nslots, ulong lo_limbs,
                    const fft_small_plan_t P);
/* the two's-complement residue of the signed reconstruction mod
   2^(FLINT_BITS * zn), reading only the slots below limb zn; the value
   need not fit */
void fft_small_export_mpn_signed_low(ulong* z, ulong zn,
                    fft_small_op_t X, ulong nslots,
                    const fft_small_plan_t P);
/* limbs [lo_limbs, lo_limbs + zn) of the two's-complement sum of the
   slots that can reach them, reading only the slots below limb
   lo_limbs + zn; the value need not fit. Exact for lo_limbs = 0;
   otherwise the dropped low slots perturb the lowest limb as in the
   truncated export */
void fft_small_export_mpn_signed_window(ulong* z, ulong zn,
                    fft_small_op_t X, ulong nslots, ulong lo_limbs,
                    const fft_small_plan_t P);

/*
    Complex products of signed integers: (ar + i ai)(br + i bi), each part
    a magnitude of the given length (zero parts allowed) and a sign bit.

    mulmid/sqrmid write the limbs [lo, hi) of the real and imaginary parts
    as two's-complement windows of hi - lo limbs, within one unit of
    floor(x / B^lo) for each exact part x and exact for lo = 0 (the
    residues mod B^hi); the value need not fit.

    mul/sqr write magnitudes and signed lengths of the limbs [lo, hi):
    zr and zi must have hi - lo limbs, which must hold the parts shifted
    right by lo limbs; exact for lo = 0, and otherwise within (-1.5, +0.5)
    units of the lowest limb of the exact value (the truncated export).

    All share one engine: a window plan (cyclic when the window allows),
    the transforms of the nonzero parts only (an operand with one nonzero
    part is transformed once for both outputs), the bilinear combinations
    with their signs formed in transform space, and one export per output
    part. Return 0 if no plan exists.
*/
int _fft_small_mpn_mulmid_complex(nn_ptr zr, nn_ptr zi, slong lo, slong hi,
    nn_srcptr ar, slong arn, int ar_sgn,
    nn_srcptr ai, slong ain, int ai_sgn,
    nn_srcptr br, slong brn, int br_sgn,
    nn_srcptr bi, slong bin, int bi_sgn);
int _fft_small_mpn_sqrmid_complex(nn_ptr zr, nn_ptr zi, slong lo, slong hi,
    nn_srcptr ar, slong arn, int ar_sgn,
    nn_srcptr ai, slong ain, int ai_sgn);
int _fft_small_mpn_mul_complex(nn_ptr zr, slong * zr_len,
    nn_ptr zi, slong * zi_len, slong lo, slong hi,
    nn_srcptr ar, slong arn, int ar_sgn,
    nn_srcptr ai, slong ain, int ai_sgn,
    nn_srcptr br, slong brn, int br_sgn,
    nn_srcptr bi, slong bin, int bi_sgn);
int _fft_small_mpn_sqr_complex(nn_ptr zr, slong * zr_len,
    nn_ptr zi, slong * zi_len, slong lo, slong hi,
    nn_srcptr ar, slong arn, int ar_sgn,
    nn_srcptr ai, slong ain, int ai_sgn);
/* destroys the transform data of X for two-prime plans (see above) */
void fft_small_export_mpn(ulong* z, ulong zn, fft_small_op_t X,
                    const fft_small_plan_t P);

/* z1 = a x (an + xn limbs) and z2 = b x (bn + xn limbs), the transform
   of x shared (three forward and two inverse transforms), in the
   two-prime geometry up to FLINT_MPN_MUL_NP2_MAX_AN limbs and the wide
   geometry above; all lengths positive. z1 may overlap a and x but not
   b; z2 may overlap any input but not z1. See also flint_mpn_mul_shared,
   which chooses between this and two products. */
void _fft_small_mpn_mul_shared(nn_ptr z1, nn_srcptr a, ulong an,
                    nn_ptr z2, nn_srcptr b, ulong bn,
                    nn_srcptr x, ulong xn);

/* Products z = x y (xn + yn limbs) by a fixed operand x whose transform
   is computed once at init, for partners y of 1 to yn_max limbs: in
   the two-prime geometry up to FLINT_MPN_MUL_NP2_MAX_AN limbs, in the
   wide geometry above (as the multiplication driver chooses). _size
   gives the doubles of storage the transform needs; init uses the
   storage given, or allocates when it is NULL. z may overlap y. The
   transform is read only: products may run on several threads. */
typedef struct
{
    double * d;         /* the transform of x, per prime the first
                           xstride points (those any product reads) */
    ulong xstride;
    ulong xn;
    ulong yn_max;
    ulong bits;
    ulong depth;
    int owns;
    int wide;
    fft_small_plan_struct P[1];     /* wide: the plan */
}
fft_small_mpn_mul_precomp_struct;

typedef fft_small_mpn_mul_precomp_struct fft_small_mpn_mul_precomp_t[1];

ulong _fft_small_mpn_mul_precomp_size(ulong xn, ulong yn_max);
void _fft_small_mpn_mul_precomp_init(fft_small_mpn_mul_precomp_t P,
                    nn_srcptr x, ulong xn, ulong yn_max, double * storage);
void _fft_small_mpn_mul_precomp_clear(fft_small_mpn_mul_precomp_t P);
void _fft_small_mpn_mul_precomp(nn_ptr z, const fft_small_mpn_mul_precomp_t P,
                    nn_srcptr y, ulong yn);

/* chinese remaindering of an inverse-transformed operand into the output
   window [P->zl, P->zh) */
void fft_small_export_nmod(ulong* z, const fft_small_op_t X, nmod_t mod,
                    const fft_small_plan_t P);

/* ------------------------------------------------------------------------ */
/* Generic two-stage convolution engine                                     */
/* ------------------------------------------------------------------------ */

/*
    The engine runs the fused per-prime pipeline shared by the fft_small
    multiplication drivers: for each prime, convert and forward-transform
    the operands, multiply pointwise with the normalization factor folded
    in, and inverse-transform (stage 1, parallelized over the primes, with
    an optional nested worker transforming b concurrently with a); then
    chinese remainder blocks of output coefficients into the destination
    (stage 2, parallelized over output ranges).

    The coefficient-type specific parts enter through mod_fn (conversion
    of an operand into a per-prime double buffer), crt_fn (chinese
    remaindering of an output range, called once per range so that np can
    be specialized at compile time by the callers), and a tuning table of
    threshold predicates, so that each type keeps its separately tuned
    thresholds.
*/

typedef void (*fft_small_mod_func)(double* xbuf, ulong xtrunc,
    const void* x, ulong xn, slong xaux,
    const sd_fft_ctx_struct* fft, const void* params);

/* Per-range output slots for crt_fn (e.g. carries of a digit
   representation), consumed by an optional serial pass after stage 2. */
#define FFT_SMALL_CRT_LOCAL 4

typedef struct
{
    ulong stop_zi;
    ulong local[FFT_SMALL_CRT_LOCAL];
} fft_small_crt_range_struct;

typedef void (*fft_small_crt_func)(void* z, ulong zl,
    ulong zi_start, ulong zi_stop,
    sd_fft_ctx_struct* Rffts, double* d, ulong dstride,
    crt_data_struct* Rcrts, ulong min_an_bn, ulong* local,
    const void* params);

typedef void (*fft_small_s2_finish_func)(void* z, ulong zl, ulong zh,
    fft_small_crt_range_struct* ranges, ulong nranges, const void* params);

typedef struct
{
    ulong (*s1_threads)(ulong np, ulong tune_n);
    int (*s1_b_worker)(ulong np, ulong tune_n, int squaring);
    int (*s2_rethread)(ulong np, ulong zn);   /* may be NULL */
} fft_small_conv_tuning;

typedef struct
{
    const void* a; ulong an; slong aaux; ulong atrunc;
    const void* b; ulong bn; slong baux; ulong btrunc;
    const double* bfft;         /* if != NULL, b is already transformed
                                   (np buffers of stride bfft_stride) and
                                   b/bn/baux/btrunc are ignored */
    ulong bfft_stride;
    int squaring;
    int transposed;             /* if 1, compute the transpose, with
                                   respect to a, of the multiplication by
                                   b: a is converted at full length ztrunc
                                   and sent through sd_ifft_trunc_tr, the
                                   pointwise product is unchanged, and
                                   sd_fft_trunc_tr with output truncation
                                   atrunc replaces sd_ifft_trunc. See
                                   _nmod_poly_mul_tr_mpn_ctx.
                                   If 2, the same with a precomputed:
                                   bfft holds the images of a through
                                   sd_ifft_trunc_tr (a/an/aaux are
                                   ignored) and b is converted and
                                   transformed in the working buffer.
                                   See _nmod_poly_mul_tr_precomp */
    ulong tune_n;               /* size fed to the tuning predicates */
    ulong min_an_bn;            /* bound on the number of products
                                   accumulating on one output coefficient */
    fft_small_mod_func mod_fn;
    fft_small_crt_func crt_fn;
    fft_small_s2_finish_func s2_finish;   /* may be NULL; called serially
                                             after stage 2 with the range
                                             boundaries and crt_fn's
                                             per-range local outputs */
    const void* params;
    const fft_small_conv_tuning* tuning;
} fft_small_conv_arg_struct;

void _fft_small_conv(void* z, const fft_small_plan_t P,
                    const fft_small_conv_arg_struct* A);

/* coefficients [zl, zh) of the product of (a, an) and (b, bn) */
void _nmod_poly_mul_mid_mpn_ctx(
    ulong* z, ulong zl, ulong zh,
    const ulong* a, ulong an,
    const ulong* b, ulong bn,
    nmod_t mod,
    mpn_ctx_t R);

/* transposed product: z[j] = sum_i a[i] * v[i + j], 0 <= j < zn */
void _nmod_poly_mul_tr_mpn_ctx(
    ulong* z, ulong zn,
    const ulong* a, ulong an,
    const ulong* v, ulong vn,
    nmod_t mod,
    mpn_ctx_t R);

void _nmod_poly_mul_tr_default_mpn_ctx(
    nn_ptr z, slong zn,
    nn_srcptr a, slong an,
    nn_srcptr v, slong vn,
    nmod_t mod);

void _nmod_poly_divrem_mpn_ctx(
    ulong* q,
    ulong* r,
    const ulong* a, ulong an,
    const ulong* b, ulong bn,
    nmod_t mod,
    mpn_ctx_t R);

void _nmod_poly_mul_mid_classical(
    ulong* z, slong zl, slong zh,
    const ulong* a, slong an,
    const ulong* b, slong bn,
    nmod_t mod);

void _nmod_poly_mul_mid(
    ulong* z, slong zl, slong zh,
    const ulong* a, slong an,
    const ulong* b, slong bn,
    nmod_t mod);

/* tagged -> modules can point to it without fft_small.h */
typedef struct mul_precomp_struct {
    fft_small_plan_struct P[1];
    fft_small_op_struct bfft[1];
    ulong bn;
    ulong btrunc;
    int transposed;     /* made by _mul_precomp_init_tr */
} mul_precomp_struct;

int _mul_precomp_init(
    mul_precomp_struct* M,
    const ulong * b, ulong bn, ulong btrunc,
    ulong depth, ulong len_bound, ulong direct_len,
    nmod_t mod,
    mpn_ctx_t R);

int _mul_precomp_init_tr(
    mul_precomp_struct* M,
    const ulong * v, ulong vn,
    ulong len_bound, ulong direct_len,
    nmod_t mod,
    mpn_ctx_t R);

FLINT_FORCE_INLINE void _mul_precomp_clear(mul_precomp_struct* M)
{
    fft_small_op_clear(M->bfft);
    fft_small_plan_clear(M->P);
}

int _nmod_poly_mul_mid_precomp(
    ulong* z, ulong zl, ulong zh,
    const ulong* a, ulong an,
    const mul_precomp_struct* M,
    nmod_t mod,
    mpn_ctx_t R);

int _nmod_poly_mul_tr_precomp(
    ulong* z, ulong zn,
    const ulong* r, ulong rn,
    const mul_precomp_struct* M,
    nmod_t mod,
    mpn_ctx_t R);

typedef struct {
    mul_precomp_struct quo_maker[1];
    mul_precomp_struct rem_maker[1];
} nmod_poly_divrem_precomp_struct;

FLINT_FORCE_INLINE void _nmod_poly_divrem_precomp_clear(nmod_poly_divrem_precomp_struct* M)
{
    _mul_precomp_clear(M->quo_maker);
    _mul_precomp_clear(M->rem_maker);
}

void _nmod_poly_divrem_precomp_init(
    nmod_poly_divrem_precomp_struct* M,
    const ulong* b, ulong bn,
    ulong Bn,
    nmod_t mod,
    mpn_ctx_t R);


int _nmod_poly_divrem_precomp(
    ulong* q,
    ulong* r,
    const ulong* a, ulong an,
    nmod_poly_divrem_precomp_struct* M,
    nmod_t mod,
    mpn_ctx_t R);

mpn_ctx_struct * get_default_mpn_ctx(void);

void mpn_mul_default_mpn_ctx(nn_ptr r1, nn_srcptr i1, slong n1, nn_srcptr i2, slong n2);
void _nmod_poly_mul_mid_default_mpn_ctx(nn_ptr res, slong zl, slong zh, nn_srcptr a, slong an, nn_srcptr b, slong bn, nmod_t mod);


int _fmpz_poly_mul_mid_mpn_ctx(
    fmpz * z, ulong zl, ulong zh,
    const fmpz * a, ulong an,
    const fmpz * b, ulong bn,
    mpn_ctx_t R);

int _fmpz_poly_mul_mid_default_mpn_ctx(
    fmpz * z, slong zl, slong zh,
    const fmpz * a, slong an,
    const fmpz * b, slong bn);


/* negacyclic pointwise engine (negacyclic.c) */
typedef void (*from_ffts_func)(
    ulong* z, ulong lo, ulong hi, ulong c_lo, ulong clen,
    sd_fft_ctx_struct* Rffts, double* d, ulong dstride,
    crt_data_struct* Rcrts,
    ulong bits,
    ulong start_easy, ulong stop_easy,
    ulong* overhang, ulong* boundbuf);

to_ffts_func _mpn_ctx_to_ffts_func(ulong np, ulong bits);
from_ffts_func _mpn_ctx_from_ffts_func(ulong np);

typedef struct sd_fft_mpn_mulmod_2expp1_scratch_struct
{
    double * buf;      /* transform buffers, 2 np data blocks */
    nn_ptr w;          /* recomposition window */
    double * digs;     /* digit doubles for b <= 50, else NULL */
} sd_fft_mpn_mulmod_2expp1_scratch_struct;

typedef sd_fft_mpn_mulmod_2expp1_scratch_struct sd_fft_mpn_mulmod_2expp1_scratch_t[1];

typedef struct sd_fft_mpn_mulmod_2expp1_ctx_struct
{
    slong N, b, m, depth, np;
    nn_ptr biaspoly;     /* precomputed bias polynomial (np == 4) */
    slong whi;           /* recomposition limb count (np == 4) */
    ulong biasres[8];    /* bias mod p_k */
    ulong p[8];
    nmod_t mod[8];
    double * tw[8];      /* w^i, twisted input scale */
    double * itw[8];     /* w^-i * m^-1, output scale */
    slong * crt2;        /* scratch: two-prime corrections */
    fmpz_t Pbig, Phalf;
    mpn_ctx_struct * R;
    slong dsz;
} sd_fft_mpn_mulmod_2expp1_ctx_struct;

typedef sd_fft_mpn_mulmod_2expp1_ctx_struct sd_fft_mpn_mulmod_2expp1_ctx_t[1];

slong sd_fft_mpn_mulmod_2expp1_choose_np(mpn_ctx_struct * R, slong b, slong depth);
void sd_fft_mpn_mulmod_2expp1_ctx_init(sd_fft_mpn_mulmod_2expp1_ctx_struct * C,
            mpn_ctx_struct * R, slong N, slong m);
void sd_fft_mpn_mulmod_2expp1_ctx_clear(sd_fft_mpn_mulmod_2expp1_ctx_struct * C);
void sd_fft_mpn_mulmod_2expp1(sd_fft_mpn_mulmod_2expp1_ctx_struct * C, nn_ptr z, nn_srcptr x,
            nn_srcptr y, sd_fft_mpn_mulmod_2expp1_scratch_struct * S);
/* staged variant: F (transformed_size doubles) caches one operand's
   transform for reuse across mul_cached calls; the cached operand
   corresponds to y of the one-shot function */
slong sd_fft_mpn_mulmod_2expp1_transformed_size(
            const sd_fft_mpn_mulmod_2expp1_ctx_struct * C);
void sd_fft_mpn_mulmod_2expp1_transform(sd_fft_mpn_mulmod_2expp1_ctx_struct * C,
            double * F, nn_srcptr y,
            sd_fft_mpn_mulmod_2expp1_scratch_struct * S);
void sd_fft_mpn_mulmod_2expp1_mul_cached(sd_fft_mpn_mulmod_2expp1_ctx_struct * C,
            nn_ptr z, nn_srcptr x, const double * F,
            sd_fft_mpn_mulmod_2expp1_scratch_struct * S);

void sd_fft_mpn_mulmod_2expp1_scratch_init(sd_fft_mpn_mulmod_2expp1_scratch_struct * S,
            const sd_fft_mpn_mulmod_2expp1_ctx_struct * C);
void sd_fft_mpn_mulmod_2expp1_scratch_clear(sd_fft_mpn_mulmod_2expp1_scratch_struct * S);

#ifdef __cplusplus
}
#endif

#endif /* FLINT_HAVE_FFT_SMALL */

#endif
