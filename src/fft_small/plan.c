/*
    Copyright (C) 2022 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpn_extras.h"
#include "ulong_extras.h"
#include "nmod.h"
#include "fft_small.h"
#include "fft_small/impl.h"

int _fft_small_plan_set_bound(fft_small_plan_t P, ulong c, ulong e, ulong np_max)
{
    mpn_ctx_struct * R = P->R;
    ulong np;

    P->bound_c = c;
    P->bound_e = e;

    for (np = 1; ; np++)
    {
        if (np > np_max)
            return 0;

        if (flint_mpn_cmp_ui_2exp(crt_data_prod_primes(R->crts + np - 1),
              R->crts[np - 1].coeff_len, c, e) >= 0)
        {
            break;
        }
    }

    P->np = np;
    P->offset = 0;
    P->ffts = R->ffts;
    P->crts = R->crts;
    P->use_direct_fft = 0;

    return 1;
}

/*
    With b the bit size of n, s = max(b - 16, 0), t = floor((n - 1) / 2^s) + 1:
    n <= t 2^s, so the sums are at most len_bound n^2 <= (len_bound t^2) 2^(2s).
    Since n - 1 < 2^b, t <= 2^16 and t^2 fits in a limb. The bound is nearly
    exact: t 2^s < n + 2^s <= n (1 + 2^-15), so that the length where a prime
    is added is less than the one for len_bound n^2 by at most a factor 1 - 2^-14.

    The product of the primes has to be larger than the sums, which reach
    len_bound n^2 for entries equal to n. It is, for n > 1 (modulo 1, all is 0):
    it is at least c 2^(2s), and these are not equal, since a product of
    distinct odd primes is odd and squarefree, while c 2^(2s) is even if s > 0
    and is a multiple of n^2 if s = 0.
*/
int _fft_small_plan_set_bound_reduced(fft_small_plan_t P, ulong len_bound,
                    nmod_t mod)
{
    ulong b = NMOD_BITS(mod);
    ulong s = (b > 16) ? b - 16 : 0;
    ulong t = ((mod.n - 1) >> s) + 1;
    ulong hi, c;
    int success;

    umul_ppmm(hi, c, len_bound, t * t);

    if (hi == 0)
        success = _fft_small_plan_set_bound(P, c, 2 * s, MPN_CTX_NCRTS);
    else
        success = _fft_small_plan_set_bound(P, len_bound, 2 * b, MPN_CTX_NCRTS);

    /* the conversions out read bound_c as a number of products */
    P->bound_c = len_bound;
    P->bound_e = 2 * b;

    return success;
}

/* as _fft_small_plan_set_window, taking the transform length at least
   zn + headroom when there is no wraparound */
static void _fft_small_plan_set_window_headroom(fft_small_plan_t P,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max,
                    ulong min_depth, ulong headroom)
{
    ulong ztrunc, depth, i;

    FLINT_ASSERT(zl < zh);
    FLINT_ASSERT(zh <= zn);

    /*
        if there is a power of two 2^d between zh and zn with good wrap around
            i.e. max(operand lengths, zh) <= 2^d <= zn with zn - 2^d <= zl
        then use d as the depth, otherwise the usual with no wrap around.
        Truncation granularity is one block at block depths and the
        transform length itself below one block, where sd_fft_trunc
        dispatches to the register basecases. */
    depth = n_flog2(zn);
    i = n_pow2(depth);
    if (xtrunc_max <= i && zh <= i && i <= zn && zn <= zl + i)
    {
        depth = n_max(depth, min_depth);
        /* if the floor raised the depth, the transform length grows
           with it; the wraparound conditions are monotone in i, so
           they continue to hold */
        ztrunc = n_pow2(depth);
    }
    else
    {
        depth = n_max(min_depth, n_clog2(zn + headroom));
        ztrunc = (depth < LG_BLK_SZ) ? n_pow2(depth)
                                     : n_round_up(zn, BLK_SZ);
    }

    P->zl = zl;
    P->zh = zh;
    P->zn = zn;
    P->ztrunc = ztrunc;
    P->depth = depth;
    P->bits = 0;
}

void _fft_small_plan_set_window(fft_small_plan_t P,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max,
                    ulong min_depth)
{
    /* the small headroom above zn covers the signed
       representation's bias digits, which span a few chunks past
       the product and were absorbed by block rounding before */
    _fft_small_plan_set_window_headroom(P, zl, zh, zn, xtrunc_max,
                                        min_depth, 4);
}

/* the nmod exports read no coefficient beyond zn, so they need no
   headroom, which would double the transform length when zn is within 4
   below a power of two (as for products of two operands of length 2^k);
   the nmod conversions are per-coefficient and handle short transforms,
   and the register basecases serve depths from 4 */
void _fft_small_plan_set_window_nmod(fft_small_plan_t P,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max)
{
    _fft_small_plan_set_window_headroom(P, zl, zh, zn, xtrunc_max, 4, 0);
}

int _fft_small_plan_fit_window(fft_small_plan_t P,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max,
                    ulong min_depth)
{
    ulong N = n_pow2(P->depth);
    ulong ztrunc;

    FLINT_ASSERT(zl < zh);
    FLINT_ASSERT(zh <= zn);

    /* a fixed depth below the conversions' floor cannot serve */
    if (P->depth < min_depth)
        return 0;

    if (xtrunc_max <= N && zh <= N && N <= zn && zn <= zl + N)
    {
        /* cyclic: the wrapped coefficients land below zl */
        ztrunc = N;
    }
    else if (zn <= N)
    {
        /* the whole product fits; below LG_BLK_SZ the transform is not
           truncated (and N is not a multiple of BLK_SZ) */
        ztrunc = (P->depth < LG_BLK_SZ) ? N : n_round_up(zn, BLK_SZ);
    }
    else
    {
        return 0;
    }

    P->zl = zl;
    P->zh = zh;
    P->zn = zn;
    P->ztrunc = ztrunc;

    return 1;
}

void _fft_small_plan_set_normalizers(fft_small_plan_t P)
{
    ulong i, m, cop;
    ulong np = P->np;
    ulong depth = P->depth;

    /* slabs padded to whole blocks: block-granular readers read a
       full block and discard beyond the emitted range; op init zeroes
       the pad. No cost at block depths. */
    P->stride = n_round_up(sd_fft_ctx_data_size(depth), BLK_SZ);

    for (i = 0; i < np; i++)
    {
        ulong ioff = i + P->offset;
        sd_fft_ctx_struct* Q = P->ffts + ioff;

        cop = np == 1 ? 1 : *crt_data_co_prime_red(P->crts + np - 1, ioff);
        NMOD_RED2(m, cop >> (FLINT_BITS - depth), cop << depth, Q->mod);
        m = nmod_inv(m, Q->mod);

        P->m[i] = m;
    }
}

/*
    Plan for mpn (integer) operands: choose a prime count np in [4, 8]
    (the range the mpn chinese remaindering implements) and an even chunk
    size `bits` with

        len_bound * ceil(FLINT_BITS*min(an_max, bn_max)/bits) * 2^(2*bits)
            <= prod_of_primes(np),

    i.e. enough room for len_bound products accumulated in transform
    space, maximizing bits for each np and choosing np by the same
    transform-cost heuristic np*depth*ztrunc the multiplication driver
    scores profiles with. The geometry is the full product of the
    maximal operand lengths; zl/zh/zn are in coefficient units and are
    not consulted by fft_small_export_mpn, which windows in limbs.
*/
static int _plan_init_mpn_np2(fft_small_plan_t P, mpn_ctx_t R,
                    ulong an_max, ulong bn_max, ulong len_bound);

static int
_plan_init_mpn_wide(fft_small_plan_t P, mpn_ctx_t R,
                    ulong an_max, ulong bn_max, ulong len_bound)
{
    ulong np, best_np = 0, best_bits = 0;
    ulong min_bn = FLINT_MIN(an_max, bn_max);
    double best_score = 0.0;

    FLINT_ASSERT(an_max > 0);
    FLINT_ASSERT(bn_max > 0);
    FLINT_ASSERT(len_bound > 0);

    /* prefer (np, bits) pairs with a vectorized packing profile: the
       operand conversions otherwise fall back to the scalar packing
       path, which costs more than the transforms it feeds */
    {
        ulong i;
        for (i = 0; i < R->profiles_size; i++)
        {
            ulong bits = R->profiles[i].bits;
            ulong pnp = R->profiles[i].np;
            const crt_data_struct* C = R->crts + pnp - 1;
            ulong t, thi, alen, blen, zlen, ztrunc, depth;
            double score;

            if (pnp < 4)
                continue;

            umul_ppmm(thi, t, len_bound, n_cdiv(FLINT_BITS*min_bn, bits));
            if (thi != 0 ||
                flint_mpn_cmp_ui_2exp(crt_data_prod_primes(C),
                                      C->coeff_len, t, 2*bits) < 0)
                continue;

            alen = n_cdiv(FLINT_BITS*an_max, bits);
            blen = n_cdiv(FLINT_BITS*bn_max, bits);
            zlen = alen + blen - 1;
            /* the (np, bits) selection deliberately scores at block
               granularity even though set_window will shorten the
               chosen plan: scoring short-aware makes the model trade
               prime count for depth (e.g. np 7 at depth 5 over np 4
               at depth 6), which measures slower -- the crt and
               conversion costs it underweights dominate at these
               sizes. Block scoring keeps the minimal-np narrow-chunk
               choices that measure best. */
            ztrunc = n_round_up(zlen, BLK_SZ);
            depth = n_max(LG_BLK_SZ, n_clog2(ztrunc));

            {
                double ratio = (double) ztrunc / (double) n_pow2(depth);
                score = (1 - 0.25*ratio) * (double) pnp * (double) depth
                                         * (double) ztrunc;
            }
            if (best_np == 0 || score < best_score)
            {
                best_np = pnp;
                best_bits = bits;
                best_score = score;
            }
        }

        if (best_np != 0)
            goto have_choice;
    }

    /* np = 3 has no vectorized packing profile: its imports take the
       slow per-coefficient path, which the narrow chunks (65..69 bits
       against the 3-prime product) keep affordable at small sizes */
    for (np = 3; np <= MPN_CTX_NCRTS; np++)
    {
        const crt_data_struct* C = R->crts + np - 1;
        ulong bits, alen, blen, zlen, ztrunc, depth;
        double score;

        /* the slow packing reads two_pow up to index bits - 32, and the
           reconstruction requires whole limbs to fit in a chunk */
        for (bits = (MPN_CTX_TWO_POWER_TAB_SIZE + 31) & ~UWORD(1);
             bits > 64;
             bits -= 2)
        {
            ulong t, thi;

            umul_ppmm(thi, t, len_bound, n_cdiv(FLINT_BITS*min_bn, bits));
            if (thi != 0)
                continue;

            if (flint_mpn_cmp_ui_2exp(crt_data_prod_primes(C),
                                      C->coeff_len, t, 2*bits) >= 0)
            {
                break;
            }
        }

        if (bits <= 64)
            continue;

        alen = n_cdiv(FLINT_BITS*an_max, bits);
        blen = n_cdiv(FLINT_BITS*bn_max, bits);
        zlen = alen + blen - 1;
        ztrunc = n_round_up(zlen, BLK_SZ);   /* scored at block, as above */
        depth = n_max(LG_BLK_SZ, n_clog2(ztrunc));

        {
            double ratio = (double) ztrunc / (double) n_pow2(depth);
            score = (1 - 0.25*ratio) * (double) np * (double) depth
                                     * (double) ztrunc;
        }
        if (best_np == 0 || score < best_score)
        {
            best_np = np;
            best_bits = bits;
            best_score = score;
        }
    }

    if (best_np == 0)
        return 0;

have_choice:
    {
        ulong bits = best_bits;
        ulong alen = n_cdiv(FLINT_BITS*an_max, bits);
        ulong blen = n_cdiv(FLINT_BITS*bn_max, bits);
        ulong zlen = alen + blen - 1;

        P->R = R;
        P->sign = 0;

        /* the block-rounded operand bound keeps the wraparound branch
           off for mpn plans, whose chunked conversions assume linear
           transforms; short depths come from the non-wrap branch */
        _fft_small_plan_set_window(P, 0, zlen, zlen,
                    n_max(n_round_up(alen, BLK_SZ), n_round_up(blen, BLK_SZ)),
                    (ulong) 4);

        P->bits = bits;
        P->bound_c = len_bound;
        P->bound_e = 2*bits;
        P->np = best_np;
        P->offset = 0;
        P->ffts = R->ffts;
        P->crts = R->crts;
        P->use_direct_fft = 0;

        _fft_small_plan_set_normalizers(P);
    }

    return 1;
}

/* Return whether to compute the FFT directly modulo n, rather than
   modulo precomputed FFT primes followed by CRT reconstruction, for
   operands of length up to bn and a transform of length 2^depth.
   Direct computation requires n to be prime and n - 1 to have
   sufficiently high 2-valuation.
   This is usually faster when CRT would need multiple primes, but it pays
   the setup cost of initializing an `sd_fft_ctx_t`, unless the last such
   plan was modulo the same n. This cost is only significant for very short
   operands.
   The nmod_poly product rules call it to know which moduli fft_small
   handles with one prime. */
int
_nmod_poly_should_directly_fft(ulong bn, ulong depth, ulong n)
{
    /* cache the last modulus found to be prime, and the last one found
       to be composite */
    static FLINT_TLS_PREFIX ulong last_prime = 0;
    static FLINT_TLS_PREFIX ulong last_composite = 0;

    if (bn < 100)
        return 0;

    if (FLINT_BIT_COUNT(n) < 20)
        return 0;

    /* the 2-valuation first: it is the cheapest test, and fails for most
       moduli */
    if (n_trailing_zeros(n - 1) < depth)
        return 0;

    if (!fft_small_prime_supports_depth(n, depth))
        return 0;

    /* check the most expensive condition last */
    if (n == last_prime)
        return 1;

    if (n == last_composite)
        return 0;

    if (n_is_prime(n))
    {
        last_prime = n;
        return 1;
    }

    last_composite = n;
    return 0;
}

/*
    The context of the last cleared plan of this thread that transformed
    directly modulo a prime, kept for the next plan modulo the same prime,
    which then has no tables to compute. A plan owns its context: it takes
    this one out of here, or makes one, and fft_small_plan_clear puts it here.
    So several plans modulo one prime have different contexts, and a plan can
    be used and cleared by other threads than the one that made it.
*/
static FLINT_TLS_PREFIX sd_fft_ctx_struct * last_direct_fft = NULL;
static FLINT_TLS_PREFIX int last_direct_fft_registered = 0;

static void
_last_direct_fft_clear(void)
{
    if (last_direct_fft != NULL)
    {
        sd_fft_ctx_clear(last_direct_fft);
        flint_free(last_direct_fft);
        last_direct_fft = NULL;
    }
}

static void
_last_direct_fft_cleanup(void)
{
    _last_direct_fft_clear();
    last_direct_fft_registered = 0;
}

/* np/offset selection shared by the nmod plans. len_bound * 2^prod_bits
   is guaranteed to fit four primes for prod_bits <= 2*modbits and any
   realistic len_bound, and so is len_bound * n^2 for prod_bits = 0; larger
   accumulation bounds passed in by bilinear applications can use up to
   MPN_CTX_NCRTS primes, beyond which we return 0. */
static int _fft_small_plan_set_bound_nmod(fft_small_plan_t P,
                    ulong len_bound, ulong prod_bits, nmod_t mod,
                    ulong direct_len)
{
    mpn_ctx_struct * R = P->R;
    slong i;

    P->bound_c = len_bound;
    P->bound_e = (prod_bits != 0) ? prod_bits : 2 * NMOD_BITS(mod);

    /* first see if mod.n is one of R->ffts[i].mod.n */
    i = _fft_small_mpn_ctx_prime_index(R, mod.n);
    if (i >= 0)
    {
        P->np = 1;
        P->offset = i;
        P->ffts = R->ffts;
        P->crts = R->crts;
        P->use_direct_fft = 0;
        return 1;
    }

    if (direct_len != 0 &&
        _nmod_poly_should_directly_fft(direct_len, P->depth, mod.n))
    {
        if (last_direct_fft != NULL && last_direct_fft->mod.n == mod.n)
        {
            P->direct_fft = last_direct_fft;
            last_direct_fft = NULL;
        }
        else
        {
            /* before the allocations, which can then reuse this memory */
            _last_direct_fft_clear();
            P->direct_fft = flint_malloc(sizeof(sd_fft_ctx_struct));
            sd_fft_ctx_init_prime(P->direct_fft, mod.n);
        }

        P->np = 1;
        P->offset = 0;
        P->ffts = P->direct_fft;
        P->crts = R->crts;
        P->use_direct_fft = 1;
        return 1;
    }

    if (prod_bits == 0)
        return _fft_small_plan_set_bound_reduced(P, len_bound, mod);

    /* need prod_of_primes >= len_bound * 2^prod_bits */
    return _fft_small_plan_set_bound(P, len_bound, prod_bits, MPN_CTX_NCRTS);
}

int fft_small_plan_init_nmod(fft_small_plan_t P, mpn_ctx_t R,
                    ulong zl, ulong zh, ulong zn, ulong xtrunc_max,
                    ulong len_bound, ulong prod_bits, nmod_t mod,
                    ulong direct_len)
{
    P->R = R;
    P->sign = 0;

    _fft_small_plan_set_window_nmod(P, zl, zh, zn, xtrunc_max);

    if (!_fft_small_plan_set_bound_nmod(P, len_bound, prod_bits, mod, direct_len))
        return 0;

    _fft_small_plan_set_normalizers(P);
    return 1;
}

int fft_small_plan_init_nmod_cyclic(fft_small_plan_t P, mpn_ctx_t R,
                    ulong depth, ulong zh,
                    ulong len_bound, ulong prod_bits, nmod_t mod,
                    ulong direct_len)
{
    ulong N = n_pow2(depth);

    FLINT_ASSERT(depth >= 4);
    FLINT_ASSERT(zh <= N);

    /* the window [0, zh) of a convolution of length N, a power of two:
       _fft_small_plan_set_window_nmod takes N as the transform length */
    return fft_small_plan_init_nmod(P, R, 0, zh, N, N, len_bound, prod_bits,
                                    mod, direct_len);
}

int fft_small_plan_init_mpn(fft_small_plan_t P, mpn_ctx_t R,
                    ulong an_max, ulong bn_max, ulong len_bound,
                    int is_signed)
{
    ulong len_bound_with_sign = is_signed ? 2 * len_bound : len_bound;

    if (len_bound <= 2
        && FLINT_MAX(an_max, bn_max) <= FLINT_MPN_MUL_NP2_MAX_AN
        && _plan_init_mpn_np2(P, R, an_max, bn_max, len_bound_with_sign))
        return 1;

    return _plan_init_mpn_wide(P, R, an_max, bn_max, len_bound_with_sign);
}

static int _plan_init_mpn_np2(fft_small_plan_t P, mpn_ctx_t R,
                    ulong an_max, ulong bn_max, ulong len_bound)
{
    ulong bits, depth, alen, blen, zlen;

    if (!_fft_small_np2_choose(R, an_max, bn_max, len_bound,
                               &bits, &depth))
        return 0;

    if (!_plan_init_mpn_wide(P, R, an_max, bn_max, len_bound))
        return 0;
    alen = n_cdiv(FLINT_BITS * an_max, bits);
    blen = n_cdiv(FLINT_BITS * bn_max, bits);
    zlen = alen + blen - 1;

    P->np = 2;
    P->offset = 0;
    P->bits = bits;
    P->depth = depth;
    P->stride = sd_fft_ctx_data_size(depth);
    P->zl = 0;
    P->zh = zlen;
    P->zn = zlen;
    P->ztrunc = n_round_up(zlen, BLK_SZ);
    P->m[0] = 1;
    P->m[1] = 1;
    return 1;
}

int fft_small_plan_init_mpn_np(fft_small_plan_t P, mpn_ctx_t R,
                    ulong an_max, ulong bn_max, ulong len_bound,
                    int is_signed, ulong np)
{
    ulong len_bound_with_sign = is_signed ? 2 * len_bound : len_bound;

    if (np == 0)
        return fft_small_plan_init_mpn(P, R, an_max, bn_max,
                                       len_bound, is_signed);
    if (np == 2)
        return _plan_init_mpn_np2(P, R, an_max, bn_max, len_bound_with_sign);

    return _plan_init_mpn_wide(P, R, an_max, bn_max, len_bound_with_sign);
}

/*
    Plan for cyclic integer convolutions: products of nonnegative operands
    of at most *nn limbs, reduced mod 2^(FLINT_BITS * *nn) - 1. Chooses a
    packing profile (np, bits) and a depth with

        bits * 2^depth == FLINT_BITS * nn,

    rounding *nn up to the nearest admissible length (written back): the
    operands then split into exactly 2^depth chunks, and the coefficient
    convolution's wrap mod x^(2^depth) - 1 is the integer wrap mod
    B^nn - 1. Operands longer than nn limbs are not folded by the packing
    and must be reduced by the caller.

    A full cyclic convolution accumulates up to 2^depth chunk products on
    one coefficient, so capacity is checked for len_bound * 2^depth
    products of 2*bits-bit values; as in the linear plans, len_bound > 1
    accounts for bilinear accumulation done in transform space.

    fft_small_export_mpn is destructive on the transform data, as
    output conversion is throughout fft_small; it returns a
    nonnegative representative
    sum(c_i 2^(bits i)) < len_bound * 2^(FLINT_BITS*nn + 2*bits + depth),
    exported exactly by any zn with

        FLINT_BITS*zn >= FLINT_BITS*nn + 2*bits + depth
                         + FLINT_BIT_COUNT(len_bound);

    the caller folds the zn - nn top limbs back around to reduce.

    Among the admissible profiles the plan takes the least padded length,
    then the fewest primes: the narrow-chunk minimal-np choices are the
    ones the linear driver's measurements favor at equal transform cost
    (see fft_small_plan_init_mpn).
*/
int fft_small_plan_init_mpn_cyclic(fft_small_plan_t P, mpn_ctx_t R,
                    ulong * nn, ulong len_bound)
{
    ulong best_np = 0, best_bits = 0, best_depth = 0, best_nn = 0;
    ulong i;

    FLINT_ASSERT(*nn > 0);
    FLINT_ASSERT(len_bound > 0);

    for (i = 0; i < R->profiles_size; i++)
    {
        ulong bits = R->profiles[i].bits;
        ulong pnp = R->profiles[i].np;
        const crt_data_struct* C = R->crts + pnp - 1;
        ulong depth, nn1, t, thi;

        if (pnp < 4)
            continue;

        /* smallest depth >= LG_BLK_SZ with bits * 2^depth >=
           FLINT_BITS * nn; bits divisible by 4 and 2^depth >= 16 keep
           bits * 2^depth divisible by FLINT_BITS, so nn1 is exact */
        depth = n_max(LG_BLK_SZ,
                      n_clog2(n_cdiv(FLINT_BITS * (*nn), bits)));
        if (bits >> (FLINT_BITS - depth) != 0)
            continue;
        nn1 = (bits << depth) / FLINT_BITS;

        /* room for len_bound * 2^depth products of 2*bits-bit chunks */
        umul_ppmm(thi, t, len_bound, n_pow2(depth));
        if (thi != 0 ||
            flint_mpn_cmp_ui_2exp(crt_data_prod_primes(C),
                                  C->coeff_len, t, 2*bits) < 0)
            continue;

        /* least padded length first, but np <= 4 stays in the
           single-vector packing/crt regime and measures ~10% faster
           per limb, so it is allowed ~6% extra padding (fold + linear
           pipeline timings across 83k-1M bit moduli) */
        {
            ulong score = nn1 * (pnp <= 4 ? 16 : 17);
            ulong best_score = best_nn * (best_np <= 4 ? 16 : 17);

            if (best_np == 0 || score < best_score ||
                (score == best_score && pnp < best_np))
            {
                best_np = pnp;
                best_bits = bits;
                best_depth = depth;
                best_nn = nn1;
            }
        }
    }

    /* two-prime candidate: nn1 = bits 2^depth / 64 minimal subject to
       len_bound 2^depth 2^(2 bits) <= p1 p2; cheaper conversions and
       Garner-only crt outweigh the longer transforms (per-shape op
       profiling), which the score constant 13 against the wide 16/17
       reflects */
    {
        ulong d, b;
        int stop = 0;

        for (d = n_max(LG_BLK_SZ, 6); d <= 26 && !stop; d++)
        {
            for (b = 45; b >= 40; b--)
            {
                ulong nn1 = (b << d) >> 6;
                if (nn1 < *nn)
                    continue;
                if (2*b + d + FLINT_BIT_COUNT(len_bound) > R->np2_prodbits)
                    continue;
                if (best_np == 0 ||
                    13 * nn1 < (best_np <= 4 ? 16 : 17) * best_nn)
                {
                    best_np = 2;
                    best_bits = b;
                    best_depth = d;
                    best_nn = nn1;
                }
                stop = 1;   /* larger d only pads more */
                break;
            }
        }
    }

    if (best_np == 0)
        return 0;

    *nn = best_nn;

    P->R = R;
    P->sign = 0;
    P->depth = best_depth;
    P->zl = 0;
    P->zh = n_pow2(best_depth);
    P->zn = n_pow2(best_depth);
    P->ztrunc = n_pow2(best_depth);
    P->bits = best_bits;
    /* stored as in fft_small_plan_init_mpn: the convolution-length
       factor entered the capacity check above but is not folded into
       bound_c */
    P->bound_c = len_bound;
    P->bound_e = 2*best_bits;
    P->np = best_np;
    P->offset = 0;
    P->ffts = R->ffts;
    P->crts = R->crts;
    P->use_direct_fft = 0;

    _fft_small_plan_set_normalizers(P);

    /* the two-prime export applies its own normalization and Garner
       constants; the pointwise stays unscaled */
    if (P->np == 2)
    {
        P->m[0] = 1;
        P->m[1] = 1;
    }

    return 1;
}

void fft_small_plan_clear(fft_small_plan_t P)
{
    if (P->use_direct_fft)
    {
        if (!last_direct_fft_registered)
        {
            flint_register_cleanup_function(_last_direct_fft_cleanup);
            last_direct_fft_registered = 1;
        }

        _last_direct_fft_clear();
        last_direct_fft = P->direct_fft;
        P->use_direct_fft = 0;
    }
}
