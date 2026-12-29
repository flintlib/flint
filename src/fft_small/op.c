/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "thread_pool.h"
#include "thread_support.h"
#include <string.h>
#include "fft_small.h"
#include "machine_vectors.h"

void fft_small_op_init(fft_small_op_t X, const fft_small_plan_t P)
{
    X->stride = P->stride;
    X->np = P->np;
    X->offset = P->offset;
    X->depth = P->depth;
    X->itrunc = 0;
    X->domain = FFT_SMALL_OP_PRIMAL;
    X->owns_data = 1;
    X->data = flint_aligned_alloc(FLINT_FFT_SMALL_ALIGNMENT,
                 n_round_up(P->np*P->stride*sizeof(double), FLINT_FFT_SMALL_ALIGNMENT));
    /* zero the block padding of sub-block transforms (see plan.c) */
    if (P->stride > sd_fft_ctx_data_size(P->depth))
    {
        ulong pi;
        for (pi = 0; pi < P->np; pi++)
            memset(X->data + pi * P->stride
                       + sd_fft_ctx_data_size(P->depth), 0,
                   (P->stride - sd_fft_ctx_data_size(P->depth))
                       * sizeof(double));
    }

}

/* as fft_small_op_init, with caller-provided storage: 'data' must hold
   fft_small_op_sizeof_data(P) bytes, 4096-aligned, and outlive the op;
   clear will not free it */
void fft_small_op_init_borrowed(fft_small_op_t X, const fft_small_plan_t P,
                                double * data)
{
    X->stride = P->stride;
    X->np = P->np;
    X->offset = P->offset;
    X->depth = P->depth;
    X->itrunc = 0;
    X->domain = FFT_SMALL_OP_PRIMAL;
    X->owns_data = 0;
    X->data = data;
    /* the block padding of sub-block transforms must be zero (see
       plan.c), a requirement of the storage layout rather than of
       how the storage was obtained; recycled or uninitialized
       caller storage would otherwise feed garbage to the kernels */
    if (P->stride > sd_fft_ctx_data_size(P->depth))
    {
        ulong pi;
        for (pi = 0; pi < P->np; pi++)
            memset(X->data + pi * P->stride
                       + sd_fft_ctx_data_size(P->depth), 0,
                   (P->stride - sd_fft_ctx_data_size(P->depth))
                       * sizeof(double));
    }
}

ulong fft_small_op_sizeof_data(const fft_small_plan_t P)
{
    return n_round_up(P->np * P->stride * sizeof(double), FLINT_FFT_SMALL_ALIGNMENT);
}

void fft_small_op_clear(fft_small_op_t X)
{
    if (X->owns_data)
        flint_aligned_free(X->data);
}

#if FLINT_WANT_ASSERT
FLINT_FORCE_INLINE int _op_compatible(const fft_small_op_struct* X,
                                      const fft_small_plan_struct* P)
{
    return X->np == P->np && X->offset == P->offset &&
           X->depth == P->depth && X->stride == P->stride;
}
#endif

/*
    Pointwise kernels. Forward transforms leave entries in (-3n, 3n) and
    sd_ifft_trunc accepts entries in (-2n, 2n) (and returns entries in
    (-3n, 3n)), see the end of mulmod_satisfies_bounds.c.
    sd_fft_ctx_point_mul keeps its two chained mulmods within the
    (-4n^2, 4n^2) input bound by first multiplying by m reduced to
    (-n/2, n/2], producing entries in (-3n/2, 3n/2) (see the range
    documentation of mulmod in machine_vectors.h). The kernels below do
    the same, and after additive steps reduce back into [-n, n] with
    reduce_to_pm1n, so that the result of any sequence of pointwise
    operations stays a valid input both to further pointwise operations
    and to sd_ifft_trunc.
*/

/* z = a*b*m; the containment step (see the range comment above) is a
   mulmod by the reduced m, or a plain reduction when the normalizer is
   deferred (m == 1). The worker takes the choice as a constant so every
   optimization level emits branch-free loops -- GCC only unswitches
   such loops at -O3, and only for some of these kernels. */
FLINT_FORCE_INLINE void _point_mul_impl(const sd_fft_ctx_struct* Q,
    double* z, const double* a, const double* b, ulong m_, ulong npts,
    int m_is_one)
{
    vec8d m = vec8d_set_d(vec1d_reduce_0n_to_pmhn((slong)m_, Q->p));
    vec8d n    = vec8d_set_d(Q->p);
    vec8d ninv = vec8d_set_d(Q->pinv);
    /* flat over the whole transform: below one block the
       data is simply shorter, the addressing is unchanged */
    FLINT_ASSERT(npts >= 16 && npts % 16 == 0);
    {
    double* zx = z;
    const double* ax = a;
    const double* bx = b;
    ulong j = 0; do {
            vec8d x0, x1, b0, b1;
            x0 = vec8d_load(ax+j+0);
            x1 = vec8d_load(ax+j+8);
            b0 = vec8d_load(bx+j+0);
            b1 = vec8d_load(bx+j+8);
            if (m_is_one)
            {
                x0 = vec8d_reduce_to_pm1n(x0, n, ninv);
                x1 = vec8d_reduce_to_pm1n(x1, n, ninv);
            }
            else
            {
                x0 = vec8d_mulmod(x0, m, n, ninv);
                x1 = vec8d_mulmod(x1, m, n, ninv);
            }
            x0 = vec8d_mulmod(x0, b0, n, ninv);
            x1 = vec8d_mulmod(x1, b1, n, ninv);
            vec8d_store(zx+j+0, x0);
            vec8d_store(zx+j+8, x1);
        } while (j += 16, j < npts);
    }
}

static void _point_mul(const sd_fft_ctx_struct* Q,
    double* z, const double* a, const double* b, ulong m_, ulong npts)
{
    if (m_ == 1)
        _point_mul_impl(Q, z, a, b, m_, npts, 1);
    else
        _point_mul_impl(Q, z, a, b, m_, npts, 0);
}

/* z = a*a*m; by-m-first (or reduce-first with the normalizer deferred)
   exactly as _point_mul, for the same range containment; constant
   specialization for the same branch-free loops. */
FLINT_FORCE_INLINE void _point_sqr_impl(const sd_fft_ctx_struct* Q,
    double* z, const double* a, ulong m_, ulong npts, int m_is_one)
{
    vec8d m = vec8d_set_d(vec1d_reduce_0n_to_pmhn((slong)m_, Q->p));
    vec8d n    = vec8d_set_d(Q->p);
    vec8d ninv = vec8d_set_d(Q->pinv);
    /* flat over the whole transform: below one block the
       data is simply shorter, the addressing is unchanged */
    FLINT_ASSERT(npts >= 16 && npts % 16 == 0);
    {
    double* zx = z;
    const double* ax = a;
    ulong j = 0; do {
            vec8d x0, x1, t0, t1;
            x0 = vec8d_load(ax+j+0);
            x1 = vec8d_load(ax+j+8);
            if (m_is_one)
            {
                t0 = vec8d_reduce_to_pm1n(x0, n, ninv);
                t1 = vec8d_reduce_to_pm1n(x1, n, ninv);
            }
            else
            {
                t0 = vec8d_mulmod(x0, m, n, ninv);
                t1 = vec8d_mulmod(x1, m, n, ninv);
            }
            x0 = vec8d_mulmod(t0, x0, n, ninv);
            x1 = vec8d_mulmod(t1, x1, n, ninv);
            vec8d_store(zx+j+0, x0);
            vec8d_store(zx+j+8, x1);
        } while (j += 16, j < npts);
    }
}

static void _point_sqr(const sd_fft_ctx_struct* Q,
    double* z, const double* a, ulong m_, ulong npts)
{
    if (m_ == 1)
        _point_sqr_impl(Q, z, a, m_, npts, 1);
    else
        _point_sqr_impl(Q, z, a, m_, npts, 0);
}

/* z = z +/- a*b*m */
FLINT_FORCE_INLINE void _point_addmul_impl(const sd_fft_ctx_struct* Q,
    double* z, const double* a, const double* b, ulong m_, int subtract,
    ulong npts, int m_is_one)
{
    vec8d m = vec8d_set_d(vec1d_reduce_0n_to_pmhn((slong)m_, Q->p));
    vec8d n    = vec8d_set_d(Q->p);
    vec8d ninv = vec8d_set_d(Q->pinv);
    /* flat over the whole transform: below one block the
       data is simply shorter, the addressing is unchanged */
    FLINT_ASSERT(npts >= 16 && npts % 16 == 0);
    {
    double* zx = z;
    const double* ax = a;
    const double* bx = b;
    ulong j = 0; do {
            vec8d x0, x1, b0, b1, z0, z1;
            x0 = vec8d_load(ax+j+0);
            x1 = vec8d_load(ax+j+8);
            b0 = vec8d_load(bx+j+0);
            b1 = vec8d_load(bx+j+8);
            z0 = vec8d_load(zx+j+0);
            z1 = vec8d_load(zx+j+8);
            if (m_is_one)
            {
                x0 = vec8d_reduce_to_pm1n(x0, n, ninv);
                x1 = vec8d_reduce_to_pm1n(x1, n, ninv);
            }
            else
            {
                x0 = vec8d_mulmod(x0, m, n, ninv);
                x1 = vec8d_mulmod(x1, m, n, ninv);
            }
            x0 = vec8d_mulmod(x0, b0, n, ninv);
            x1 = vec8d_mulmod(x1, b1, n, ninv);
            if (subtract)
            {
                z0 = vec8d_sub(z0, x0);
                z1 = vec8d_sub(z1, x1);
            }
            else
            {
                z0 = vec8d_add(z0, x0);
                z1 = vec8d_add(z1, x1);
            }
            z0 = vec8d_reduce_to_pm1n(z0, n, ninv);
            z1 = vec8d_reduce_to_pm1n(z1, n, ninv);
            vec8d_store(zx+j+0, z0);
            vec8d_store(zx+j+8, z1);
        } while (j += 16, j < npts);
    }
}

static void _point_addmul(const sd_fft_ctx_struct* Q,
    double* z, const double* a, const double* b, ulong m_, int subtract,
    ulong npts)
{
    if (m_ == 1)
        _point_addmul_impl(Q, z, a, b, m_, subtract, npts, 1);
    else
        _point_addmul_impl(Q, z, a, b, m_, subtract, npts, 0);
}

/* z = z +/- a*a*m: _point_addmul over a single load stream, with the
   by-m-first ordering of _point_sqr for the same range containment */
FLINT_FORCE_INLINE void _point_addsqr_impl(const sd_fft_ctx_struct* Q,
    double* z, const double* a, ulong m_, int subtract,
    ulong npts, int m_is_one)
{
    vec8d m = vec8d_set_d(vec1d_reduce_0n_to_pmhn((slong)m_, Q->p));
    vec8d n    = vec8d_set_d(Q->p);
    vec8d ninv = vec8d_set_d(Q->pinv);
    /* flat over the whole transform: below one block the
       data is simply shorter, the addressing is unchanged */
    FLINT_ASSERT(npts >= 16 && npts % 16 == 0);
    {
    double* zx = z;
    const double* ax = a;
    ulong j = 0; do {
            vec8d x0, x1, t0, t1, z0, z1;
            x0 = vec8d_load(ax+j+0);
            x1 = vec8d_load(ax+j+8);
            z0 = vec8d_load(zx+j+0);
            z1 = vec8d_load(zx+j+8);
            if (m_is_one)
            {
                t0 = vec8d_reduce_to_pm1n(x0, n, ninv);
                t1 = vec8d_reduce_to_pm1n(x1, n, ninv);
            }
            else
            {
                t0 = vec8d_mulmod(x0, m, n, ninv);
                t1 = vec8d_mulmod(x1, m, n, ninv);
            }
            x0 = vec8d_mulmod(t0, x0, n, ninv);
            x1 = vec8d_mulmod(t1, x1, n, ninv);
            if (subtract)
            {
                z0 = vec8d_sub(z0, x0);
                z1 = vec8d_sub(z1, x1);
            }
            else
            {
                z0 = vec8d_add(z0, x0);
                z1 = vec8d_add(z1, x1);
            }
            z0 = vec8d_reduce_to_pm1n(z0, n, ninv);
            z1 = vec8d_reduce_to_pm1n(z1, n, ninv);
            vec8d_store(zx+j+0, z0);
            vec8d_store(zx+j+8, z1);
        } while (j += 16, j < npts);
    }
}

static void _point_addsqr(const sd_fft_ctx_struct* Q,
    double* z, const double* a, ulong m_, int subtract, ulong npts)
{
    if (m_ == 1)
        _point_addsqr_impl(Q, z, a, m_, subtract, npts, 1);
    else
        _point_addsqr_impl(Q, z, a, m_, subtract, npts, 0);
}

/* z = a +/- b, or z = -a for b == NULL */
static void _point_add(const sd_fft_ctx_struct* Q,
    double* z, const double* a, const double* b, int subtract, ulong npts)
{
    vec8d n    = vec8d_set_d(Q->p);
    vec8d ninv = vec8d_set_d(Q->pinv);
/* flat over the whole transform: below one block the
       data is simply shorter, the addressing is unchanged */
    FLINT_ASSERT(npts >= 16 && npts % 16 == 0);
    {
    double* zx = z;
    const double* ax = a;
    const double* bx = b;
    ulong j = 0; do {
            vec8d x0, x1;
            x0 = vec8d_load(ax+j+0);
            x1 = vec8d_load(ax+j+8);
            if (bx == NULL)
            {
                x0 = vec8d_neg(x0);
                x1 = vec8d_neg(x1);
            }
            else if (subtract)
            {
                x0 = vec8d_sub(x0, vec8d_load(bx+j+0));
                x1 = vec8d_sub(x1, vec8d_load(bx+j+8));
                x0 = vec8d_reduce_to_pm1n(x0, n, ninv);
                x1 = vec8d_reduce_to_pm1n(x1, n, ninv);
            }
            else
            {
                x0 = vec8d_add(x0, vec8d_load(bx+j+0));
                x1 = vec8d_add(x1, vec8d_load(bx+j+8));
                x0 = vec8d_reduce_to_pm1n(x0, n, ninv);
                x1 = vec8d_reduce_to_pm1n(x1, n, ninv);
            }
            vec8d_store(zx+j+0, x0);
            vec8d_store(zx+j+8, x1);
        } while (j += 16, j < npts);
    }
}

/* the points the pointwise operations cover: the plan's output
   truncation ztrunc at the granularity of the transforms
   (_fft_small_op_trunc), which is all the forward transforms produce
   and the truncated inverse transforms read -- not the whole 2^depth,
   up to twice as many; below a block that granularity is the full
   length */
static ulong
_op_npts(const fft_small_plan_struct * P)
{
    return n_min(_fft_small_op_trunc(P->ztrunc, P), n_pow2(P->depth));
}

void fft_small_op_mul(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(B, P) &&
                 _op_compatible(Z, P));
    FLINT_ASSERT(A->domain == FFT_SMALL_OP_PRIMAL);
    FLINT_ASSERT(B->domain == FFT_SMALL_OP_PRIMAL);

    for (i = 0; i < P->np; i++)
        _point_mul(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, B->data + P->stride*i,
                P->m[i], _op_npts(P));

    Z->domain = FFT_SMALL_OP_PRODUCT;
}

void fft_small_op_sqr(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(Z, P));
    FLINT_ASSERT(A->domain == FFT_SMALL_OP_PRIMAL);

    for (i = 0; i < P->np; i++)
        _point_sqr(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, P->m[i], _op_npts(P));

    Z->domain = FFT_SMALL_OP_PRODUCT;
}

void fft_small_op_addmul(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(B, P) &&
                 _op_compatible(Z, P));
    FLINT_ASSERT(A->domain == FFT_SMALL_OP_PRIMAL);
    FLINT_ASSERT(B->domain == FFT_SMALL_OP_PRIMAL);
    FLINT_ASSERT(Z->domain == FFT_SMALL_OP_PRODUCT);

    for (i = 0; i < P->np; i++)
        _point_addmul(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, B->data + P->stride*i,
                P->m[i], 0, _op_npts(P));
}

void fft_small_op_submul(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(B, P) &&
                 _op_compatible(Z, P));
    FLINT_ASSERT(A->domain == FFT_SMALL_OP_PRIMAL);
    FLINT_ASSERT(B->domain == FFT_SMALL_OP_PRIMAL);
    FLINT_ASSERT(Z->domain == FFT_SMALL_OP_PRODUCT);

    for (i = 0; i < P->np; i++)
        _point_addmul(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, B->data + P->stride*i,
                P->m[i], 1, _op_npts(P));
}

/* Z +/-= A*A. Equivalent to fft_small_op_addmul/submul with B = A and
   preferable to it: the pointwise pass reads one operand stream instead
   of two, which matters where it is memory bound. */
void fft_small_op_addsqr(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(Z, P));
    FLINT_ASSERT(A->domain == FFT_SMALL_OP_PRIMAL);
    FLINT_ASSERT(Z->domain == FFT_SMALL_OP_PRODUCT);

    for (i = 0; i < P->np; i++)
        _point_addsqr(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, P->m[i], 0, _op_npts(P));
}

void fft_small_op_subsqr(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(Z, P));
    FLINT_ASSERT(A->domain == FFT_SMALL_OP_PRIMAL);
    FLINT_ASSERT(Z->domain == FFT_SMALL_OP_PRODUCT);

    for (i = 0; i < P->np; i++)
        _point_addsqr(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, P->m[i], 1, _op_npts(P));
}

void fft_small_op_add(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(B, P) &&
                 _op_compatible(Z, P));
    FLINT_ASSERT(A->domain == B->domain);

    for (i = 0; i < P->np; i++)
        _point_add(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, B->data + P->stride*i, 0, _op_npts(P));

    Z->domain = A->domain;
}

void fft_small_op_sub(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_op_t B, const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(B, P) &&
                 _op_compatible(Z, P));
    FLINT_ASSERT(A->domain == B->domain);

    for (i = 0; i < P->np; i++)
        _point_add(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, B->data + P->stride*i, 1, _op_npts(P));

    Z->domain = A->domain;
}

void fft_small_op_neg(fft_small_op_t Z, const fft_small_op_t A,
                    const fft_small_plan_t P)
{
    ulong i;

    FLINT_ASSERT(_op_compatible(A, P) && _op_compatible(Z, P));

    for (i = 0; i < P->np; i++)
        _point_add(P->ffts + P->offset + i, Z->data + P->stride*i,
                A->data + P->stride*i, NULL, 0, _op_npts(P));

    Z->domain = A->domain;
}

typedef struct {
    fft_small_op_struct* X;
    const fft_small_plan_struct* P;
    ulong itrunc;       /* output truncation of the transposed forward transform */
    int transposed;
    ulong start_pi;
    ulong stop_pi;
} _ifft_worker_struct;

static void _ifft_worker_func(void* varg)
{
    _ifft_worker_struct* W = (_ifft_worker_struct*) varg;
    const fft_small_plan_struct* P = W->P;

    for (ulong i = W->start_pi; i < W->stop_pi; i++)
    {
        if (W->transposed)
            sd_fft_trunc_tr(P->ffts + P->offset + i, W->X->data + P->stride*i,
                    P->depth, W->itrunc, P->ztrunc);
        else
            sd_ifft_trunc(P->ffts + P->offset + i, W->X->data + P->stride*i,
                    P->depth, P->ztrunc);
    }
}

/* the inverse transform of a product, or, transposed, the transpose of the
   forward transform of an operand of truncation itrunc; both consume the
   normalization the pointwise stage applied */
static void _op_ifft(fft_small_op_t X, ulong itrunc, int transposed,
                    const fft_small_plan_t P)
{
    ulong i;
    thread_pool_handle* handles = NULL;
    slong nworkers = 0;
    ulong nthreads;
    _ifft_worker_struct args[MPN_CTX_NCRTS];

    FLINT_ASSERT(_op_compatible(X, P));
    FLINT_ASSERT(X->domain == FFT_SMALL_OP_PRODUCT);
    FLINT_ASSERT(itrunc <= P->ztrunc);

    /* thread over the primes; ztrunc ~ an + bn, so this corresponds to
       the fused drivers threading from operand length ~1500 up */
    if (P->np >= 2 && P->ztrunc >= 3072)
        nworkers = flint_request_threads(&handles, P->np);
    nthreads = FLINT_MIN((ulong)(nworkers + 1), P->np);

    for (i = 0; i < nthreads; i++)
    {
        args[i].X = X;
        args[i].P = P;
        args[i].itrunc = itrunc;
        args[i].transposed = transposed;
        args[i].start_pi = (i+0)*P->np/nthreads;
        args[i].stop_pi  = (i+1)*P->np/nthreads;
    }

    for (i = nthreads - 1; i > 0; i--)
        thread_pool_wake(global_thread_pool, handles[i - 1], 0,
                         _ifft_worker_func, args + i);
    _ifft_worker_func(args + 0);
    for (i = nthreads - 1; i > 0; i--)
        thread_pool_wait(global_thread_pool, handles[i - 1]);

    flint_give_back_threads(handles, nworkers);
}

void fft_small_ifft(fft_small_op_t X, const fft_small_plan_t P)
{
    _op_ifft(X, P->ztrunc, 0, P);
}

void fft_small_fft_tr(fft_small_op_t X, ulong itrunc, const fft_small_plan_t P)
{
    _op_ifft(X, itrunc, 1, P);
    X->itrunc = itrunc;
}
