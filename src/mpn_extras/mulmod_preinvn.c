/*
    Copyright (C) 2012 William Hart
    Copyright (C) 2024 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpn_extras.h"

/*
TODO:
 * fixed-length code for more small n (n = 2, 3, 4 done)
 * note: 1x1 cannot use nmod_mul because the inverses are defined
         differently
 * use mullow
*/

/*
   Fixed-length code for n = 3 and 4: (r, n) = (t, 2n) mod d for t < d B^n,
   with the algorithm of the generic code below, but without temporary
   allocation and function calls: all products are inline schoolbook
   products in registers (this beats calling the assembly basecases at
   these sizes, the operations of a mulmod being a chain of dependent
   steps). The quotient estimate uses the exact high product.
*/

/* (r3, r2, r1, r0) = (a2, a1, a0) b */
#define _MUL_3X1(r3, r2, r1, r0, a2, a1, a0, b) \
    do { \
        mp_limb_t __h0, __h1, __h2, __l1, __l2; \
        umul_ppmm(__h0, r0, a0, b); \
        umul_ppmm(__h1, __l1, a1, b); \
        umul_ppmm(__h2, __l2, a2, b); \
        add_sssaaaaaa(r3, r2, r1, __h2, __l2, __l1, 0, __h1, __h0); \
    } while (0)

/* (r4, ..., r0) = (a3, ..., a0) b */
#define _MUL_4X1(r4, r3, r2, r1, r0, a3, a2, a1, a0, b) \
    do { \
        mp_limb_t __h0, __h1, __h2, __h3, __l1, __l2, __l3; \
        umul_ppmm(__h0, r0, a0, b); \
        umul_ppmm(__h1, __l1, a1, b); \
        umul_ppmm(__h2, __l2, a2, b); \
        umul_ppmm(__h3, __l3, a3, b); \
        add_ssssaaaaaaaa(r4, r3, r2, r1, __h3, __l3, __l2, __l1, 0, __h2, __h1, __h0); \
    } while (0)

static inline void
_flint_mpn_mul_3x3_inline(mp_ptr r, mp_srcptr a, mp_srcptr b)
{
    mp_limb_t u0, u1, u2, u3;

    _MUL_3X1(r[3], r[2], r[1], r[0], a[2], a[1], a[0], b[0]);
    _MUL_3X1(u3, u2, u1, u0, a[2], a[1], a[0], b[1]);
    add_ssssaaaaaaaa(r[4], r[3], r[2], r[1], 0, r[3], r[2], r[1], u3, u2, u1, u0);
    _MUL_3X1(u3, u2, u1, u0, a[2], a[1], a[0], b[2]);
    add_ssssaaaaaaaa(r[5], r[4], r[3], r[2], 0, r[4], r[3], r[2], u3, u2, u1, u0);
}

static inline void
_flint_mpn_mul_4x4_inline(mp_ptr r, mp_srcptr a, mp_srcptr b)
{
    mp_limb_t u0, u1, u2, u3, u4;

    _MUL_4X1(r[4], r[3], r[2], r[1], r[0], a[3], a[2], a[1], a[0], b[0]);
    _MUL_4X1(u4, u3, u2, u1, u0, a[3], a[2], a[1], a[0], b[1]);
    add_sssssaaaaaaaaaa(r[5], r[4], r[3], r[2], r[1], 0, r[4], r[3], r[2], r[1], u4, u3, u2, u1, u0);
    _MUL_4X1(u4, u3, u2, u1, u0, a[3], a[2], a[1], a[0], b[2]);
    add_sssssaaaaaaaaaa(r[6], r[5], r[4], r[3], r[2], 0, r[5], r[4], r[3], r[2], u4, u3, u2, u1, u0);
    _MUL_4X1(u4, u3, u2, u1, u0, a[3], a[2], a[1], a[0], b[3]);
    add_sssssaaaaaaaaaa(r[7], r[6], r[5], r[4], r[3], 0, r[6], r[5], r[4], r[3], u4, u3, u2, u1, u0);
}

/* squares: the products a_i a_j (i < j) once, doubled, plus the a_i^2 */
static inline void
_flint_mpn_sqr_3_inline(mp_ptr r, mp_srcptr a)
{
    mp_limb_t h01, l01, h02, l02, h12, l12, c1, c2, c3, c4, c5;
    mp_limb_t s0, s1, s2, s3, s4, s5;

    umul_ppmm(h01, l01, a[0], a[1]);
    umul_ppmm(h02, l02, a[0], a[2]);
    umul_ppmm(h12, l12, a[1], a[2]);

    /* cross products, at limbs 1..4 */
    c1 = l01;
    add_sssaaaaaa(c4, c3, c2, h12, l12, h01, 0, h02, l02);

    /* doubled, at limbs 1..5 */
    c5 = c4 >> (FLINT_BITS - 1);
    c4 = (c4 << 1) | (c3 >> (FLINT_BITS - 1));
    c3 = (c3 << 1) | (c2 >> (FLINT_BITS - 1));
    c2 = (c2 << 1) | (c1 >> (FLINT_BITS - 1));
    c1 = c1 << 1;

    umul_ppmm(s1, s0, a[0], a[0]);
    umul_ppmm(s3, s2, a[1], a[1]);
    umul_ppmm(s5, s4, a[2], a[2]);

    add_ssssssaaaaaaaaaaaa(r[5], r[4], r[3], r[2], r[1], r[0],
        s5, s4, s3, s2, s1, s0, c5, c4, c3, c2, c1, 0);
}

static inline void
_flint_mpn_sqr_4_inline(mp_ptr r, mp_srcptr a)
{
    mp_limb_t x0, x1, x2, x3, y0, y1, y2, z0, z1;
    mp_limb_t c1, c2, c3, c4, c5, c6, c7;
    mp_limb_t s0, s1, s2, s3, s4, s5, s6, s7;

    /* cross products: a0 (a1, a2, a3) at limb 1, a1 (a2, a3) at limb 3,
       a2 a3 at limb 5 */
    _MUL_3X1(x3, x2, x1, x0, a[3], a[2], a[1], a[0]);
    FLINT_MPN_MUL_2X1(y2, y1, y0, a[3], a[2], a[1]);
    umul_ppmm(z1, z0, a[2], a[3]);

    c1 = x0;
    c2 = x1;
    add_ssssaaaaaaaa(c6, c5, c4, c3, 0, 0, x3, x2, 0, y2, y1, y0);
    add_sssaaaaaa(c7, c6, c5, 0, c6, c5, 0, z1, z0);

    /* doubled (the sum of the cross products is < B^8 / 2) */
    c7 = (c7 << 1) | (c6 >> (FLINT_BITS - 1));
    c6 = (c6 << 1) | (c5 >> (FLINT_BITS - 1));
    c5 = (c5 << 1) | (c4 >> (FLINT_BITS - 1));
    c4 = (c4 << 1) | (c3 >> (FLINT_BITS - 1));
    c3 = (c3 << 1) | (c2 >> (FLINT_BITS - 1));
    c2 = (c2 << 1) | (c1 >> (FLINT_BITS - 1));
    c1 = c1 << 1;

    umul_ppmm(s1, s0, a[0], a[0]);
    umul_ppmm(s3, s2, a[1], a[1]);
    umul_ppmm(s5, s4, a[2], a[2]);
    umul_ppmm(s7, s6, a[3], a[3]);

    add_ssssssssaaaaaaaaaaaaaaaa(r[7], r[6], r[5], r[4], r[3], r[2], r[1], r[0],
        s7, s6, s5, s4, s3, s2, s1, s0, c7, c6, c5, c4, c3, c2, c1, 0);
}

static inline void
_flint_mpn_mulmod_preinvn_reduce_3(mp_ptr r, mp_srcptr t, mp_srcptr d, mp_srcptr dinv)
{
    mp_limb_t u[6], q[3], p[6], cy, r0, r1, r2, s0, s1, s2, bw;

    /* quotient estimate: q = floor(t_hi dinv / B^3) + t_hi (mod B^3) */
    _flint_mpn_mul_3x3_inline(u, t + 3, dinv);
    add_sssaaaaaa(q[2], q[1], q[0], u[5], u[4], u[3], t[5], t[4], t[3]);

    /* t - q d, of which the low 4 limbs suffice */
    _flint_mpn_mul_3x3_inline(p, q, d);
    sub_ddddmmmmssss(cy, r2, r1, r0, t[3], t[2], t[1], t[0], p[3], p[2], p[1], p[0]);

    while (cy != 0)
        sub_ddddmmmmssss(cy, r2, r1, r0, cy, r2, r1, r0, 0, d[2], d[1], d[0]);

    sub_ddddmmmmssss(bw, s2, s1, s0, 0, r2, r1, r0, 0, d[2], d[1], d[0]);
    if (bw == 0)
    {
        r0 = s0;
        r1 = s1;
        r2 = s2;
    }

    r[0] = r0;
    r[1] = r1;
    r[2] = r2;
}

static inline void
_flint_mpn_mulmod_preinvn_reduce_4(mp_ptr r, mp_srcptr t, mp_srcptr d, mp_srcptr dinv)
{
    mp_limb_t u[8], q[4], p[8], cy, r0, r1, r2, r3, s0, s1, s2, s3, bw;

    _flint_mpn_mul_4x4_inline(u, t + 4, dinv);
    add_ssssaaaaaaaa(q[3], q[2], q[1], q[0], u[7], u[6], u[5], u[4], t[7], t[6], t[5], t[4]);

    _flint_mpn_mul_4x4_inline(p, q, d);
    sub_dddddmmmmmsssss(cy, r3, r2, r1, r0, t[4], t[3], t[2], t[1], t[0], p[4], p[3], p[2], p[1], p[0]);

    while (cy != 0)
        sub_dddddmmmmmsssss(cy, r3, r2, r1, r0, cy, r3, r2, r1, r0, 0, d[3], d[2], d[1], d[0]);

    sub_dddddmmmmmsssss(bw, s3, s2, s1, s0, 0, r3, r2, r1, r0, 0, d[3], d[2], d[1], d[0]);
    if (bw == 0)
    {
        r0 = s0;
        r1 = s1;
        r2 = s2;
        r3 = s3;
    }

    r[0] = r0;
    r[1] = r1;
    r[2] = r2;
    r[3] = r3;
}

static inline void
_flint_mpn_mul_small_inline(mp_ptr t, mp_srcptr a, mp_srcptr b, mp_size_t n)
{
    if (n == 3)
    {
        if (a == b)
            _flint_mpn_sqr_3_inline(t, a);
        else
            _flint_mpn_mul_3x3_inline(t, a, b);
    }
    else
    {
        if (a == b)
            _flint_mpn_sqr_4_inline(t, a);
        else
            _flint_mpn_mul_4x4_inline(t, a, b);
    }
}

static inline void
_flint_mpn_mulmod_preinvn_reduce_small(mp_ptr r, mp_srcptr t, mp_size_t n, mp_srcptr d, mp_srcptr dinv)
{
    if (n == 3)
        _flint_mpn_mulmod_preinvn_reduce_3(r, t, d, dinv);
    else
        _flint_mpn_mulmod_preinvn_reduce_4(r, t, d, dinv);
}

/* (r, n) = (x, n) >> s or << s for 0 < s < FLINT_BITS, with r = x allowed */
static inline void
_flint_mpn_rshift_small(mp_ptr r, mp_srcptr x, mp_size_t n, ulong s)
{
    mp_size_t i;
    for (i = 0; i < n - 1; i++)
        r[i] = (x[i] >> s) | (x[i + 1] << (FLINT_BITS - s));
    r[n - 1] = x[n - 1] >> s;
}

static inline void
_flint_mpn_lshift_small(mp_ptr r, mp_srcptr x, mp_size_t n, ulong s)
{
    mp_size_t i;
    for (i = n - 1; i > 0; i--)
        r[i] = (x[i] << s) | (x[i - 1] >> (FLINT_BITS - s));
    r[0] = x[0] << s;
}

/* a, b and the result shifted by norm (the convention of
   flint_mpn_mulmod_preinvn), n = 3 or 4 */
static inline void
_flint_mpn_mulmod_preinvn_small(mp_ptr r, mp_srcptr a, mp_srcptr b, mp_size_t n,
        mp_srcptr d, mp_srcptr dinv, ulong norm)
{
    mp_limb_t t[8];

    _flint_mpn_mul_small_inline(t, a, b, n);

    if (norm)
        _flint_mpn_rshift_small(t, t, 2 * n, norm);

    _flint_mpn_mulmod_preinvn_reduce_small(r, t, n, d, dinv);
}

/* a, b and the result not shifted (the convention of
   flint_mpn_mulmod_preinvn_2), n = 3 or 4 */
static inline void
_flint_mpn_mulmod_preinvn_small_unshifted(mp_ptr r, mp_srcptr a, mp_srcptr b, mp_size_t n,
        mp_srcptr d, mp_srcptr dinv, ulong norm)
{
    mp_limb_t t[8], u[4];

    /* for squares too, shifting one operand is cheaper than squaring and
       shifting the 2n-limb square */
    if (norm)
    {
        _flint_mpn_lshift_small(u, b, n, norm);
        _flint_mpn_mul_small_inline(t, a, u, n);
    }
    else
    {
        _flint_mpn_mul_small_inline(t, a, b, n);
    }

    _flint_mpn_mulmod_preinvn_reduce_small(u, t, n, d, dinv);

    if (norm)
        _flint_mpn_rshift_small(r, u, n, norm);
    else
        flint_mpn_copyi(r, u, n);
}

void
flint_mpn_mulmod_preinvn_3(mp_ptr r, mp_srcptr a, mp_srcptr b,
        mp_srcptr d, mp_srcptr dinv, ulong norm)
{
    _flint_mpn_mulmod_preinvn_small_unshifted(r, a, b, 3, d, dinv, norm);
}

void
flint_mpn_mulmod_preinvn_4(mp_ptr r, mp_srcptr a, mp_srcptr b,
        mp_srcptr d, mp_srcptr dinv, ulong norm)
{
    _flint_mpn_mulmod_preinvn_small_unshifted(r, a, b, 4, d, dinv, norm);
}

void flint_mpn_mulmod_preinvn(mp_ptr r,
        mp_srcptr a, mp_srcptr b, mp_size_t n,
        mp_srcptr d, mp_srcptr dinv, ulong norm)
{
   mp_limb_t cy, b0, b1;

   if (n == 2)
   {
      mp_limb_t t[10];

      if (norm)
      {
         /* mpn_rshift(b, b, n, norm) */
         b0 = (b[0] >> norm) | (b[1] << (FLINT_BITS - norm));
         b1 = b[1] >> norm;
      } else
      {
         b0 = b[0];
         b1 = b[1];
      }

      /* mpn_mul_n(t, a, b, n) */
      FLINT_MPN_MUL_2X2(t[3], t[2], t[1], t[0], a[1], a[0], b1, b0);

      /* mpn_mul_n(t + 3*n, t + n, dinv, n) */
      FLINT_MPN_MUL_2X2(t[9], t[8], t[7], t[6], t[3], t[2], dinv[1], dinv[0]);

      /* mpn_add_n(t + 4*n, t + 4*n, t + n, n) */
      add_ssaaaa(t[9], t[8], t[9], t[8], t[3], t[2]);

      /* mpn_mul_n(t + 2*n, t + 4*n, d, n) */
      FLINT_MPN_MUL_3P2X2(t[6], t[5], t[4], t[9], t[8], d[1], d[0]);

      /* cy = t[n] - t[3*n] - mpn_sub_n(r, t, t + 2*n, n) */
      sub_dddmmmsss(cy, r[1], r[0], t[2], t[1], t[0], t[6], t[5], t[4]);

      while (cy > 0)
      {
         /* cy -= mpn_sub_n(r, r, d, n) */
         sub_dddmmmsss(cy, r[1], r[0], cy, r[1], r[0], 0, d[1], d[0]);
      }

      if ((r[1] > d[1]) || (r[1] == d[1] && r[0] >= d[0]))
      {
         /* mpn_sub_n(r, r, d, n) */
         sub_ddmmss(r[1], r[0], r[1], r[0], d[1], d[0]);
      }
   }
   else if (n == 3)
   {
      _flint_mpn_mulmod_preinvn_small(r, a, b, 3, d, dinv, norm);
   }
   else if (n == 4)
   {
      _flint_mpn_mulmod_preinvn_small(r, a, b, 4, d, dinv, norm);
   }
   else
   {
     mp_ptr t;
     TMP_INIT;

     TMP_START;
     t = TMP_ALLOC(5*n*sizeof(mp_limb_t));

      if (a == b)
         flint_mpn_sqr(t, a, n);
      else
         flint_mpn_mul_n(t, a, b, n);

      if (norm)
         mpn_rshift(t, t, 2*n, norm);

      flint_mpn_mul_or_mulhigh_n(t + 3*n, t + n, dinv, n);
      mpn_add_n(t + 4*n, t + 4*n, t + n, n);

      /* note: we rely on the fact that mul_or_mullow_n actually
               writes at least n + 1 limbs */
      flint_mpn_mul_or_mullow_n(t + 2*n, t + 4*n, d, n);
      cy = t[n] - t[3*n] - mpn_sub_n(r, t, t + 2*n, n);

      while (cy > 0)
         cy -= mpn_sub_n(r, r, d, n);

      if (mpn_cmp(r, d, n) >= 0)
         mpn_sub_n(r, r, d, n);

      FLINT_ASSERT(mpn_cmp(r, d, n) < 0);

     TMP_END;
   }
}

void flint_mpn_mulmod_preinvn_2(mp_ptr r,
        mp_srcptr a, mp_srcptr b,
        mp_srcptr d, mp_srcptr dinv, ulong norm)
{
    mp_limb_t cy, b0, b1, r0, r1;
    mp_limb_t t[10];

    if (norm)
    {
        /* mpn_lshift(b, b, n, norm) */
        b0 = (b[0] << norm);
        b1 = (b[1] << norm) | (b[0] >> (FLINT_BITS - norm));
    }
    else
    {
        b0 = b[0];
        b1 = b[1];
    }

    /* mpn_mul_n(t, a, b, n) */
    FLINT_MPN_MUL_2X2(t[3], t[2], t[1], t[0], a[1], a[0], b1, b0);

    /* mpn_mul_n(t + 3*n, t + n, dinv, n) */
    FLINT_MPN_MUL_2X2(t[9], t[8], t[7], t[6], t[3], t[2], dinv[1], dinv[0]);

    /* mpn_add_n(t + 4*n, t + 4*n, t + n, n) */
    add_ssaaaa(t[9], t[8], t[9], t[8], t[3], t[2]);

    /* mpn_mul_n(t + 2*n, t + 4*n, d, n) */
    FLINT_MPN_MUL_3P2X2(t[6], t[5], t[4], t[9], t[8], d[1], d[0]);

    /* cy = t[n] - t[3*n] - mpn_sub_n(r, t, t + 2*n, n) */
    sub_dddmmmsss(cy, r1, r0, t[2], t[1], t[0], t[6], t[5], t[4]);

    while (cy > 0)
    {
        /* cy -= mpn_sub_n(r, r, d, n) */
        sub_dddmmmsss(cy, r1, r0, cy, r1, r0, 0, d[1], d[0]);
    }

    if ((r1 > d[1]) || (r1 == d[1] && r0 >= d[0]))
    {
        /* mpn_sub_n(r, r, d, n) */
        sub_ddmmss(r1, r0, r1, r0, d[1], d[0]);
    }

    if (norm)
    {
        r[0] = (r0 >> norm) | (r1 << (FLINT_BITS - norm));
        r[1] = (r1 >> norm);
    }
    else
    {
        r[0] = r0;
        r[1] = r1;
    }
}

void flint_mpn_fmmamod_preinvn(mp_ptr r,
        mp_srcptr a, mp_srcptr b,
        mp_srcptr e, mp_srcptr f,
        mp_size_t n,
        mp_srcptr d, mp_srcptr dinv, ulong norm)
{
    mp_ptr t, u;
    ulong cy;
    TMP_INIT;

    TMP_START;
    t = TMP_ALLOC((7 * n) * sizeof(mp_limb_t));
    u = t + (5 * n);

    if (a == b)
        flint_mpn_sqr(t, a, n);
    else
        flint_mpn_mul_n(t, a, b, n);

    if (e == f)
        flint_mpn_sqr(u, e, n);
    else
        flint_mpn_mul_n(u, e, f, n);

    if (norm)
    {
        mpn_add_n(t, t, u, 2 * n);
        cy = mpn_lshift(t, t, 2 * n, norm);
    }
    else
    {
        cy = mpn_add_n(t, t, u, 2 * n);
    }

    if (cy != 0 || mpn_cmp(t + n, d, n) >= 0)
    {
        mpn_sub_n(t + n, t + n, d, n);
    }

    flint_mpn_mul_or_mulhigh_n(t + 3 * n, t + n, dinv, n);
    mpn_add_n(t + 4 * n, t + 4 * n, t + n, n);

    /* note: we rely on the fact that mul_or_mullow_n actually
           writes at least n + 1 limbs */
    flint_mpn_mul_or_mullow_n(t + 2 * n, t + 4 * n, d, n);
    cy = t[n] - t[3 * n] - mpn_sub_n(r, t, t + 2 * n, n);

    while (cy > 0)
        cy -= mpn_sub_n(r, r, d, n);

    if (mpn_cmp(r, d, n) >= 0)
        mpn_sub_n(r, r, d, n);

    FLINT_ASSERT(mpn_cmp(r, d, n) < 0);

    if (norm)
        mpn_rshift(r, r, n, norm);

    TMP_END;
}

void flint_mpn_fmmamod_preinvn_2(mp_ptr r,
        mp_srcptr a, mp_srcptr b,
        mp_srcptr e, mp_srcptr f,
        mp_srcptr d, mp_srcptr dinv, ulong norm)
{
    mp_limb_t cy, b0, b1, r0, r1;
    mp_limb_t f0, f1;
    mp_limb_t t[10], u[4];

    if (norm)
    {
        /* mpn_lshift(b, b, n, norm) */
        b0 = (b[0] << norm);
        b1 = (b[1] << norm) | (b[0] >> (FLINT_BITS - norm));
        f0 = (f[0] << norm);
        f1 = (f[1] << norm) | (f[0] >> (FLINT_BITS - norm));
    }
    else
    {
        b0 = b[0];
        b1 = b[1];
        f0 = f[0];
        f1 = f[1];
    }

    /* mpn_mul_n(t, a, b, n) */
    FLINT_MPN_MUL_2X2(t[3], t[2], t[1], t[0], a[1], a[0], b1, b0);
    /* mpn_mul_n(u, e, f, n) */
    FLINT_MPN_MUL_2X2(u[3], u[2], u[1], u[0], e[1], e[0], f1, f0);
    add_sssssaaaaaaaaaa(cy, t[3], t[2], t[1], t[0],
                         0, t[3], t[2], t[1], t[0],
                         0, u[3], u[2], u[1], u[0]);
    if (cy || mpn_cmp(t + 2, d, 2) >= 0)
        sub_ddmmss(t[3], t[2], t[3], t[2], d[1], d[0]);

    /* mpn_mul_n(t + 3*n, t + n, dinv, n) */
    FLINT_MPN_MUL_2X2(t[9], t[8], t[7], t[6], t[3], t[2], dinv[1], dinv[0]);

    /* mpn_add_n(t + 4*n, t + 4*n, t + n, n) */
    add_ssaaaa(t[9], t[8], t[9], t[8], t[3], t[2]);

    /* mpn_mul_n(t + 2*n, t + 4*n, d, n) */
    FLINT_MPN_MUL_3P2X2(t[6], t[5], t[4], t[9], t[8], d[1], d[0]);

    /* cy = t[n] - t[3*n] - mpn_sub_n(r, t, t + 2*n, n) */
    sub_dddmmmsss(cy, r1, r0, t[2], t[1], t[0], t[6], t[5], t[4]);

    while (cy > 0)
    {
        /* cy -= mpn_sub_n(r, r, d, n) */
        sub_dddmmmsss(cy, r1, r0, cy, r1, r0, 0, d[1], d[0]);
    }

    if ((r1 > d[1]) || (r1 == d[1] && r0 >= d[0]))
    {
        /* mpn_sub_n(r, r, d, n) */
        sub_ddmmss(r1, r0, r1, r0, d[1], d[0]);
    }

    if (norm)
    {
        r[0] = (r0 >> norm) | (r1 << (FLINT_BITS - norm));
        r[1] = (r1 >> norm);
    }
    else
    {
        r[0] = r0;
        r[1] = r1;
    }
}

