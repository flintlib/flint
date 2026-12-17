---
title: gr_ec.h
header: gr_ec.h
description: Elliptic curves over any generic commutative ring, as a generic additive group: the Weierstrass group law in Jacobian and affine coordinates, division polynomials, division by an integer, and point counting over finite fields and over Z/nZ.
category: Generic rings
order: 11
---

This module implements elliptic curves over a commutative ring $R$ given
by a generic context `gr_ctx_t` (see [](gr)). A curve is a Weierstrass
equation

$$
E : y^2 + a_1 x y + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6,
\qquad a_i \in R,
$$

whose discriminant is nonzero, and the elements of $E$ are its
projective points. The same code therefore serves curves over $\Q$ and over number
fields, over finite fields, over $\Z/n\Z$ with $n$ composite, over
polynomial rings, and over real and complex balls. The notation for the
invariants is that of [@Sil2009, III.1].

The general (long) Weierstrass equation is carried everywhere rather than
only its short form $y^2 = x^3 + a_4 x + a_6$, because in residue
characteristic 2 and 3 the short form is always singular, and because the
long form is what one meets when reducing a curve over $\Q$. The
coefficients $a_1, a_2, a_3$ being zero is detected at construction and
selects the cheaper formulas; see [](#models).

A curve is at the same time a `gr_ctx_t` whose elements are its points,
so the generic functions of [](gr) apply to them: see [](#generic).

Two things set this module apart from a library of curve arithmetic for a
fixed field. The first is that nothing assumes the base ring is a field:
the group law in Jacobian coordinates never divides, and over a ring that
is not a field a failure of the formulas exhibits a zero divisor rather
than being an error, which is exactly what elliptic curve primality
proving ([](ecpp)) and factoring ([](algorithms/number-theory/ecm)) need;
see [](#composite). The second is point counting, which chooses among a
naive count, baby-step giant-step, Schoof's algorithm and its Elkies and
Atkin improvements, complex multiplication and descent to a subfield or
to the prime factors of the modulus; see [](#counting).

The tutorial [](tutorials/number-theory/elliptic-curve-points) counts the
points of a curve over $\F_p$ by hand, without this module.

## Example {#example}

The program below builds a curve over $\F_p$, counts its points, and
checks that the cardinality annihilates a random point, first through the
functions of this module and then through the generic interface.

```c example name=gr_ec_count_points
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/gr.h>
#include <flint/gr_ec.h>

int main(void)
{
    gr_ctx_t Fp;
    gr_ec_ctx_t E;
    gr_ec_point_t P, Q;
    fmpz_t N;
    flint_rand_t state;

    flint_rand_init(state);
    fmpz_init(N);

    /* the prime field F_p; gr_ctx_init_nmod does not know that p is
       prime, so we tell it */
    GR_MUST_SUCCEED(gr_ctx_init_nmod(Fp, UWORD(1000003)));
    GR_MUST_SUCCEED(gr_ctx_set_is_field(Fp, T_TRUE));

    /* the curve y^2 = x^3 + 2x + 3 over it */
    GR_MUST_SUCCEED(gr_ec_ctx_init_short_weierstrass_si(E, Fp, 2, 3));
    gr_ctx_println(E);

    GR_MUST_SUCCEED(gr_ec_cardinality(N, E));
    flint_printf("number of points: ");
    fmpz_print(N);
    flint_printf("\n");

    gr_ec_point_init(P, E);
    gr_ec_point_init(Q, E);

    GR_MUST_SUCCEED(gr_ec_point_randtest(P, state, E));
    flint_printf("P is on the curve: %d\n",
        gr_ec_point_is_on_curve(P, E) == T_TRUE);

    GR_MUST_SUCCEED(gr_ec_point_mul_fmpz(Q, P, N, E));
    flint_printf("N P = O: %d\n", gr_ec_point_is_zero(Q, E) == T_TRUE);

    /* the same, through the generic interface */
    GR_MUST_SUCCEED(gr_ctx_cardinality_fmpz(N, E));
    GR_MUST_SUCCEED(gr_mul_fmpz(Q, P, N, E));
    flint_printf("gr_mul_fmpz agrees: %d\n", gr_is_zero(Q, E) == T_TRUE);
    flint_printf("gr_mul is not a curve operation: %d\n",
        gr_mul(Q, P, P, E) == GR_DOMAIN);

    gr_ec_point_clear(P, E);
    gr_ec_point_clear(Q, E);
    gr_ec_ctx_clear(E);
    gr_ctx_clear(Fp);
    fmpz_clear(N);
    flint_rand_clear(state);
    return 0;
}
```
```output
Elliptic curve with a-invariants [0, 0, 0, 2, 3] over Integers mod 1000003 (_gr_nmod)
number of points: 999708
P is on the curve: 1
N P = O: 1
gr_mul_fmpz agrees: 1
gr_mul is not a curve operation: 1
```

## Models and coordinates {#models}

::: type
gr_ec_model_t

The shape of the equation, which selects the formulas used for the group
law, the division polynomials and the invariants. It is set when the
curve is created and cannot be changed afterwards.

- `GR_EC_SHORT_WEIERSTRASS`: $y^2 = x^3 + a_4 x + a_6$, that is
  $a_1 = a_2 = a_3 = 0$.
- `GR_EC_LONG_WEIERSTRASS`: the general equation.

A curve created with $a_1$, $a_2$ and $a_3$ provably zero gets the short
model, and any other curve the long one, so the short formulas are used
whenever they apply without the caller having to ask. Several point
counting algorithms are written only for the short model, which is no
restriction in residue characteristic above 3, where every curve has a
short model.
:::

::: type
gr_ec_coords_t

Which group law to run: `GR_EC_JACOBIAN` or `GR_EC_AFFINE`. This is a
property of the context and not of a point; points are stored the same
way either way (see [](#point-type)).

Jacobian coordinates avoid all division, and are what one wants over a
finite ring, where an inversion costs far more than the handful of extra
multiplications they ask for. Over a field in which an inversion costs no
more than a few multiplications, and above all one where the size of an
element grows with the arithmetic, the projective representation of a
point carries a common factor that nothing ever removes, and the affine
law, which divides it out at every step, is both smaller and faster.
$\Q$ is the case to keep in mind.

The default is therefore `GR_EC_AFFINE` when the base ring is known to be
a field and is not known to be finite, that is for $\Q$ and its
extensions and for the real and complex fields, and `GR_EC_JACOBIAN`
otherwise. Nothing about the choice is a matter of correctness: both laws
compute in the same group, and `gr_ec_ctx_set_coords` overrides it.
:::

## Types and macros {#types}

::: type
gr_ec_ctx_struct
gr_ec_ctx_t

A curve. This is the same type as `gr_ctx_struct`, and a `gr_ec_ctx_t` may
be passed to any function taking a `gr_ctx_t`; the curve data is stored
inside the context object.
:::

::: type
_gr_ec_ctx_struct

The curve data held in a context: the base ring `base_ring` (a pointer,
not a copy), the vector `coeffs` of `GR_EC_CTX_NUM_COEFFS` elements of the
base ring holding $a_1, a_2, a_3, a_4, a_6, b_2, b_4, b_6, b_8, \Delta$,
the `model` and `coords` described above, and the number of points
`cardinality`, which is zero as long as it is not known.
:::

::: macro
GR_EC_CTX_NUM_COEFFS

The number of base ring elements a curve stores, that is 10.
:::

::: macro
GR_EC_CTX(ctx)
GR_EC_ELEM_CTX(ctx)
GR_EC_SIZEOF_ELEM(ctx)
GR_EC_COEFF(ctx, i)

The curve data of `ctx` as a `_gr_ec_ctx_struct *`, its base ring as a
`gr_ctx_struct *`, the size of an element of the base ring, and a pointer
to the coefficient of index `i` ($0 \le i <$ `GR_EC_CTX_NUM_COEFFS`).
:::

::: macro
GR_EC_A1(ctx)
GR_EC_A2(ctx)
GR_EC_A3(ctx)
GR_EC_A4(ctx)
GR_EC_A6(ctx)
GR_EC_B2(ctx)
GR_EC_B4(ctx)
GR_EC_B6(ctx)
GR_EC_B8(ctx)
GR_EC_DISC(ctx)

Pointers to the invariants $a_1, \ldots, a_6$, $b_2, \ldots, b_8$ and the
discriminant $\Delta$ stored in `ctx`. They are read-only: changing a
coefficient would leave the derived ones and the cached number of points
inconsistent. Use `gr_ec_a_invariants` and its companions to obtain
copies.
:::

::: type
gr_ec_point_struct
gr_ec_point_t

A point, holding three coordinates $(X : Y : Z)$ of the base ring in a
single allocation. There is only one point type; see below.
:::

::: macro
GR_EC_POINT_X(P, ctx)
GR_EC_POINT_Y(P, ctx)
GR_EC_POINT_Z(P, ctx)

Pointers to the coordinates of `P`.
:::

### Points {#point-type}

A point is a triple $(X : Y : Z)$ of the weighted projective plane with
weights $(2, 3, 1)$, standing for the affine point $(X/Z^2, Y/Z^3)$. Two
triples are the same point when $X_1 Z_2^2 = X_2 Z_1^2$ and
$Y_1 Z_2^3 = Y_2 Z_1^3$.

$Z = 0$ is exactly the point at infinity $\mathcal{O}$, the identity of
the group. This is not a convention but a consequence of the formulas:
the group law produces $Z = 0$ on its own in each of the cases where the
answer is the identity, which is why none of the routines needs a flag
for it and why there is no `is_infinity` field. The canonical
representative written by `gr_ec_point_zero` is $(0 : 0 : 0)$, and any
other triple with $Z = 0$ compares equal to it.

A point with $Z = 1$ is called *normalized*; it is an affine point, and
there is no separate type for affine points. `gr_ec_point_normalize`
produces one, `gr_ec_point_is_normalized` recognises one, and
`gr_ec_point_write` prints one as the pair $(x, y)$ it stands for.

The homogeneous form of the Weierstrass equation for these weights is

$$
Y^2 + a_1 X Y Z + a_3 Y Z^3
  = X^3 + a_2 X^2 Z^2 + a_4 X Z^4 + a_6 Z^6,
$$

which is what `gr_ec_point_is_on_curve` tests. Note that every triple with
$Z = 0$ and $Y^2 = X^3$ satisfies it, the identity $(0 : 0 : 0)$ included.

## Contexts {#contexts}

::: function
int gr_ec_ctx_init(gr_ec_ctx_t ctx, gr_ctx_t base_ring, gr_srcptr a1, gr_srcptr a2, gr_srcptr a3, gr_srcptr a4, gr_srcptr a6)
int gr_ec_ctx_init_si(gr_ec_ctx_t ctx, gr_ctx_t base_ring, slong a1, slong a2, slong a3, slong a4, slong a6)
int gr_ec_ctx_init_short_weierstrass(gr_ec_ctx_t ctx, gr_ctx_t base_ring, gr_srcptr a4, gr_srcptr a6)
int gr_ec_ctx_init_short_weierstrass_si(gr_ec_ctx_t ctx, gr_ctx_t base_ring, slong a4, slong a6)

Initialise `ctx` as the curve with the given coefficients over
`base_ring`. The `short_weierstrass` versions set
$a_1 = a_2 = a_3 = 0$, and the `si` versions take the coefficients as
`slong` integers mapped into the base ring.

The base ring is not copied and must stay valid until `ctx` is cleared.
The $b$-invariants, the discriminant and the model are computed at this
point.

Return `GR_DOMAIN` if `base_ring` is known not to be a commutative ring,
or if the discriminant is zero, so that a context, once created, is a
genuine elliptic curve. On any failure the context is cleared before
returning and must not be cleared again.
:::

::: function
int gr_ec_ctx_init_randtest(gr_ec_ctx_t ctx, flint_rand_t state, gr_ctx_t base_ring)

Initialise `ctx` as a random nonsingular curve over `base_ring`, for
testing; the short and the long model are drawn with equal probability.
Up to 20 attempts are made. Returns `GR_DOMAIN` if `base_ring` is known
not to be a commutative ring, and `GR_UNABLE` if every attempt gives a
singular curve or fails in the base ring; as above, the context is
cleared on failure.
:::

::: function
void gr_ec_ctx_clear(gr_ec_ctx_t ctx)

Free the curve. This is the same as `gr_ctx_clear`.
:::

::: function
gr_ctx_struct * gr_ec_ctx_base_ring(gr_ec_ctx_t ctx)
gr_ec_model_t gr_ec_ctx_model(gr_ec_ctx_t ctx)
gr_ec_coords_t gr_ec_ctx_coords(gr_ec_ctx_t ctx)

The base ring, the model and the coordinates of `ctx`.
:::

::: function
void gr_ec_ctx_set_coords(gr_ec_ctx_t ctx, gr_ec_coords_t coords)

Choose the group law `ctx` runs; see [](#models) for the default and for
what the choice is worth. This changes no result, only the time and the
size of the intermediate values. It modifies `ctx`, so it must not be
called while another thread is using the same curve.
:::

## The curve as a generic domain {#generic}

A `gr_ec_ctx_t` is a `gr_ctx_t` whose elements are the points of the
curve, of type `gr_ec_point_t`. The domain is the group $E(R)$, written
additively:

- `gr_init`, `gr_clear`, `gr_swap`, `gr_set`, `gr_equal`, `gr_write` and
  `gr_randtest` are the corresponding `gr_ec_point_` functions;
- `gr_zero` is the point at infinity and `gr_is_zero` recognises it;
- `gr_add`, `gr_sub` and `gr_neg` are the group law, and `gr_mul_two` is
  the doubling;
- `gr_mul_ui`, `gr_mul_si`, `gr_mul_fmpz`, `gr_mul_2exp_si` and
  `gr_mul_2exp_fmpz` are the action of $\Z$ on the group;
- `gr_ctx_cardinality_fmpz` is the number of points: the count stored in
  the curve if there is one, and otherwise the same computation as
  `gr_ec_cardinality` but without storing the result. No `gr` method
  modifies a curve, so the generic interface stays usable from several
  threads.

The operations that exist only in a ring return `GR_DOMAIN`: `gr_one`,
`gr_neg_one`, `gr_mul`, `gr_sqr`, `gr_div`, `gr_inv`, the powers
`gr_pow_ui` and its companions, and the conversions `gr_set_ui`,
`gr_set_si`, `gr_set_fmpz`, `gr_set_fmpq` and `gr_set_str`. There is in
particular no way to parse a point from a string, and points must be
created with the functions of this module, such as
`gr_ec_point_set_affine` or `gr_ec_point_lift_x`.

The context predicates say that a curve is not a ring, not a field and
not canonical; it is exact and threadsafe exactly when the base ring is,
and `gr_ctx_is_finite` returns `T_TRUE` over a finite base ring and
`T_UNKNOWN` otherwise (a curve can have finitely many points over an
infinite ring: $y^2 = x^3 - x$ has four over $\Q$). `gr_ctx_base`
returns the base ring.

Since the curve is an ordinary generic domain, it can be used in the
generic containers: a `gr_vec_t` of points, a `gr_mat_t` over the curve,
and so on, as far as the operations those need exist.

## Curve invariants {#invariants}

::: function
int gr_ec_a_invariants(gr_ptr a1, gr_ptr a2, gr_ptr a3, gr_ptr a4, gr_ptr a6, gr_ec_ctx_t ctx)

Set the outputs to the coefficients of the equation of `ctx`.
:::

::: function
int gr_ec_b_invariants(gr_ptr b2, gr_ptr b4, gr_ptr b6, gr_ptr b8, gr_ec_ctx_t ctx)

Set the outputs to the stored
$b_2 = a_1^2 + 4 a_2$, $b_4 = 2 a_4 + a_1 a_3$, $b_6 = a_3^2 + 4 a_6$ and
$b_8 = a_1^2 a_6 + 4 a_2 a_6 - a_1 a_3 a_4 + a_2 a_3^2 - a_4^2$.
:::

::: function
int gr_ec_c_invariants(gr_ptr c4, gr_ptr c6, gr_ec_ctx_t ctx)

Set the outputs to $c_4 = b_2^2 - 24 b_4$ and
$c_6 = -b_2^3 + 36 b_2 b_4 - 216 b_6$. These are computed on demand and
not stored.
:::

::: function
int gr_ec_discriminant(gr_ptr res, gr_ec_ctx_t ctx)

Set `res` to the stored discriminant
$\Delta = -b_2^2 b_8 - 8 b_4^3 - 27 b_6^2 + 9 b_2 b_4 b_6$.
:::

::: function
int gr_ec_j_invariant(gr_ptr res, gr_ec_ctx_t ctx)

Set `res` to the $j$-invariant $c_4^3 / \Delta$. Returns `GR_DOMAIN` if
$\Delta$ is known not to be invertible, and whatever the division in the
base ring returns otherwise, so `GR_UNABLE` over a ring that cannot
divide.
:::

::: function
truth_t gr_ec_is_smooth(gr_ec_ctx_t ctx)

Whether the curve is nonsingular over its base ring. Returns
`T_UNKNOWN` when the base ring cannot decide.

Over an integral domain this asks whether $\Delta \ne 0$, and since a
curve with $\Delta = 0$ cannot be created in the first place it is then
always `T_TRUE`. Over a ring with zero divisors that is not enough: a
curve over $\Z/n\Z$ whose discriminant is a zero divisor reduces to a
singular curve modulo some prime factor of $n$, although $\Delta \ne 0$
in $\Z/n\Z$. What is asked there is that $\Delta$ is a unit. Such a
curve can be created, `gr_ec_is_smooth` returns `T_FALSE` for it, and
$\gcd(\Delta, n)$ is a proper factor of $n$.
:::

## Division polynomials {#divpoly}

The division polynomials $\psi_n$ describe the $n$-torsion: a finite point
$P$ satisfies $nP = \mathcal{O}$ exactly when $\psi_n(P) = 0$. For odd
$n$, $\psi_n$ is a polynomial in $x$ alone; for even $n$ it is
$\psi_2 = 2y + a_1 x + a_3$ times a polynomial in $x$. The functions here
return the univariate

$$
\Psi_n = \psi_n \ (n \text{ odd}), \qquad
\Psi_n = \psi_n / \psi_2 \ (n \text{ even}),
$$

so that the result lies in $R[x]$ for every $n$; in particular
$\Psi_0 = 0$ and $\Psi_1 = \Psi_2 = 1$, and $\deg \Psi_n$ is about
$n^2/2$. PARI/GP's `elldivpol` returns $\Psi_n \psi_2^2$ for even $n$.

Writing $W = \psi_2^2 = 4x^3 + b_2 x^2 + 2 b_4 x + b_6$, the recursions
used are

$$
\begin{aligned}
\Psi_{2m} &= \Psi_m (\Psi_{m+2} \Psi_{m-1}^2 - \Psi_{m-2} \Psi_{m+1}^2), \\
\Psi_{2m+1} &= \Psi_{m+2} \Psi_m^3 - W^2 \Psi_{m-1} \Psi_{m+1}^3
   && (m \text{ odd}), \\
\Psi_{2m+1} &= W^2 \Psi_{m+2} \Psi_m^3 - \Psi_{m-1} \Psi_{m+1}^3
   && (m \text{ even}),
\end{aligned}
$$

which contain no division and are therefore valid over any commutative
ring, characteristic 2 and 3 included.

::: function
int gr_ec_psi2_sqr(gr_poly_t res, gr_ec_ctx_t ctx)

Set `res` to $\psi_2^2 = 4x^3 + b_2 x^2 + 2 b_4 x + b_6$.
:::

::: function
int gr_ec_division_poly(gr_poly_t res, ulong n, gr_ec_ctx_t ctx)

Set `res` to $\Psi_n$.

::: details
A single $\Psi_n$ does not need the whole table. The recursions above
reach from $n$ only to an interval of about ten indices around $n/2$, and
from there to one around $n/4$, and so on: 55 polynomials are enough for
$n = 1000$ instead of 1001, and 132 for $n = 10^6$. The implementation
walks the intervals top down, marks exactly which indices are needed,
evaluates bottom up and frees each level once the next has been built.
The cost is then dominated by the last step, $O(M(n^2))$ coefficient
operations rather than the $O(n M(n^2))$ of building the table.

Returns `GR_UNABLE` when $n^2$ would overflow a `slong`, and whatever the
base ring returns otherwise.
:::
:::

::: function
int gr_ec_division_poly_vec(gr_poly_struct * res, slong len, gr_ec_ctx_t ctx)

Set the entries of `res` to $\Psi_0, \ldots, \Psi_{len-1}$, each of which
must have been initialised. This applies the recursions in order and is
much faster than calling `gr_ec_division_poly` for each index, but it
needs all of them in memory at once.
:::

## Point counting {#counting}

The functions in this section compute the number of points of the curve.
Over a finite field $\F_q$ this is $\#E(\F_q) = q + 1 - t$ with
$|t| \le 2\sqrt q$ by Hasse's theorem [@Sil2009, Theorem V.1.1], and over
$\Z/n\Z$ it is the product described under `gr_ec_cardinality_crt`.

The specialised functions each have their own domain, listed below, and
`gr_ec_cardinality` dispatches among them. They return `GR_DOMAIN` when
the curve is outside the domain of the algorithm in a way the caller
should know about (the base ring is not known to be a field when the
algorithm needs one, or the characteristic or the model is wrong for it),
and `GR_UNABLE` when the algorithm applies in principle but declines:
too large an input, a curve without the special structure it exploits, or
a group it cannot resolve. A caller trying several algorithms should
treat both the same way.

Being *known* to be a field matters: a residue ring created with
`gr_ctx_init_nmod` or `gr_ctx_init_fmpz_mod` does not test its modulus
for primality, and point counting over it will take the $\Z/n\Z$ route
unless `gr_ctx_set_is_field` has been called.

::: function
int gr_ec_cardinality(fmpz_t res, gr_ec_ctx_t ctx)

Set `res` to the number of points of the curve, choosing an algorithm
automatically, and store it in `ctx` so that later calls are free.

::: details
If the base ring is not known to be a field, this is
`gr_ec_cardinality_crt`. Otherwise, with $q$ the size of the field:

1. for $q \le 10^4$, `gr_ec_cardinality_naive`, which is then the
   fastest;
2. `gr_ec_cardinality_subfield` and `gr_ec_cardinality_cm`, both of which
   are cheap tests that answer at once or decline;
3. over an `fmpz_mod` base ring small enough for `mpn_mod`, the same
   curve is counted over the faster representation;
4. `gr_ec_cardinality_sea`, which beats baby-step giant-step from about
   24 bits on;
5. `gr_ec_cardinality_bsgs`, which covers what SEA does not: the long
   model and characteristic 2 and 3;
6. `gr_ec_cardinality_naive` again, up to $q \le 10^8$, for the groups of
   small exponent on which baby-step giant-step gives up.

The stored count is used to reduce the scalar in
`gr_ec_point_mul_fmpz` and to split the problem in
`gr_ec_point_div_fmpz`. Storing it modifies `ctx`, so this must not be
called while another thread is using the same curve; the generic
`gr_ctx_cardinality_fmpz` computes the same value without storing it.
:::
:::

::: function
int gr_ec_set_cardinality(gr_ec_ctx_t ctx, const fmpz_t N)

Store `N` as the number of points of the curve, for a caller who knows it
from elsewhere.

`N` is checked against the Hasse bound over a finite field, against a
naive count for $q \le 10^4$, and by multiplying up to 20 random points
by it; `GR_DOMAIN` is returned if any of these finds `N` wrong, if `N` is
not positive, or if a different value is already stored (storing the same
value again succeeds). These checks cannot prove `N` correct, so a wrong
value that passes them will silently produce wrong results later. This
modifies `ctx` and must not race with other uses of the curve.
:::

::: function
int gr_ec_cardinality_naive(fmpz_t res, gr_ec_ctx_t ctx)

Count the points by walking over all $x \in \F_q$ and counting the
solutions $y$ of the quadratic $y^2 + by = c$, where $b = a_1 x + a_3$
and $c = x^3 + a_2 x^2 + a_4 x + a_6$. In odd characteristic the number
of solutions is read off the discriminant $b^2 + 4c$. In characteristic
2 there are two solutions when the absolute trace of $c/b^2$ vanishes
and none otherwise, and one solution when $b = 0$, squaring being a
bijection there.

Any model and any characteristic, over a base ring known to be a finite
field, including an extension field, over whose elements it iterates by
an odometer on the coefficients in the generator. Takes $O(q)$ operations;
returns `GR_UNABLE` for $q > 10^8$, and `GR_DOMAIN` if the base ring is
not known to be a field.
:::

::: function
int gr_ec_cardinality_bsgs(fmpz_t res, gr_ec_ctx_t ctx)

Count the points by the baby-step giant-step method of Shanks and Mestre
[@Sha1971; @Coh1996, 7.4], in $O(q^{1/4})$ group operations and
$O(q^{1/4})$ space.

Any model and any characteristic, over a base ring known to be a finite
field; `GR_DOMAIN` otherwise.

::: details
The candidates for $\#E$ are the $N$ in the Hasse interval, and $N P =
\mathcal{O}$ for a random point $P$ is a discrete logarithm that
baby-step giant-step solves in about $\sqrt{4\sqrt q}$ operations. The
baby-step table is keyed on a hash of the $x$-coordinate, so that one
lookup covers both signs, and a hit is only a candidate: it is confirmed
by $N P = \mathcal{O}$ and used as a multiple of the order of $P$. The
exact orders of the points drawn are accumulated into their least common
multiple $L$, and the answer is taken only once exactly one candidate in
the Hasse interval is divisible by $L$. The true order always is such a
candidate, so the result is proved whatever hash collisions occur.

Internally the same routine searches an arithmetic progression of
candidates, which is what makes the tail of Schoof's and Elkies' loops
cheap. `GR_UNABLE` is returned when no point resolves the question, which
happens for groups whose exponent is small against the Hasse interval.
:::
:::

::: function
int gr_ec_cardinality_schoof(fmpz_t res, gr_ec_ctx_t ctx)
int gr_ec_cardinality_sea(fmpz_t res, gr_ec_ctx_t ctx)

Count the points by Schoof's algorithm [@Sch1985; @Sch1995], respectively
by the Schoof-Elkies-Atkin variant, in time polynomial in $\log q$.

Short model only, over a base ring known to be a finite field of
characteristic above 3; `GR_DOMAIN` otherwise. This is no restriction in
characteristic above 3, where every curve has a short model, but it does
mean that characteristic 2 and 3 are left to the methods above.

::: details
For each small prime $l$, $t \bmod l$ comes from the action of Frobenius
on the $l$-torsion, where $\phi^2 - t\phi + q = 0$: the generic point is
handled in $\F_q[x]/(\psi_l)$ and $\phi^2(P) + (q \bmod l) P$ is matched
against $t \phi(P)$. The search for $t \bmod l$ is itself a baby-step
giant-step rather than a scan, because each candidate costs an inversion
in $\F_q[x]/(\psi_l)$, which dominates everything else. When $\psi_l$ is
reducible an inversion can fail; the failed extended gcd hands over a
proper factor, the equation still holds modulo it, and the computation
restarts in the smaller ring.

The loop over $l$ stops before the product of the primes covers the Hasse
interval: what is left is an arithmetic progression of candidates that
baby-step giant-step searches in about their square root of group
operations, and the primes at the top of the range cost far more than
that. This remains a proof.

`gr_ec_cardinality_sea` is the same loop with Elkies' step offered first.
At an Elkies prime, where $E$ has a rational $l$-isogeny, the torsion ring
is $\F_q[x]/(h)$ for the kernel polynomial $h$ of degree $(l-1)/2$ rather
than $(l^2-1)/2$. At an Atkin prime there is no such $h$; Schoof's step
still runs for $l \le 11$, and above that $l$ is skipped, keeping only
Atkin's restriction of $t \bmod l$ to a small set of residues, which the
final baby-step giant-step search takes into account.
:::
:::

::: function
int gr_ec_cardinality_cm(fmpz_t res, gr_ec_ctx_t ctx)

Count the points of a curve whose $j$-invariant is that of a curve with
complex multiplication by an imaginary quadratic order of small
discriminant, for which the trace is given by a norm equation instead of
being searched for.

Short model over a prime field $\F_p$ with $p > 3$; `GR_DOMAIN` if the
base ring is not known to be a field, `GR_UNABLE` for a curve the method
does not recognise.

::: details
For the thirteen discriminants $D$ of class number one the Hilbert class
polynomial is linear, so $j(E) = j_D$ is exactly the statement that $E$
has that complex multiplication, and then $4p = t^2 + |D| v^2$ has a
solution, found by Cornacchia's algorithm (`qfb_cornacchia`). Supersingular
curves are the same story with $t = 0$, which is what happens when $D$ is
not a square modulo $p$.

Cornacchia gives only $|t|$, and which twist with this $j$-invariant the
curve is has to be decided separately; none of the thirteen cases needs a
scalar multiplication for that. For $j = 0$ and $j = 1728$ the sextic and
quartic residue characters of the coefficient pick the twist out, at the
cost of one exponentiation; these are classical evaluations of Jacobi
sums [@IR1990, 18]. For the other eleven only the quadratic twist exists,
and two Jacobi or Legendre symbols decide the sign of $t$ [@RubSil2010].

The orders of class number 2, 3 and 4 (discriminants down to $-1555$) are
covered as well, by a table of their Hilbert class polynomials, from 40
bits on; below that a whole count costs little more than evaluating the
table. There the few candidate traces that the norm equation leaves are
separated by testing them against random points, and the answer is taken
only when one of them survives.
:::
:::

::: function
int gr_ec_cardinality_subfield(fmpz_t res, gr_ec_ctx_t ctx)

Count the points of a curve over $\F_{p^n}$, $n > 1$, all of whose
coefficients lie in the prime field, by counting over $\F_p$ and lifting.

`GR_UNABLE` for a base ring that is not an extension field or a curve
whose coefficients do not all lie in $\F_p$.

::: details
Such a curve has the same Frobenius as the curve over $\F_p$: with
$\alpha, \beta$ the roots of $X^2 - tX + p$, the trace over $\F_{p^n}$ is
$\alpha^n + \beta^n$, given by the recurrence $t_0 = 2$, $t_1 = t$,
$t_k = t\,t_{k-1} - p\,t_{k-2}$. The count over $\F_p$ goes through the
ordinary dispatch, so the complex multiplication shortcut and everything
else applies there. Curves defined over an intermediate field are not
handled, since `gr` does not provide the embeddings needed to map their
coefficients down.
:::
:::

::: function
int gr_ec_cardinality_crt(fmpz_t res, gr_ec_ctx_t ctx)

Count the points of a curve over $\Z/N\Z$ by counting modulo each prime
factor of $N$:

$$
\#E(\Z/N\Z) = \prod_{p^k \| N} p^{k-1} \#E(\F_p),
$$

which holds because the group splits by the Chinese remainder theorem and
the reduction from $\Z/p^k\Z$ to $\F_p$ is onto with a kernel of $p^{k-1}$
points.

The base ring must be one of the residue ring types (`nmod`, `nmod8`,
`nmod32`, `fmpz_mod`, `mpn_mod`); `GR_DOMAIN` otherwise, and also when
$\Delta$ is not a unit modulo $N$, which is tested by a gcd rather than
by `gr_is_invertible` because not every residue ring type can answer that
for a composite modulus. $N$ is factored completely up to 128 bits, and
above that only if removing its small prime factors leaves a prime power;
`GR_UNABLE` if that fails or if a factor cannot be proved prime. Each
$\#E(\F_p)$ is computed over the fastest representation of $\F_p$
available, not over the original base ring.
:::

## Points {#points}

::: function
void gr_ec_point_init(gr_ec_point_t P, gr_ec_ctx_t ctx)
void gr_ec_point_clear(gr_ec_point_t P, gr_ec_ctx_t ctx)
void gr_ec_point_swap(gr_ec_point_t P, gr_ec_point_t Q, gr_ec_ctx_t ctx)

Initialise `P` to the point at infinity, free it, or exchange `P` and `Q`
efficiently.
:::

::: function
int gr_ec_point_set(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)
int gr_ec_point_zero(gr_ec_point_t res, gr_ec_ctx_t ctx)

Set `res` to `P`, or to the point at infinity $(0 : 0 : 0)$.
:::

::: function
int _gr_ec_point_set_affine(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_ec_ctx_t ctx)
int gr_ec_point_set_affine(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_ec_ctx_t ctx)

Set `res` to the normalized point $(x : y : 1)$. The version without the
underscore checks that the point is on the curve, returning `GR_DOMAIN`
if it is not and `GR_UNABLE` if the base ring cannot tell.
:::

::: function
int _gr_ec_point_set_xyz(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_srcptr z, gr_ec_ctx_t ctx)
int gr_ec_point_set_xyz(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_srcptr z, gr_ec_ctx_t ctx)

Set `res` to the point $(x : y : z)$, which stands for the affine point
$(x/z^2, y/z^3)$. The version without the underscore checks the
homogeneous equation, returning `GR_DOMAIN` if it fails and `GR_UNABLE`
if the base ring cannot tell; $z = 0$ is accepted when $y^2 = x^3$, since
that is the point at infinity.
:::

::: function
int gr_ec_point_get_affine(gr_ptr x, gr_ptr y, const gr_ec_point_t P, gr_ec_ctx_t ctx)

Set `x` and `y` to the affine coordinates $X/Z^2$ and $Y/Z^3$ of `P`.
Returns `GR_DOMAIN` if `P` is the point at infinity, `GR_UNABLE` if that
cannot be decided, and otherwise whatever inverting $Z$ in the base ring
returns.
:::

::: function
int gr_ec_point_normalize(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)

Set `res` to the representative of `P` with $Z = 1$. The point at infinity
is allowed and gives $(0 : 0 : 0)$; a point that is already normalized is
copied. Otherwise this fails like `gr_ec_point_get_affine`.

Over $\Z/n\Z$ with $n$ composite, a failure here is informative: see
[](#composite).
:::

::: function
int gr_ec_point_lift_x(gr_ec_point_t res, gr_srcptr x, gr_ec_ctx_t ctx)

Set `res` to a normalized point with affine $x$-coordinate `x`, that is,
solve the Weierstrass equation for $y$.

For the short model this is a square root of $x^3 + a_4 x + a_6$. For the
long model it is a square root $w$ of $4x^3 + b_2 x^2 + 2 b_4 x + b_6$,
which is $\psi_2^2$, followed by $y = (w - a_1 x - a_3)/2$, so 2 must be
invertible there.
Returns `GR_DOMAIN` if there is no such point, and `GR_UNABLE` if the base
ring cannot take square roots. Which of the two points over `x` is
returned is up to the base ring's `gr_sqrt`; the other is its negative.
:::

::: function
truth_t gr_ec_point_is_zero(const gr_ec_point_t P, gr_ec_ctx_t ctx)
truth_t gr_ec_point_is_normalized(const gr_ec_point_t P, gr_ec_ctx_t ctx)

Whether $Z$ is zero, so that `P` is the point at infinity, and whether
$Z$ is one, so that `P` is affine.
:::

::: function
truth_t gr_ec_point_equal(const gr_ec_point_t P, const gr_ec_point_t Q, gr_ec_ctx_t ctx)

Whether `P` and `Q` are the same point, tested as
$X_1 Z_2^2 = X_2 Z_1^2$ and $Y_1 Z_2^3 = Y_2 Z_1^3$. Both hold whenever
$Z_1 = Z_2 = 0$, so the point at infinity needs no special case. Over a
ring that is not an integral domain the answer is only as meaningful as
the representation: `T_TRUE` means the two triples agree modulo every
prime of the ring, but `T_FALSE` only means that they differ modulo at
least one, and they may well agree modulo the others.
:::

::: function
truth_t gr_ec_point_is_on_curve(const gr_ec_point_t P, gr_ec_ctx_t ctx)

Whether `P` satisfies the homogeneous Weierstrass equation given in
[](#point-type). `T_TRUE` for the point at infinity.
:::

::: function
int gr_ec_point_write(gr_stream_t out, const gr_ec_point_t P, gr_ec_ctx_t ctx)
int gr_ec_point_print(const gr_ec_point_t P, gr_ec_ctx_t ctx)

Write `P` to a stream or to standard output: `O` for the point at
infinity, `(x, y)` for a normalized point, and `(X : Y : Z)` otherwise.
There is no corresponding reader; points are built from their
coordinates.
:::

::: function
int gr_ec_point_randtest(gr_ec_point_t res, flint_rand_t state, gr_ec_ctx_t ctx)

Set `res` to a random point of the curve, for testing. Random
$x$-coordinates are lifted until one works; over a finite base ring, if
that fails (lifting needs a square root, and in residue characteristic 2
a division by 2), random pairs $(x, y)$ are tried instead. In Jacobian
coordinates the point is then scaled to a random representative
$(u^2 X : u^3 Y : u Z)$ with $u$ a unit, so that callers are tested
against unnormalized input.

Returns a status other than `GR_SUCCESS`, and sets `res` to the point at
infinity, if no point was found; the `gr_randtest` method of the curve
turns that into the point at infinity and success, since `gr_randtest`
must succeed.
:::

## The group law {#group-law}

The group law is run in the coordinates the context selects; see
[](#models). The result is the same either way, and both laws accept
input in any representation, normalized or not.

The exceptional cases are handled by the formulas themselves wherever
possible. Jacobian doubling needs no case distinction at all: the new $Z$
is $Z D$ with $D = 2Y + a_1 X Z + a_3 Z^3$, so doubling the identity
($Z = 0$) gives the identity again, and doubling a point of order two
($D = 0$) gives the identity, which is the right answer. Jacobian
addition needs one test, on $H = U_2 - U_1$: $H = 0$ means the two points
have the same $x$, so they are equal or opposite, and only the first needs
different formulas, the second coming out as $Z_3 = 0$ by itself. An
identity among the inputs is the remaining case, since $P + \mathcal{O}$
is $P$ and not the $\mathcal{O}$ that $Z_3 = Z_1 Z_2 H$ would give.

A zero test that the base ring cannot decide makes these functions return
`GR_UNABLE`.

::: function
int gr_ec_point_neg(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)

Set `res` to $-P$: $(X : -Y : Z)$ for the short model, and
$(X : -Y - a_1 X Z - a_3 Z^3 : Z)$ in general.
:::

::: function
int gr_ec_point_add(gr_ec_point_t res, const gr_ec_point_t P, const gr_ec_point_t Q, gr_ec_ctx_t ctx)
int gr_ec_point_sub(gr_ec_point_t res, const gr_ec_point_t P, const gr_ec_point_t Q, gr_ec_ctx_t ctx)
int gr_ec_point_dbl(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx)

Set `res` to $P + Q$, $P - Q$ and $2P$. Aliasing is allowed.

::: details
In Jacobian coordinates, the chord through $P$ and $Q$ has slope
$r/(H Z_1 Z_2)$ with $H = U_2 - U_1$ and $r = S_2 - S_1$ as usual, and
taking $Z_3 = H Z_1 Z_2$ clears every denominator; the tangent at $P$ has
slope $M/(Z D)$ with $D = 2Y + a_1 X Z + a_3 Z^3$ and
$M = 3X^2 + 2 a_2 X Z^2 + a_4 Z^4 - a_1 Y Z$, and $Z_3 = Z D$ does the
same.
Both reduce to the classical short Weierstrass formulas
(`add-1998-cmo`, `dbl-2001-b`) when $a_1 = a_2 = a_3 = 0$.

In affine coordinates the inputs are normalized first if they are not
already, and the usual chord and tangent formulas are applied, with one
division each.
:::
:::

::: function
int gr_ec_point_mul_ui(gr_ec_point_t res, const gr_ec_point_t P, ulong n, gr_ec_ctx_t ctx)
int gr_ec_point_mul_si(gr_ec_point_t res, const gr_ec_point_t P, slong n, gr_ec_ctx_t ctx)
int gr_ec_point_mul_fmpz(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n, gr_ec_ctx_t ctx)

Set `res` to $nP$, for $n$ of either sign.

::: details
If the number of points is stored in the context and the base ring is a
field, `n` is first reduced modulo it; the count is never computed for
this purpose. Over a ring that is not a field the points need not form a
group, so no reduction is done.

In Jacobian coordinates the ladder is a width-$w$ non-adjacent form over
a table of odd multiples $P, 3P, 5P, \ldots$ ($w$ between 3 and 6
according to the size of $n$), normalized by Montgomery's trick with a
single inversion so that every addition in the main loop is a mixed
addition with $Z = 1$. For the short model the accumulator is kept in
modified Jacobian coordinates $(X, Y, Z, W)$ with $W = a_4 Z^4$
[@CohMiyOno1998]: carrying $W$ brings a doubling down from 10
multiplications to 8 and takes a mixed addition up from 11 to 13, which
pays because one addition falls to every $w + 1$ doublings. The $X$, $Y$
and $Z$ it computes are those of the plain formulas, so everything in
[](#composite) applies unchanged.

When that single inversion fails, which is what happens over a base ring
that is not a field, the computation falls back to a plain left-to-right
binary ladder through the public group law, which divides nowhere. In
affine coordinates the binary ladder is used directly.
:::
:::

::: function
int gr_ec_point_mul_2exp_si(gr_ec_point_t res, const gr_ec_point_t P, slong k, gr_ec_ctx_t ctx)
int gr_ec_point_mul_2exp_fmpz(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t k, gr_ec_ctx_t ctx)

Set `res` to $2^k P$ by repeated doubling. Returns `GR_DOMAIN` for
negative `k`, and `GR_UNABLE` if `k` does not fit in a `slong` (unless
`P` is the point at infinity, when the answer is the point at infinity
for every `k`).

A negative `k` would be point halving. That is a real operation on a
curve, but it is not single valued, a point having up to four halves, and
computing it needs the division polynomials; see `gr_ec_point_div_ui`.
:::

### Factors from the group law {#composite}

Over a ring that is not a field, $\Z/n\Z$ with $n$ composite above all,
the arithmetic above still runs: the Jacobian group law divides nowhere,
so nothing can fail in it. What it computes is meaningful, and the
structure of the formulas is what makes it so.

Run the group law, and look at the $Z$ coordinate of the result.

- If $Z$ is a unit, then modulo every prime $p$ dividing $n$ no
  exceptional case was taken, and the result is the true multiple: its
  reduction modulo each $p$ is the point the group law over $\F_p$ would
  have produced.
- If $Z$ is neither zero nor a unit, then $\gcd(Z, n)$ is a nontrivial
  factor of $n$. The group law took an exceptional branch modulo some
  prime factors of $n$ and not others, so the triple is not a point of
  $E(\Z/n\Z)$; what it is instead is a proof that $n$ is composite,
  together with a splitting of it. This is the outcome a factoring or
  primality-proving search is waiting for.
- If $Z$ is zero, an exceptional case was taken modulo every prime factor
  at once, not necessarily the same one. This is consistent with the
  answer being the point at infinity everywhere, and that is what it
  usually is, but it is not a proof of it, and the gcd gives no factor; a
  search starts again with another point or another curve.

This works because the formulas take no branch the coordinates do not
record. The new $Z$ is $H Z_1 Z_2$ for an addition and $Z D$ for a
doubling, and an exceptional case modulo $p$ is exactly $p$ dividing one
of those factors, so it is exactly $p$ dividing the new $Z$. A factor of
$n$ is therefore never missed and never has to be accumulated separately.
Earlier versions of this module carried a witness argument through the
scalar multiplication for the purpose; the witness is gone, and the $Z$
coordinate replaces it.

One thing a caller must not do is carry on past a $Z$ that is not a
unit. The evidence survives any number of further steps, since each one
multiplies $Z$ by something, but it does not survive the identity: a
point whose $Z$ is zero is replaced outright by the next point added to
it, and the answer that comes out then looks sound. `gr_ec_point_mul_fmpz`
and the ladders behind it therefore return `GR_UNABLE` rather than
replace an accumulator that has reached the identity, whenever the base
ring is not known to be an integral domain.

In practice the $Z$ coordinate is reached either directly, with
`GR_EC_POINT_Z`, or by calling `gr_ec_point_normalize` and inspecting
$Z$ when it fails. This is the principle on which elliptic curve
factoring ([](algorithms/number-theory/ecm) [@Len1987]) and elliptic
curve primality proving ([](ecpp)) rest.

The program below runs a stage of Lenstra's factoring method by hand: it
multiplies a point of a curve over $\Z/n\Z$ by $20!$ and reads a factor
of $n$ out of the result.

```c example name=gr_ec_composite_modulus
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/gr.h>
#include <flint/gr_ec.h>

int main(void)
{
    gr_ctx_t Zn;
    gr_ec_ctx_t E;
    gr_ec_point_t P;
    gr_ptr x, y;
    fmpz_t n, k, z;
    slong i;

    fmpz_init_set_ui(n, UWORD(455839));
    fmpz_init(k);
    fmpz_init(z);

    /* Z/nZ, with n not known to be prime */
    GR_MUST_SUCCEED(gr_ctx_init_nmod(Zn, fmpz_get_ui(n)));
    GR_MUST_SUCCEED(gr_ec_ctx_init_short_weierstrass_si(E, Zn, 5, -5));

    /* the point (1, 1), which is on the curve modulo every factor of n */
    gr_ec_point_init(P, E);
    GR_TMP_INIT2(x, y, Zn);
    GR_MUST_SUCCEED(gr_set_si(x, 1, Zn));
    GR_MUST_SUCCEED(gr_set_si(y, 1, Zn));
    GR_MUST_SUCCEED(gr_ec_point_set_affine(P, x, y, E));
    GR_TMP_CLEAR2(x, y, Zn);

    /* k = 20! */
    fmpz_one(k);
    for (i = 2; i <= 20; i++)
        fmpz_mul_ui(k, k, i);

    /* the multiplication itself succeeds: it never divides */
    GR_MUST_SUCCEED(gr_ec_point_mul_fmpz(P, P, k, E));

    /* but Z is not a unit, and its gcd with n is a factor */
    GR_MUST_SUCCEED(gr_get_fmpz(z, GR_EC_POINT_Z(P, E), Zn));
    fmpz_gcd(z, z, n);
    flint_printf("gcd(Z, n) = ");
    fmpz_print(z);
    flint_printf("\n");

    gr_ec_point_clear(P, E);
    gr_ec_ctx_clear(E);
    gr_ctx_clear(Zn);
    fmpz_clear(n);
    fmpz_clear(k);
    fmpz_clear(z);
    return 0;
}
```
```output
gcd(Z, n) = 599
```

## Division by an integer {#division}

Given a point $P$ and an integer $n \ne 0$, the points $Q$ with $nQ = P$
are either absent or as many as the $n$-torsion points of the curve. Two
variants are provided, one that insists on a unique answer and one that
accepts any of them.

The work is split by writing $n = n_1 n_2$ with $\gcd(n_1, m) = 1$ and
every prime factor of $n_2$ dividing $m$, where $m$ is the number of
points. Dividing by $n_1$ is multiplying by its inverse modulo $m$, and
has a unique answer; the number of points is computed for this, since the
alternative is root finding. For $n_2 > 1$ the $x$-coordinates of the
solutions are among the roots of a polynomial of degree $n_2^2$ built
from the division polynomials, and every root found is checked by
multiplying back. That part is attempted only for the short model and
only while the polynomial stays below degree 4096, which allows
$n_2 \le 64$; otherwise `GR_UNABLE` is returned.

::: function
int gr_ec_point_div_fmpz(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n, gr_ec_ctx_t ctx)
int gr_ec_point_div_ui(gr_ec_point_t res, const gr_ec_point_t P, ulong n, gr_ec_ctx_t ctx)

Set `res` to the unique point $Q$ with $nQ = P$. Returns `GR_DOMAIN` if
there is no such point or if there are several, and in particular for
$n = 0$. A negative `n` is allowed: the work is done with $|n|$ and the
answer negated.
:::

::: function
int gr_ec_point_div_fmpz_nonunique(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n, gr_ec_ctx_t ctx)

Set `res` to some point $Q$ with $nQ = P$, stopping at the first one
found. Returns `GR_DOMAIN` if there is none. For $n = 0$ the equation
$0Q = P$ has every $Q$ as a solution when $P$ is the point at infinity,
and `res` is then set to the point at infinity; otherwise it has none.
:::

::: function
int gr_ec_point_mul_fmpq(gr_ec_point_t res, const gr_ec_point_t P, const fmpq_t c, gr_ec_ctx_t ctx)
int gr_ec_point_mul_fmpq_nonunique(gr_ec_point_t res, const gr_ec_point_t P, const fmpq_t c, gr_ec_ctx_t ctx)

Writing $c = a/b$ in lowest terms, set `res` to a point $Q$ with
$bQ = aP$, with the same conventions as above: the first insists that $Q$
be unique. Multiplying first and dividing afterwards gives the same set
of answers as the other order, because $\gcd(a, b) = 1$ makes
multiplication by $a$ a bijection of the $b$-torsion.
:::
