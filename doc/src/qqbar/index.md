---
title: qqbar.h
header: qqbar.h
description: Algebraic numbers represented canonically by their minimal polynomial and an isolating ball, with exact arithmetic, comparisons, roots of polynomials, trigonometric values and conversion to closed forms.
category: Algebraic numbers and number fields
order: 4
---

A `qqbar_t` represents a real or complex algebraic number $x \in
\overline{\mathbb{Q}}$ exactly, by its minimal polynomial $P \in
\Z[t]$ (irreducible, primitive, with positive leading coefficient) and
a complex ball that contains $x$ and no other root of $P$. This
representation is canonical: two `qqbar_t` values are equal if and only
if they have the same minimal polynomial and their balls overlap, so
equality, signs, comparisons and all predicates are decided exactly.
The balls are refined automatically when an operation needs more
precision.

The representation suits individual algebraic numbers of moderate
degree, up to 100 say. Arithmetic is expensive: in the general case,
$x \pm y$, $xy$ and $x/y$ for numbers of degrees $m$ and $n$ require an
annihilating polynomial of degree $mn$ that is computed from power sums
and then factored over $\Z$, followed by selecting the right factor
numerically. FLINT avoids this in many structured cases (quadratic
operands, conjugate operands, operands in a common number field or
cyclotomic field), see [](algorithms/exact/qqbar-arithmetic). For many
operations in one fixed number field it is much more efficient to
compute with `ca_t` (see [](ca)) or directly with [](nf_elem), and to
convert to `qqbar_t` only to decide predicates.

`qqbar_t` is used by [](ca) to represent the algebraic generators of
number fields and to decide predicates for algebraic numbers. The
generic rings interface provides the fields of real and complex
algebraic numbers with `qqbar_t` elements through
`gr_ctx_init_real_qqbar` and `gr_ctx_init_complex_qqbar`, with optional
limits on degrees and sizes set by `_gr_ctx_qqbar_set_limits` (see
[](gr_domains)); generic polynomial and matrix functions such as
`gr_poly_roots` and `gr_mat_eigenvalues` then work over
$\overline{\mathbb{Q}}$. The guide [](qqbar/using) introduces the
module with examples.

::: summary algorithms/exact/qqbar-representation :::

## Types and macros {#types}

::: type
qqbar_struct
qqbar_t

An algebraic number. The structure consists of an `fmpz_poly_struct`
holding the minimal polynomial and an `acb_struct` holding the
isolating ball (the *enclosure*). A `qqbar_t` is an array of one
structure, so it is passed by reference.
:::

::: type
qqbar_ptr
qqbar_srcptr

Aliases for `qqbar_struct *` and `const qqbar_struct *`, used for arrays
of algebraic numbers.
:::

::: macro
QQBAR_POLY(x)
QQBAR_COEFFS(x)
QQBAR_ENCLOSURE(x)

Give the minimal polynomial of `x` (usable as an `fmpz_poly_t`), its
coefficient array (an `fmpz *`) and the enclosure (usable as an
`acb_t`). The data must not be modified in a way that breaks the
invariants: the polynomial must remain the primitive minimal polynomial
with positive leading coefficient, and the ball must isolate the root.
:::

::: macro
QQBAR_DEFAULT_PREC

The working precision (128 bits) at which isolating balls are computed
by default and at which refinement loops start.
:::

## Memory management {#memory}

::: function
void qqbar_init(qqbar_t res)

Initialises `res` and sets it to zero.
:::

::: function
void qqbar_clear(qqbar_t res)

Clears `res`, freeing its memory.
:::

::: function
qqbar_ptr _qqbar_vec_init(slong len)
void _qqbar_vec_clear(qqbar_ptr vec, slong len)

Allocates an array of `len` algebraic numbers initialised to zero, or
clears the `len` entries of `vec` and frees the array.
:::

## Assignment {#assignment}

::: function
void qqbar_swap(qqbar_t x, qqbar_t y)

Swaps `x` and `y` in constant time.
:::

::: function
void qqbar_set(qqbar_t res, const qqbar_t x)
void qqbar_set_si(qqbar_t res, slong x)
void qqbar_set_ui(qqbar_t res, ulong x)
void qqbar_set_fmpz(qqbar_t res, const fmpz_t x)
void qqbar_set_fmpq(qqbar_t res, const fmpq_t x)

Sets `res` to `x`. A rational number $p/q$ in lowest terms with $q > 0$
has the minimal polynomial $q t - p$ and an exact enclosure.
:::

::: function
void qqbar_set_re_im(qqbar_t res, const qqbar_t x, const qqbar_t y)

Sets `res` to $x + yi$ for real `x` and `y` (not checked).
:::

::: function
int qqbar_set_d(qqbar_t res, double x)
int qqbar_set_re_im_d(qqbar_t res, double x, double y)

Sets `res` to the exact value of the double `x`, or of $x + yi$, and
returns 1. If an input is infinite or NaN, returns 0 and leaves `res`
unchanged.
:::

## Properties {#properties}

::: function
slong qqbar_degree(const qqbar_t x)

Returns the degree of `x`, that is, of its minimal polynomial.
:::

::: function
int qqbar_is_rational(const qqbar_t x)
int qqbar_is_integer(const qqbar_t x)
int qqbar_is_algebraic_integer(const qqbar_t x)

Returns whether `x` is a rational number (degree 1), an integer, or an
algebraic integer (its minimal polynomial is monic).
:::

::: function
int qqbar_is_zero(const qqbar_t x)
int qqbar_is_one(const qqbar_t x)
int qqbar_is_neg_one(const qqbar_t x)
int qqbar_is_i(const qqbar_t x)
int qqbar_is_neg_i(const qqbar_t x)

Returns whether `x` is $0$, $1$, $-1$, $i$ or $-i$. These inspect the
minimal polynomial (and the sign of the imaginary part of the enclosure
for $\pm i$) and are therefore very fast.
:::

::: function
int qqbar_is_real(const qqbar_t x)

Returns whether `x` is real. This is decided exactly, see
`qqbar_sgn_im`.
:::

::: function
void qqbar_height(fmpz_t res, const qqbar_t x)
slong qqbar_height_bits(const qqbar_t x)

Sets `res` to the height of `x`, the largest absolute value of a
coefficient of its minimal polynomial, or returns the number of bits of
the height.
:::

::: function
int qqbar_within_limits(const qqbar_t x, slong deg_limit, slong bits_limit)

Returns whether `x` has degree at most `deg_limit` and height of at most
`bits_limit` bits. A limit of 0 means no limit.
:::

::: function
int qqbar_binop_within_limits(const qqbar_t x, const qqbar_t y, slong deg_limit, slong bits_limit)

Returns whether the trivial bounds for the result of a binary operation
on `x` and `y` are within the limits: the product of the degrees must be
at most `deg_limit` and the sum of the height bits at most
`bits_limit`. The degree bound is rigorous, the height bound only a
heuristic. A limit of 0 means no limit.
:::

## Conversions {#conversions}

::: function
void _qqbar_get_fmpq(fmpz_t num, fmpz_t den, const qqbar_t x)
void qqbar_get_fmpq(fmpq_t res, const qqbar_t x)
void qqbar_get_fmpz(fmpz_t res, const qqbar_t x)

Sets the output to the rational number `x` (as a numerator and
denominator for the underscore version), or to the integer `x`. Throws
an exception if `x` is not rational, respectively not an integer.
:::

## Special values {#special}

::: function
void qqbar_zero(qqbar_t res)
void qqbar_one(qqbar_t res)
void qqbar_i(qqbar_t res)
void qqbar_phi(qqbar_t res)

Sets `res` to 0, 1, the imaginary unit $i$, or the golden ratio $\varphi
= \frac{1}{2}(1 + \sqrt{5})$.
:::

## Input and output {#io}

::: function
void qqbar_print(const qqbar_t x)

Prints `x` to standard output in a form intended for debugging: the
degree, the coefficients of the minimal polynomial (from the constant
term upwards) and the enclosure, for example `deg 2 [-1, -1, 1]
[1.61803398874989484820458683436563811772 +/- 6.00e-39]` for $\varphi$.
:::

::: function
void qqbar_printn(const qqbar_t x, slong n)
void qqbar_printnd(const qqbar_t x, slong n)

Prints a decimal approximation of `x` with `n` significant digits to
standard output, such as `1.41421 - 1.73205*I`; `qqbar_printnd` appends
the degree, as in `1.41421 - 1.73205*I (deg 4)`.
:::

::: function
char * qqbar_get_str_nd(const qqbar_t x, slong n)

Returns a string with the output of `qqbar_printnd`. The caller must
free it with `flint_free`.
:::

## Random generation {#random}

::: function
void qqbar_randtest(qqbar_t res, flint_rand_t state, slong deg, slong bits)
void qqbar_randtest_real(qqbar_t res, flint_rand_t state, slong deg, slong bits)
void qqbar_randtest_nonreal(qqbar_t res, flint_rand_t state, slong deg, slong bits)

Sets `res` to a random algebraic number, a random real algebraic number,
or a random nonreal algebraic number, with degree at most `deg` and
height of at most `bits` bits. For `qqbar_randtest_nonreal`, `deg` must
be at least 2.
:::

## Comparisons {#comparisons}

All comparisons are exact. They first compare enclosures, refining them
as needed, and fall back to exact computations (such as computing $x -
y$) only when the numbers are equal or very close.

::: function
int qqbar_equal(const qqbar_t x, const qqbar_t y)

Returns whether $x = y$: the minimal polynomials must be equal and the
enclosures must contain a common root, which is decided by refining
them until they are disjoint or their union is proved to contain a
single root.
:::

::: function
int qqbar_equal_fmpq_poly_val(const qqbar_t x, const fmpq_poly_t f, const qqbar_t y)

Returns whether $x = f(y)$. This is faster than computing $f(y)$ with
`qqbar_evaluate_fmpq_poly`: the value $f(y)$ is first compared
numerically with $x$, and only if they cannot be separated is $P(f(y))
= 0$ checked exactly in $\mathbb{Q}(y)$, where $P$ is the minimal
polynomial of $x$.
:::

::: function
int qqbar_cmp_re(const qqbar_t x, const qqbar_t y)
int qqbar_cmp_im(const qqbar_t x, const qqbar_t y)

Compares the real parts, or the imaginary parts, of `x` and `y`,
returning $-1$, 0 or 1.
:::

::: function
int qqbar_cmpabs_re(const qqbar_t x, const qqbar_t y)
int qqbar_cmpabs_im(const qqbar_t x, const qqbar_t y)
int qqbar_cmpabs(const qqbar_t x, const qqbar_t y)

Compares the absolute values of the real parts, of the imaginary parts,
or of `x` and `y` themselves, returning $-1$, 0 or 1.
:::

::: function
int qqbar_cmp_root_order(const qqbar_t x, const qqbar_t y)

Compares `x` and `y` in the order used to sort roots of polynomials,
returning $-1$, 0 or 1: real numbers come first, in decreasing order;
nonreal numbers follow, by decreasing real part, then by increasing
absolute value of the imaginary part, then with positive imaginary part
first. Complex conjugates are therefore adjacent, the one in the upper
half-plane first.
:::

::: function
ulong qqbar_hash(const qqbar_t x)

Returns a hash of `x`. Currently only the minimal polynomial is hashed,
so conjugates have equal hashes, and similar polynomials give similar
hash values; apply an integer hash function to the result if all bits
must look random.
:::

## Complex parts {#complex-parts}

::: function
void qqbar_conj(qqbar_t res, const qqbar_t x)

Sets `res` to the complex conjugate of `x` (the minimal polynomial is
unchanged).
:::

::: function
void qqbar_re(qqbar_t res, const qqbar_t x)
void qqbar_im(qqbar_t res, const qqbar_t x)
void qqbar_re_im(qqbar_t res1, qqbar_t res2, const qqbar_t x)

Sets `res` to the real part or the imaginary part of `x`, or `res1` and
`res2` to both, computed as $(x + \overline{x})/2$ and $(x -
\overline{x})/(2i)$. A part that is exact in the stored enclosure is
returned directly, and `qqbar_im` first looks for a dyadic imaginary
part. `qqbar_re_im` calls `qqbar_re` and `qqbar_im`.
:::

::: function
void qqbar_abs(qqbar_t res, const qqbar_t x)
void qqbar_abs2(qqbar_t res, const qqbar_t x)

Sets `res` to $|x|$ or $|x|^2 = x \overline{x}$.
:::

::: function
void qqbar_sgn(qqbar_t res, const qqbar_t x)

Sets `res` to the complex sign of `x`: 0 if $x = 0$, otherwise $x/|x|$.
:::

::: function
int qqbar_sgn_re(const qqbar_t x)
int qqbar_sgn_im(const qqbar_t x)

Returns the sign ($-1$, 0 or 1) of the real or imaginary part of `x`.

::: details
A sign is read off the enclosure if it excludes zero; otherwise the
enclosure is refined. Zero is certified by proving that the ball with
the real (or imaginary) part set to zero contains a root of the minimal
polynomial, which by uniqueness must be $x$. A real part can only be
zero if the minimal polynomial is even, which is checked first. See
[](algorithms/exact/qqbar-representation).
:::
:::

::: function
int qqbar_csgn(const qqbar_t x)

Returns the extension of the real sign function that is 1 in the open
right half-plane, $-1$ in the open left half-plane, the sign of the
imaginary part on the imaginary axis, and 0 at 0; equivalently
$\operatorname{csgn}(x) = x / \sqrt{x^2}$ for $x \ne 0$.
:::

## Integer parts {#integer-parts}

::: function
void qqbar_floor(fmpz_t res, const qqbar_t x)
void qqbar_ceil(fmpz_t res, const qqbar_t x)

Sets `res` to $\lfloor x \rfloor$ or $\lceil x \rceil$; for nonreal `x`,
of its real part.
:::

## Arithmetic {#arithmetic}

Arithmetic with a rational operand is an affine transformation of the
minimal polynomial (see `qqbar_scalar_op`) and is cheap. Arithmetic
with two irrational operands is described in
[](algorithms/exact/qqbar-arithmetic).

::: function
void qqbar_neg(qqbar_t res, const qqbar_t x)

Sets `res` to $-x$.
:::

::: function
void qqbar_add(qqbar_t res, const qqbar_t x, const qqbar_t y)
void qqbar_add_fmpq(qqbar_t res, const qqbar_t x, const fmpq_t y)
void qqbar_add_fmpz(qqbar_t res, const qqbar_t x, const fmpz_t y)
void qqbar_add_ui(qqbar_t res, const qqbar_t x, ulong y)
void qqbar_add_si(qqbar_t res, const qqbar_t x, slong y)

Sets `res` to $x + y$.
:::

::: function
void qqbar_sub(qqbar_t res, const qqbar_t x, const qqbar_t y)
void qqbar_sub_fmpq(qqbar_t res, const qqbar_t x, const fmpq_t y)
void qqbar_sub_fmpz(qqbar_t res, const qqbar_t x, const fmpz_t y)
void qqbar_sub_ui(qqbar_t res, const qqbar_t x, ulong y)
void qqbar_sub_si(qqbar_t res, const qqbar_t x, slong y)
void qqbar_fmpq_sub(qqbar_t res, const fmpq_t x, const qqbar_t y)
void qqbar_fmpz_sub(qqbar_t res, const fmpz_t x, const qqbar_t y)
void qqbar_ui_sub(qqbar_t res, ulong x, const qqbar_t y)
void qqbar_si_sub(qqbar_t res, slong x, const qqbar_t y)

Sets `res` to $x - y$.
:::

::: function
void qqbar_mul(qqbar_t res, const qqbar_t x, const qqbar_t y)
void qqbar_mul_fmpq(qqbar_t res, const qqbar_t x, const fmpq_t y)
void qqbar_mul_fmpz(qqbar_t res, const qqbar_t x, const fmpz_t y)
void qqbar_mul_ui(qqbar_t res, const qqbar_t x, ulong y)
void qqbar_mul_si(qqbar_t res, const qqbar_t x, slong y)

Sets `res` to $x y$.
:::

::: function
void qqbar_mul_2exp_si(qqbar_t res, const qqbar_t x, slong e)

Sets `res` to $x \cdot 2^e$.
:::

::: function
void qqbar_sqr(qqbar_t res, const qqbar_t x)

Sets `res` to $x^2$.
:::

::: function
void qqbar_inv(qqbar_t res, const qqbar_t x)

Sets `res` to $1/x$, whose minimal polynomial is the reversal of that of
`x`. Throws an exception (`FLINT_DIVZERO`) if $x = 0$.
:::

::: function
void qqbar_div(qqbar_t res, const qqbar_t x, const qqbar_t y)
void qqbar_div_fmpq(qqbar_t res, const qqbar_t x, const fmpq_t y)
void qqbar_div_fmpz(qqbar_t res, const qqbar_t x, const fmpz_t y)
void qqbar_div_ui(qqbar_t res, const qqbar_t x, ulong y)
void qqbar_div_si(qqbar_t res, const qqbar_t x, slong y)
void qqbar_fmpq_div(qqbar_t res, const fmpq_t x, const qqbar_t y)
void qqbar_fmpz_div(qqbar_t res, const fmpz_t x, const qqbar_t y)
void qqbar_ui_div(qqbar_t res, ulong x, const qqbar_t y)
void qqbar_si_div(qqbar_t res, slong x, const qqbar_t y)

Sets `res` to $x / y$. Throws an exception (`FLINT_DIVZERO`) if $y = 0$.
:::

::: function
void qqbar_scalar_op(qqbar_t res, const qqbar_t x, const fmpz_t a, const fmpz_t b, const fmpz_t c)

Sets `res` to $(a x + b)/c$ in one operation, for integers $a$, $b$ and
$c \ne 0$, by transforming the minimal polynomial and the enclosure.
Throws an exception if $c = 0$.
:::

## Powers and roots {#powers}

::: function
void qqbar_sqrt(qqbar_t res, const qqbar_t x)
void qqbar_sqrt_ui(qqbar_t res, ulong x)

Sets `res` to the principal square root of `x`.
:::

::: function
void qqbar_rsqrt(qqbar_t res, const qqbar_t x)

Sets `res` to $1/\sqrt{x}$. Throws an exception if $x = 0$.
:::

::: function
void qqbar_pow_ui(qqbar_t res, const qqbar_t x, ulong n)
void qqbar_pow_si(qqbar_t res, const qqbar_t x, slong n)
void qqbar_pow_fmpz(qqbar_t res, const qqbar_t x, const fmpz_t n)
void qqbar_pow_fmpq(qqbar_t res, const qqbar_t x, const fmpq_t n)

Sets `res` to $x^n$; for rational $n = p/q$ the principal branch
$(x^{1/q})^p$. $x^0 = 1$ for all $x$. Raising zero to a negative power
throws an exception, and so does a rational exponent whose numerator or
denominator does not fit in a word.
:::

::: function
void qqbar_root_ui(qqbar_t res, const qqbar_t x, ulong n)
void qqbar_fmpq_root_ui(qqbar_t res, const fmpq_t x, ulong n)

Sets `res` to the principal $n$-th root of `x`, for $n \ge 1$. The
minimal polynomial is found among the factors of $P(t^n)$, where $P$ is
the minimal polynomial of $x$; principal roots of positive rational
numbers and roots of roots of unity are computed directly.

::: warning
For $n = 0$, or if $n \deg(x)$ is extremely large (more than about
$2^{30}$), `qqbar_root_ui` prints a message to standard output and
returns without setting `res`, instead of throwing an exception.
:::
:::

::: function
void qqbar_fmpq_pow_si_ui(qqbar_t res, const fmpq_t x, slong m, ulong n)

Sets `res` to the principal branch of $x^{m/n}$ for a rational `x` and
$n \ge 1$. Throws an exception if $x = 0$ and $m < 0$.
:::

::: function
int qqbar_pow(qqbar_t res, const qqbar_t x, const qqbar_t y)

General exponentiation: if $x^y$ is an algebraic number, sets `res` to
it and returns 1; if $x^y$ is transcendental or undefined, returns 0. By
the Gelfond–Schneider theorem, $x^y$ for algebraic $x \notin \{0, 1\}$
and irrational algebraic $y$ is transcendental, so the result is
algebraic only if $y$ is rational, $x \in \{0, 1\}$ or $y = 0$. Unlike
the other functions, this one returns 0 instead of throwing for $0^y$
with $\operatorname{Re}(y) \le 0$, $y \ne 0$.
:::

## Numerical enclosures {#enclosures}

The following functions return polished enclosures, in which the real
and imaginary parts are both accurate to `prec` bits and are exact when
they are exactly representable: a part that is zero is an exact zero,
and a part equal to $m 2^{-k}$ with $m$ odd is exact when $m$ has at
most `prec` bits and $k \le \mathtt{prec} + 30$ (other dyadic parts may
be returned as ordinary enclosures). Finding a nonzero dyadic part costs
an exact subtraction at each call, which `qqbar_cache_enclosure` avoids
by storing the part. Polishing can be expensive; use
`qqbar_enclosure_raw` when it is not needed, or `qqbar_cache_enclosure`
to avoid repeated work.

::: function
void qqbar_get_acb(acb_t res, const qqbar_t x, slong prec)
void qqbar_get_arb(arb_t res, const qqbar_t x, slong prec)

Sets `res` to an enclosure of `x` rounded to `prec` bits. For
`qqbar_get_arb`, if `x` is not real, `res` is set to $[\mathrm{NaN} \pm
\infty]$.
:::

::: function
void qqbar_get_arb_re(arb_t res, const qqbar_t x, slong prec)
void qqbar_get_arb_im(arb_t res, const qqbar_t x, slong prec)

Sets `res` to an enclosure of the real or imaginary part of `x` rounded
to `prec` bits.
:::

::: function
void qqbar_cache_enclosure(qqbar_t res, slong prec)

Refines the enclosure stored in `res` to somewhat more than `prec` bits
(at least `QQBAR_DEFAULT_PREC`). Operations normally refine enclosures
in temporary variables without storing the result; calling this
function first helps when `res` is used as an operand many times. The
stored ball is polished as by `qqbar_get_acb`, so that a dyadic real or
imaginary part within the condition above is stored exact;
`qqbar_get_acb`, `qqbar_re` and `qqbar_im` then read it without an
exact computation, and `qqbar_cmp_re` and `qqbar_cmp_im` compare two
such parts directly.
:::

## Numerator and denominator {#numerator}

::: function
void qqbar_denominator(fmpz_t res, const qqbar_t y)

Sets `res` to the leading coefficient $d$ of the minimal polynomial of
`y`, a denominator in the sense that $d y$ is an algebraic integer.
:::

::: function
void qqbar_numerator(qqbar_t res, const qqbar_t y)

Sets `res` to $d y$, where $d$ is given by `qqbar_denominator`.
:::

## Conjugates {#conjugates}

::: function
void qqbar_conjugates(qqbar_ptr res, const qqbar_t x)

Sets the entries of the array `res` to the $d$ conjugates of `x`
(including `x`), where $d$ is the degree of `x`, sorted as by
`qqbar_cmp_root_order`.
:::

## Polynomial evaluation {#evaluation}

::: function
void _qqbar_evaluate_fmpq_poly(qqbar_t res, const fmpz * poly, const fmpz_t den, slong len, const qqbar_t x)
void qqbar_evaluate_fmpq_poly(qqbar_t res, const fmpq_poly_t poly, const qqbar_t x)
void _qqbar_evaluate_fmpz_poly(qqbar_t res, const fmpz * poly, slong len, const qqbar_t x)
void qqbar_evaluate_fmpz_poly(qqbar_t res, const fmpz_poly_t poly, const qqbar_t x)

Sets `res` to $f(x)$ for the polynomial $f$ given by `poly` (with
denominator `den` for the underscore *fmpq* version). The polynomial is
first reduced modulo the minimal polynomial of `x` if its degree is too
large; constant and linear polynomials and rational `x` are handled
directly. In general, the minimal polynomial of $f(x)$ is the minimal
polynomial of the matrix of multiplication by $f(x)$ in
$\mathbb{Q}(x)$, see [](algorithms/exact/qqbar-arithmetic).
:::

::: function
int qqbar_evaluate_fmpz_mpoly(qqbar_t res, const fmpz_mpoly_t poly, qqbar_srcptr x, slong deg_limit, slong bits_limit, const fmpz_mpoly_ctx_t ctx)

Sets `res` to the value of the multivariate polynomial `poly` at the
algebraic numbers `x` (one per variable of `ctx`) and returns 1. If a
temporary result (not necessarily the final value, in case of
cancellation) exceeds `deg_limit` or `bits_limit` in the sense of
`qqbar_binop_within_limits`, the evaluation is aborted and 0 is
returned. The evaluation uses the generic multivariate Horner scheme
`gr_fmpz_mpoly_evaluate_horner` over the $\overline{\mathbb{Q}}$
context (`gr_fmpz_mpoly_evaluate_iter` for a single term).
:::

## Separation bounds {#separation}

For a polynomial $f \in \mathbb{Z}[x_1, \ldots, x_m]$ and algebraic
numbers $a_1, \ldots, a_m$, a separation bound is an integer $b$ such that
$|f(a_1, \ldots, a_m)| < 2^{-b}$ implies $f(a_1, \ldots, a_m) = 0$. With
it, a ball enclosure of the value decides whether it is zero once its
radius is small enough.

::: function
void _qqbar_evaluate_fmpz_mpoly_merge(fmpz_mpoly_t res, const fmpz_mpoly_t f, qqbar_srcptr x, const fmpz_mpoly_ctx_t ctx)

Sets `res` to `f` with the variables of equal or opposite entries
merged: for every variable $x_j$ used by `f` whose entry `x[j]` equals
`x[k]` or `-x[k]` for a variable $x_k$ used by `f` with $k < j$,
$x_j$ is replaced by $x_k$ or $-x_k$, $k$ the least such index. The
result has the same context and the same value at `x`, and no two
variables it uses have equal or opposite entries. The entries are
compared exactly with `qqbar_equal`. The polynomials `res` and `f` may
be aliased. Throws if an exponent of the result does not fit a `ulong`.
:::

::: function
slong _qqbar_evaluate_fmpz_mpoly_separation_bits(const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong max_assignments, const fmpz_mpoly_ctx_t ctx)

As `qqbar_evaluate_fmpz_mpoly_separation_bits`, with the maximum of the
merged polynomial over the assignments of the entries to roots (see the
details below) computed when the number of assignments is at most
`max_assignments`; with `max_assignments` at most 0 it is never
computed. The cost of the maximum is one ball evaluation of the
polynomial per assignment.
:::

::: function
slong qqbar_evaluate_fmpz_mpoly_separation_bits(const fmpz_mpoly_t f, qqbar_srcptr x, slong D, const fmpz_mpoly_ctx_t ctx)

Returns a separation bound $b$ of the value $E$ of `f` at the algebraic
numbers `x` (one per variable of `ctx`): $|E| < 2^{-b}$ implies $E = 0$.
The integer $D \ge 1$ must be an upper bound of the degree of a number
field that contains the entries used by `f`. With $D = 0$, the function
chooses a proved upper bound of the degree of a field holding the
entries. Throws if $D < 0$.

The variables of equal or opposite entries are first merged as by
`_qqbar_evaluate_fmpz_mpoly_merge`, with exact comparisons. If the merged
polynomial is zero, then $E = 0$ and the function returns `-WORD_MAX`.
If the bound does not fit an `slong` (or, with $D = 0$, the chosen
degree does not), the function returns `WORD_MAX`. The bound is
rigorous at any working precision: every quantity is rounded in the
direction that makes it larger. The function calls
`_qqbar_evaluate_fmpz_mpoly_separation_bits` with a limit of
assignments fixed in the library, currently 2: each assignment costs a
ball evaluation of the polynomial, while the bits the maximum removes
only shorten the last refinement of the entries in a zero test.

::: details
With the content $c > 0$ divided out, $f = c Q$, $Q$ is evaluated at
the entries $a_j$ that remain after merging, with minimal polynomials
$f_j$ of degree $d_j$ and leading coefficient $c_j$, $N_j$ the degree of
$Q$ in $x_j$, $\rho_j$ an upper bound of the moduli of the roots of
$f_j$ and $M(f_j)$ its Mahler measure. Let $D' = D/2$ if some entry is
not real (the place of the evaluation is then complex) and $D' = D$
otherwise. The result is $\lceil \min(R, R_{\max}, \Lambda) - \log_2 c
\rceil$, the least of three forms of Liouville's inequality [@Wal2000]
(Proposition 3.14, with $D/2$ for a complex place as in Exercise 3.5):

* the norm form $R = (D' - 1) \log_2 \max(1, \bar{Q}(\rho)) + D' \sum_j
  (N_j / d_j) \log_2 c_j$, where $\bar{Q}(\rho)$, the sum of the absolute
  values of the terms of $Q$ at the $\rho_j$, bounds $|Q|$ at every
  conjugate of the entries;
* the same norm form $R_{\max}$ with $B$ in place of $\bar{Q}(\rho)$, $B$
  an upper bound of the maximum of $|Q(b)|$ over the assignments $b$ of
  the entries to roots of their minimal polynomials, injective on the
  entries that share one minimal polynomial. An embedding of the field
  sends each entry to a root of its minimal polynomial and distinct
  entries to distinct roots; the entries left by the merging are
  distinct, so every conjugate of the entries is an assignment and $B$
  bounds $|Q|$ at each of them. There are $\prod_f d_f (d_f - 1) \cdots
  (d_f - k_f + 1)$ assignments, $k_f$ the number of entries with the
  minimal polynomial $f$ of degree $d_f$; $R_{\max}$ is computed only
  when this number is at most the limit of assignments;
* the inequality with groups of variables and the given place, $\Lambda =
  (D' - 1) \log_2 \ell(Q) + \sum_G N_G (D' h_G - \log_2 \max(1,
  \max_{j \in G} |a_j|))$, where $\ell(Q)$ is the sum of the absolute
  values of the coefficients, $N_G$ the total degree of $Q$ in the
  variables of the group $G$, and $h_G$ a bound of the height of the
  point $(1 : a_j : \ldots)$ of the group: $\log_2 M(f_j) / d_j$ for one
  variable, the least of $\sum_{j \in G} \log_2 M(f_j) / d_j$ and
  $\sum_{j \in G} \log_2 c_j / d_j + \log_2 \max(1, \max_{j \in G}
  \rho_j)$ otherwise. The partition into groups is the best one, found
  by dynamic programming over the subsets, for up to 10 variables, and
  the better of one variable per group and a single group beyond.

The $\rho_j$ and the Mahler measures are bounded without isolating the
roots, whose cost grows with the degree and with the closeness of the
roots. The root-squaring step sends $p(x) = e(x^2) + x \, o(x^2)$ to
$e(y)^2 - y \, o(y)^2$, whose roots are the squares of those of $p$;
after $k$ steps on $f_j$ the polynomial $g$ has Mahler measure
$M(f_j)^{2^k}$, so that $\log_2 M(f_j) \le 2^{-k} \log_2 \|g\|_2$ by
Landau's inequality, and $\rho_j$ is the $2^k$-th root of the bound of
Fujiwara on the roots of $g$. The first exceeds $\log_2 M(f_j)$ by at
most $d_j / 2^k$ and the second exceeds the largest modulus of a root by
a factor at most $2^{1/2^k}$. There are at most 8 steps; they stop
earlier once the coefficients of $g$ have more than $64 (d_j + 1)$ bits,
where the bounds are sharp relative to their values, or once $d_j + 1$
times these bits exceeds 65536, which bounds the cost of a step. The
roots of each distinct minimal polynomial are isolated with
`arb_fmpz_poly_complex_roots` only for the balls of the assignments,
when $R_{\max}$ is computed. For $D = 0$, the
entries sharing one minimal polynomial of degree $d$, $k$ of them,
contribute a factor $d (d - 1) \cdots (d - k + 1)$ to the chosen degree.
:::
:::

```c example name=qqbar_evaluate_fmpz_mpoly_separation_bits_a1
#include <flint/fmpz_mpoly.h>
#include <flint/qqbar.h>

int main(void)
{
    const char * vars[] = {"x1", "x2", "x3"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    qqbar_ptr x;
    slong i, b;

    fmpz_mpoly_ctx_init(ctx, 3, ORD_LEX);
    fmpz_mpoly_init(f, ctx);
    x = _qqbar_vec_init(3);

    /* x1 x2 - x3 vanishes at (sqrt 2, sqrt 3, sqrt 6), in a field of degree 4 */
    fmpz_mpoly_set_str_pretty(f, "x1*x2 - x3", vars, ctx);
    for (i = 0; i < 3; i++)
    {
        qqbar_set_ui(x + i, (i == 2) ? 6 : i + 2);
        qqbar_sqrt(x + i, x + i);
    }

    b = qqbar_evaluate_fmpz_mpoly_separation_bits(f, x, 4, ctx);
    flint_printf("%wd\n", b);

    _qqbar_vec_clear(x, 3);
    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
    return 0;
}
```
```output
7
```

## Zero test {#zero-test}

::: function
truth_t qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
truth_t qqbar_evaluate_fmpq_mpoly_is_zero_enclosure(const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)

Decides whether the value $E$ of `f` at the algebraic numbers `x` (one
per variable of `ctx`) is zero, by ball enclosures of $E$ and a
separation bound, without computing $E$ as an algebraic number. Returns
`T_TRUE` if $E = 0$, `T_FALSE` if $E \ne 0$, and `T_UNKNOWN` if the
working precision would exceed `prec_max` bits before either answer is
proved; a working precision of at least 2 bits is used. The answers
`T_TRUE` and `T_FALSE` are proved; `T_UNKNOWN` only says that the cap on
the precision was reached. The degree bound `D` is as for
`qqbar_evaluate_fmpz_mpoly_separation_bits`: an upper bound of the degree
of a number field that contains the entries, or 0 to let the function
choose one. Throws if $D < 0$.

The `fmpq_mpoly` version returns `T_TRUE` for the zero polynomial and
otherwise tests the numerator `f->zpoly`, as $f$ is its product by a
nonzero rational content.
:::

```c example name=qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_a1
#include <flint/fmpz_mpoly.h>
#include <flint/gr.h>
#include <flint/qqbar.h>

int main(void)
{
    const char * vars[] = {"x1", "x2", "x3"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    qqbar_ptr x;
    slong i;

    fmpz_mpoly_ctx_init(ctx, 3, ORD_LEX);
    fmpz_mpoly_init(f, ctx);
    x = _qqbar_vec_init(3);

    /* x1 x2 - x3 vanishes at (sqrt 2, sqrt 3, sqrt 6), in a field of degree 4 */
    fmpz_mpoly_set_str_pretty(f, "x1*x2 - x3", vars, ctx);
    for (i = 0; i < 3; i++)
    {
        qqbar_set_ui(x + i, (i == 2) ? 6 : i + 2);
        qqbar_sqrt(x + i, x + i);
    }

    truth_println(qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, 4, 1000, ctx));

    _qqbar_vec_clear(x, 3);
    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
    return 0;
}
```
```output
T_TRUE
```

::: function
truth_t _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, slong max_work, const fmpz_mpoly_ctx_t ctx)

As `qqbar_evaluate_fmpz_mpoly_is_zero_enclosure`, where `max_work` is
the number of term evaluations (assignments times terms of the merged
polynomial) up to which the maximum over the assignments of
`_qqbar_evaluate_fmpz_mpoly_separation_bits` is computed once the cap on
the precision is reached with a ball that contains zero. With
`max_work` at most 0 it is never computed.

::: details
The variables of equal or opposite entries are merged first as by
`_qqbar_evaluate_fmpz_mpoly_merge`; a zero merged polynomial gives
`T_TRUE`. The merged polynomial is then evaluated with
`fmpz_mpoly_evaluate_acb` at enclosures of the entries from
`qqbar_get_acb`, at one working precision for all the entries, starting
at 64 bits (or at `prec_max` if smaller) and multiplied by 4 from one
step to the next, the last step being at `prec_max` exactly. A ball that
excludes zero gives `T_FALSE`. The separation bound $b$ is computed by
`_qqbar_evaluate_fmpz_mpoly_separation_bits` without the maximum over
the assignments, at the first ball that contains zero when every used
entry has a minimal polynomial of degree below 12. Otherwise it is
computed at the first ball that contains zero at a working precision of
at least 256 bits (or at `prec_max` if smaller), and a ball that contains
zero at a lower precision only leads to the next step: the bound runs
root-squaring steps on the minimal polynomials of the entries, at a cost
that grows with their degree and from some degree on exceeds the first
passes, which prove many nonzero values. From then on, a ball whose
modulus is below $2^{-b}$ gives `T_TRUE`. The radius of a ball at
precision $p$ is of the order of $2^{-p}$ times the magnitude of the
terms, so a ball at precision $p$ of modulus at most $2^e$ predicts the
precision $p + \max(0, e + b) + 32$ for a ball below $2^{-b}$: a step
that would pass this precision stops on it. The answer $E \ne 0$ is
often proved well below the predicted precision, which the growth by a
factor 4 reaches in few steps.

When the cap is reached and the last ball still contains zero, the bound
$b_1$ with the maximum over the assignments is computed, if the number
of assignments times the number of terms is at most `max_work`; each
assignment costs one ball evaluation of the polynomial. If $b_1 < b$ and
the last ball has modulus below $2^{-b_1}$, the answer is `T_TRUE`;
otherwise `T_UNKNOWN`. The public function uses the limit
`QQBAR_IS_ZERO_MAX_WORK`.
:::
:::

::: function
truth_t _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball(acb_t res, const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, slong max_work, const fmpz_mpoly_ctx_t ctx)

As `_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure`, and if `res` is not
`NULL`, sets it to the last ball of the test: on `T_FALSE`, a ball that
contains $E$ and excludes zero; on `T_TRUE` and `T_UNKNOWN`, zero, a value
that is meaningless then. The functions
`qqbar_evaluate_fmpz_mpoly_is_zero_enclosure` and
`_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure` call it with `res` equal
to `NULL`.
:::

::: type
_qqbar_is_zero_enclosure_struct
_qqbar_is_zero_enclosure_t

The state of a zero test by enclosures that can be stopped at a working
precision and resumed: the merged polynomial, its used variables, the
balls of the entries and of the value at the last pass, the modulus of
that value, the precision of the current pass, and the separation bound
`b` (field `b`, valid once the field `have_b` is set). The last ball is
the field `v`; on `T_FALSE` it contains $E$ and excludes zero. The field
`poly` is the merged polynomial, in the context of the test.
:::

::: macro
QQBAR_IS_ZERO_MAX_WORK

The limit of work, 10000, of the public zero tests by enclosures and of
the dispatch: the largest number of term evaluations (assignments times
terms of the merged polynomial) for which the maximum over the
assignments is computed once the cap on the precision is reached with a
ball that contains zero. It is the largest limit at which the maximum
costs no more than the zero test it completes.
:::

::: macro
QQBAR_IS_ZERO_BOUND_PREC

The working precision, 256 bits, from which the zero test by enclosures
has the separation bound in hand, whether its computation is deferred
(entries of degree 12 or more) or not; with a lower cap on the precision,
the bound is known at the cap.
:::

::: function
void _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_init(_qqbar_is_zero_enclosure_t S, const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
truth_t _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_run(_qqbar_is_zero_enclosure_t S, slong prec_max)
truth_t _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_maximum(_qqbar_is_zero_enclosure_t S, slong max_work)
void _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_clear(_qqbar_is_zero_enclosure_t S)

The steps of `_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball`, which
is *init* with its `prec_max`, *run* to the same `prec_max`, *maximum*
if the answer is `T_UNKNOWN`, and *clear*.

*init* merges `f` at `x` into the state and fixes the first working
precision and the precision of the bound from `prec_max`; a zero merged
polynomial decides `T_TRUE`. The entries `x` and the context must
outlive the state. Throws if $D < 0$.

*run* performs the passes of the schedule with the cap `prec_max`, which
is at most the `prec_max` of *init*, and returns `T_TRUE` or `T_FALSE` as
soon as one is proved, or `T_UNKNOWN` after the pass at the cap. Called
again with a larger cap, it resumes from the last pass without repeating
it: the dispatch calls it with the cap
`min(QQBAR_IS_ZERO_BOUND_PREC, prec_max)`, then with `prec_max`. A
decided answer is final and returned by every later call.

*maximum* is the last step once the cap of *init* is reached: the bound
with the maximum over the assignments, computed if the number of
assignments times the number of terms is at most `max_work`. It returns
the final answer.

*clear* releases the state.
:::

::: function
int qqbar_evaluate_fmpz_mpoly_sgn_re_enclosure(int * sgn, const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
int qqbar_evaluate_fmpz_mpoly_sgn_im_enclosure(int * sgn, const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
truth_t qqbar_evaluate_fmpz_mpoly_is_real_enclosure(const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
int qqbar_evaluate_fmpq_mpoly_sgn_re_enclosure(int * sgn, const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)
int qqbar_evaluate_fmpq_mpoly_sgn_im_enclosure(int * sgn, const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)
truth_t qqbar_evaluate_fmpq_mpoly_is_real_enclosure(const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)

Variations of the zero test on the value $E$ of `f` at the algebraic
numbers `x` (one per variable of `ctx`), by ball enclosures and a
separation bound, without computing $E$ as an algebraic number.

The sign functions decide the sign of the real part $\operatorname{Re} E$
(`sgn_re`) or of the imaginary part $\operatorname{Im} E$ (`sgn_im`): the
sign of a real number, $E$ itself need not be real. If the sign is
proved, they set `sgn` to $-1$, 0 or 1 and return 1. If the working
precision would exceed `prec_max` bits first, they set `sgn` to 0 and
return 0. The function `is_real` returns `T_TRUE` if $\operatorname{Im} E =
0$, `T_FALSE` if not, and `T_UNKNOWN` at the cap on the precision.

The degree bound `D` is an upper bound of the degree of a number field
that contains the entries *and their complex conjugates*, or 0 to let the
function choose one. Throws if $D < 0$.

The `fmpq_mpoly` versions give the sign 0 and `T_TRUE` for the zero
polynomial; otherwise they test the numerator `f->zpoly` and multiply
the sign by the sign of the rational content of `f`.

::: details
With $y$ the vector of the complex conjugates of the entries, $2
\operatorname{Re} E = f(x) + f(y)$ and $2 i \operatorname{Im} E = f(x) -
f(y)$. The functions build the polynomial $g = f(x_1, \ldots, x_n) \pm
f(x_{n+1}, \ldots, x_{2n})$ in a context with $2n$ variables and the same
ordering, with the entries `x` followed by their conjugates, and run
`_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball` on them with the limit
of work of the public zero test. The merging of equal or opposite
entries in the zero test folds a conjugate onto an entry it equals, or
onto the negative of one: when the entries are closed under conjugation
the merged polynomial uses at most $n$ variables, and when all the
entries are real $f(x) - f(y)$ merges to zero. With $D = 0$, the chosen
degree counts the conjugates as further roots of the same minimal
polynomials.

When the test proves $g(x, y) \ne 0$, its last ball excludes zero, and
the sign is read from it: $2 \operatorname{Re} E$ is real, so the
imaginary part of the ball contains 0 and its real part excludes 0, of
the sign of $\operatorname{Re} E$; $2 i \operatorname{Im} E$ is purely
imaginary, so the imaginary part of the ball has the sign of
$\operatorname{Im} E$.
:::
:::

```c example name=qqbar_evaluate_fmpz_mpoly_sgn_re_enclosure_a1
#include <flint/fmpz_mpoly.h>
#include <flint/qqbar.h>

int main(void)
{
    const char * vars[] = {"x1", "x2"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    qqbar_ptr x;
    int sre, sim;

    fmpz_mpoly_ctx_init(ctx, 2, ORD_LEX);
    fmpz_mpoly_init(f, ctx);
    x = _qqbar_vec_init(2);

    /* x1 - x2 at (i, sqrt 2): real part -sqrt 2, imaginary part 1 */
    fmpz_mpoly_set_str_pretty(f, "x1 - x2", vars, ctx);
    qqbar_i(x + 0);
    qqbar_set_ui(x + 1, 2);
    qqbar_sqrt(x + 1, x + 1);

    qqbar_evaluate_fmpz_mpoly_sgn_re_enclosure(&sre, f, x, 0, 1000, ctx);
    qqbar_evaluate_fmpz_mpoly_sgn_im_enclosure(&sim, f, x, 0, 1000, ctx);
    flint_printf("%d\n%d\n", sre, sim);

    _qqbar_vec_clear(x, 2);
    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
    return 0;
}
```
```output
-1
1
```

::: function
truth_t _qqbar_evaluate_fmpz_mpoly_conjugate_enclosure(acb_t res, const fmpz_mpoly_t f, qqbar_srcptr x, int sign, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)

Runs `_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball` with the limit
of work `QQBAR_IS_ZERO_MAX_WORK` of the public zero test on $f(x) +
\mathrm{sign} \cdot f(\bar{x})$, `sign` being 1 or $-1$, built in a
context with twice the variables of `ctx`, and returns its answer; `res`
(possibly `NULL`) is set as by that function. The degree bound `D`
covers the entries and their conjugates. A context without variables is
allowed. Throws if $D < 0$ or if `sign` is not $\pm 1$.
:::

::: type
_qqbar_conjugate_struct
_qqbar_conjugate_t

The polynomial $f(x) + \mathrm{sign} \cdot f(\bar{x})$ of the variations:
the field `ctx`, a context with twice the variables of that of $f$ and
the same ordering, the polynomial `poly` in it, and the entries `x`
followed by their conjugates (`NULL` for a context without variables).
:::

::: function
void _qqbar_evaluate_fmpz_mpoly_conjugate_init(_qqbar_conjugate_t C, const fmpz_mpoly_t f, qqbar_srcptr x, int sign, const fmpz_mpoly_ctx_t ctx)
void _qqbar_evaluate_fmpz_mpoly_conjugate_clear(_qqbar_conjugate_t C)

Builds and releases the polynomial $f(x) + \mathrm{sign} \cdot
f(\bar{x})$, `sign` being 1 or $-1$, as
`_qqbar_evaluate_fmpz_mpoly_conjugate_enclosure` and the dispatch run
the zero test on it. For a context without variables, `f` is a constant
$c$ and `poly` the constant $(1 + \mathrm{sign}) c$. Throws if `sign` is
not $\pm 1$.
:::

## Zero test by enclosures or exactification {#zero-test-dispatch}

::: function
truth_t qqbar_evaluate_fmpz_mpoly_is_zero(const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
int qqbar_evaluate_fmpz_mpoly_sgn_re(int * sgn, const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
int qqbar_evaluate_fmpz_mpoly_sgn_im(int * sgn, const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
truth_t qqbar_evaluate_fmpz_mpoly_is_real(const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
truth_t qqbar_evaluate_fmpq_mpoly_is_zero(const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)
int qqbar_evaluate_fmpq_mpoly_sgn_re(int * sgn, const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)
int qqbar_evaluate_fmpq_mpoly_sgn_im(int * sgn, const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)
truth_t qqbar_evaluate_fmpq_mpoly_is_real(const fmpq_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)

The zero test and its variations on the value $E$ of `f` at the
algebraic numbers `x` (one per variable of `ctx`), with the arguments and
the answers of the functions by enclosures of the same name
(`qqbar_evaluate_fmpz_mpoly_is_zero_enclosure` and the variations), but
choosing between the enclosures and exactification, the computation of
$E$ by `qqbar_evaluate_fmpz_mpoly` under a degree limit. The answers
`T_TRUE` and `T_FALSE`, and the signs returned with 1, are proved.
`T_UNKNOWN` (or 0 with `sgn` set to 0) means that both routes gave up:
exactification exceeded its degree limit and the enclosures reached
`prec_max`, or the enclosures alone reached it when exactification was
not tried. Exactification never runs without a degree limit, as nothing
bounds its time; the caller can still call `qqbar_evaluate_fmpz_mpoly`
without limits.

The degree bound `D` goes unchanged to the separation bound of the
enclosures; for the variations it covers the entries and their
conjugates. Throws if $D < 0$. The `fmpq_mpoly` versions answer `T_TRUE`
and the sign 0 for the zero polynomial, and otherwise work on the
numerator `f->zpoly`, multiplying the signs by the sign of the content.

::: details
The functions merge `f` at `x` as `_qqbar_evaluate_fmpz_mpoly_merge`
does.

* *First pass.* The first pass of the enclosures runs without its
  separation bound; for a variation the passes run on
  $f(x) \pm f(\bar{x})$. A ball that excludes zero gives the answer.
* *Early exactification.* When the ball contains zero, the merged `f` is
  small (its number of terms times one more than its total degree is at
  most 32) with coefficients of at most 64 bits, and every entry it uses
  has degree at most 4, `qqbar_evaluate_fmpz_mpoly` runs on the merged
  `f` with the degree limit 4 and no limit of bits. An operation on
  numbers of degree at most 4 is cheap: on a small polynomial
  exactification costs less than the bound and the passes that reach it,
  whether it succeeds or fails. It has no limit of bits there and
  carries the height of the coefficients through every intermediate
  result, hence the limit on the coefficients.
* *First stage.* On failure, or when exactification was not tried, the
  passes of the enclosures go on up to $\min(256, \mathrm{prec\_max})$
  bits (`QQBAR_IS_ZERO_BOUND_PREC`), with the separation bound as in the
  function by enclosures, without the maximum over the assignments. A
  decided answer is returned. Otherwise the separation bound $b$ of the
  passes is known.
* *Exactification.* The degree limit is $L(b)$, the largest power of 2
  at most $b / 2048$, clamped to $[2, 4096]$, and the limit of bits is
  $b / L(b)$, or none when no bound fits a word ($b$ is `WORD_MAX`).
  When $L(b) \ge 8$ and no coefficient of the merged `f` has more bits
  than the limit of bits, `qqbar_evaluate_fmpz_mpoly` runs on the merged
  `f` (also for a variation) with these limits. On success of either
  exactification the answer is read from $E$ with `qqbar_is_zero`,
  `qqbar_sgn_re`, `qqbar_sgn_im` or `qqbar_is_real`.
* *Second stage.* On failure, or when exactification was not tried, the
  passes resume from the last precision of the first stage up to
  `prec_max`, followed by the maximum over the assignments with the
  limit of work of the functions by enclosures. Nothing is computed
  twice: the merged polynomial, the passes and the bound are those of
  the first stage.
* *Last exactification.* When the second stage gives up, exactification
  runs with the limits of $b$, unless an exactification already failed
  at a degree limit at least as large.

The constants: the passes still needed reach about $b$ bits, so $b$
measures the cost of the enclosures that exactification would save. Both
routes run the operations of the evaluation of the merged `f`, and
exactification may run most of them before one exceeds its limit; an
operation on algebraic numbers of degree $L$ costs about as much as one
on balls of $2048 L$ bits, which gives $L(b)$. An algebraic number of
degree $L$ whose minimal polynomial has coefficients of $H$ bits takes
about $L H$ bits, so the limit of bits $b / L(b)$ keeps exactification
on numbers no larger than the balls that reach the bound: a bound that
is large because of large coefficients or large exponents gives a limit
that the first operations on the large numbers exceed, and
exactification then fails at once. Below the degree limit 8, few
evaluations stay within the limit while exactification still runs at
least one operation on algebraic numbers per term, so it waits for the
second stage to give up. When no bound fits a word, as with $D = 0$ and
many entries, the enclosures prove no zero and exactification runs at
the largest limit, 4096, the largest at which the costs of the two
routes were compared.
:::
:::

```c example name=qqbar_evaluate_fmpz_mpoly_is_zero_a1
#include <flint/fmpz_mpoly.h>
#include <flint/gr.h>
#include <flint/qqbar.h>

int main(void)
{
    const char * vars[] = {"x1", "x2"};
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_t f;
    qqbar_ptr x;

    fmpz_mpoly_ctx_init(ctx, 2, ORD_LEX);
    fmpz_mpoly_init(f, ctx);
    x = _qqbar_vec_init(2);

    /* (x1^2 + x2^2 - 5)^20 vanishes at (sqrt 2, sqrt 3): the balls up to
       100 bits do not prove it, exactification at a small degree does */
    fmpz_mpoly_set_str_pretty(f, "(x1^2 + x2^2 - 5)^20", vars, ctx);
    qqbar_set_ui(x + 0, 2);
    qqbar_sqrt(x + 0, x + 0);
    qqbar_set_ui(x + 1, 3);
    qqbar_sqrt(x + 1, x + 1);

    truth_println(qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, 12, 100, ctx));
    truth_println(qqbar_evaluate_fmpz_mpoly_is_zero(f, x, 12, 100, ctx));

    _qqbar_vec_clear(x, 2);
    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_ctx_clear(ctx);
    return 0;
}
```
```output
T_UNKNOWN
T_TRUE
```

::: function
truth_t _qqbar_evaluate_fmpz_mpoly_dispatch(int * exact, qqbar_t y, acb_t res, const fmpz_mpoly_t f, qqbar_srcptr x, int sign, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)

The rule shared by the eight functions above, for the zero test
(`sign` 0) or a variation on $f(x) + \mathrm{sign} \cdot f(\bar{x})$
(`sign` 1 or $-1$). If exactification succeeds, sets `exact` to 1 and
`y` to $E$, the value of `f` at `x`, and returns `T_UNKNOWN`; the caller
reads its answer from `y`. Otherwise sets `exact` to 0 and returns the
answer of the enclosures on $f$ or $f(x) \pm f(\bar{x})$; `res`
(possibly `NULL`) is then set as by
`_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball`, and to zero when
`exact` is 1. Throws if $D < 0$ or if `sign` is not 0 or $\pm 1$.
:::

## Polynomial roots {#roots}

::: macro
QQBAR_ROOTS_IRREDUCIBLE
QQBAR_ROOTS_UNSORTED

Flags for the root-finding functions: the polynomial is known to be
irreducible (it may still have content), so that no factorisation is
done; the roots need not be sorted.
:::

::: function
void qqbar_roots_fmpz_poly(qqbar_ptr res, const fmpz_poly_t poly, int flags)
void qqbar_roots_fmpq_poly(qqbar_ptr res, const fmpq_poly_t poly, int flags)

Sets the entries of the array `res` to the $d = \deg(\mathit{poly})$
roots of `poly`, repeated according to multiplicity. Unless
`QQBAR_ROOTS_UNSORTED` is given, the roots are sorted by
`qqbar_cmp_root_order`; copies of a repeated root are always
consecutive. See [](qqbar/roots).
:::

::: function
int qqbar_set_fmpz_poly_root(qqbar_t res, const fmpz_poly_t poly, const acb_t z, slong max_prec)

Sets `res` to the root of `poly` isolated by the complex ball `z` and
returns 1, or returns 0 (leaving `res` unchanged) if the isolation
cannot be certified. `poly` must be the minimal polynomial of the root
(irreducible and primitive, with positive leading coefficient), which is
not checked.

::: details
The enclosure is certified to contain a unique root of `poly` with
`_qqbar_validate_existence_uniqueness` at a working precision of at
most `max_prec` bits; for a linear polynomial, the root is rational and
`z` is only checked to contain it.
:::
:::

::: function
slong qqbar_real_roots_fmpz_poly(qqbar_ptr res, const fmpz_poly_t poly, int flags)
slong qqbar_real_roots_fmpq_poly(qqbar_ptr res, const fmpq_poly_t poly, int flags)

Sets the first entries of `res` to the real roots of `poly`, repeated
according to multiplicity, and returns their number. The array must
have room for $\deg(\mathit{poly})$ entries. Unless
`QQBAR_ROOTS_UNSORTED` is given, the roots are in decreasing order, so
that the output agrees with the first entries of the output of
`qqbar_roots_fmpz_poly`. This is faster than computing all roots, since
nonreal roots are never isolated and factors without real roots are
skipped.
:::

::: function
void qqbar_eigenvalues_fmpz_mat(qqbar_ptr res, const fmpz_mat_t mat, int flags)
void qqbar_eigenvalues_fmpq_mat(qqbar_ptr res, const fmpq_mat_t mat, int flags)

Sets the entries of `res` to the eigenvalues of the square matrix
`mat`, repeated according to algebraic multiplicity, by computing the
characteristic polynomial and calling `qqbar_roots_fmpz_poly` with the
same flags.
:::

::: function
int _qqbar_roots_poly_squarefree(qqbar_ptr roots, qqbar_srcptr coeffs, slong len, slong deg_limit, slong bits_limit)

Sets `roots` to the $d = \mathit{len} - 1$ roots of the squarefree
polynomial $f = a_0 + \cdots + a_d x^d$ with algebraic coefficients
`coeffs` ($a_d \ne 0$), and returns 1; returns 0 if a limit is
exceeded.

::: details
An annihilating polynomial with rational coefficients is the product
$g = \prod (\tilde a_0 + \tilde a_1 x + \cdots + \tilde a_d x^d)$ over
all combinations of conjugates $\tilde a_k$ of the coefficients. It is
computed numerically, as a product of polynomials with ball
coefficients by binary splitting, and multiplied by a power of the
common denominator of the coefficients so that its coefficients are
integers that can be read off once the precision is high enough. Then
$g$ is factored and the factors are matched against the numerical roots
of $f$. Since $g$ can be huge, the computation is aborted when its
degree (the number of conjugate combinations) or size exceeds
`deg_limit` or `bits_limit` (nonpositive values remove the limits, but the function can
still fail if $g$ exceeds machine size). For polynomials that may have
repeated roots, use `gr_poly_roots` with a `qqbar` context, which
performs a squarefree factorisation first; `gr_poly_roots_other`
computes algebraic roots of polynomials over other rings.
:::
:::

## Roots of unity and trigonometric functions {#trig}

The following functions take rational numbers as two words `p`, `q`
rather than as `fmpq_t`, since the minimal polynomials have degree
$O(q)$ and only small $q$ are feasible. The inputs need not be reduced
but should not be close to the limits of a word, as they may be added
or multiplied internally.

::: function
void qqbar_root_of_unity(qqbar_t res, slong p, ulong q)
void qqbar_exp_pi_i(qqbar_t res, slong p, ulong q)

Sets `res` to the root of unity $e^{2 \pi i p / q}$ or $e^{\pi i p /
q}$. The minimal polynomial is a cyclotomic polynomial.
:::

::: function
int qqbar_is_root_of_unity(slong * p, ulong * q, const qqbar_t x)

Returns whether `x` is a root of unity, that is, whether its minimal
polynomial is cyclotomic. If so and if `p` and `q` are not `NULL`, sets
them to the integers with $0 \le p < q$ and $\gcd(p, q) = 1$ such that $x
= e^{2 \pi i p / q}$.
:::

::: function
void qqbar_cos_pi(qqbar_t res, slong p, ulong q)
void qqbar_sin_pi(qqbar_t res, slong p, ulong q)
int qqbar_tan_pi(qqbar_t res, slong p, ulong q)
int qqbar_cot_pi(qqbar_t res, slong p, ulong q)
int qqbar_sec_pi(qqbar_t res, slong p, ulong q)
int qqbar_csc_pi(qqbar_t res, slong p, ulong q)

Sets `res` to $\cos(\pi x)$, $\sin(\pi x)$, $\tan(\pi x)$, $\cot(\pi x)$,
$\sec(\pi x)$ or $\csc(\pi x)$ for $x = p/q$. The functions with an
`int` return value return 1, or 0 if $x$ is a pole. The cosine uses the
minimal polynomial of $\cos(2 \pi / n)$ (`fmpz_poly_cos_minpoly`), and
the other functions are reduced to it.
:::

::: function
int qqbar_log_pi_i(slong * p, ulong * q, const qqbar_t x)

If $y = \log(x) / (\pi i)$ is algebraic, which happens exactly when $x$
is a root of unity and then $y$ is rational, sets $p/q$ to $y$ in lowest
terms with $-1 < y \le 1$ and returns 1; otherwise returns 0.
:::

::: function
int qqbar_atan_pi(slong * p, ulong * q, const qqbar_t x)
int qqbar_asin_pi(slong * p, ulong * q, const qqbar_t x)
int qqbar_acos_pi(slong * p, ulong * q, const qqbar_t x)
int qqbar_acot_pi(slong * p, ulong * q, const qqbar_t x)
int qqbar_asec_pi(slong * p, ulong * q, const qqbar_t x)
int qqbar_acsc_pi(slong * p, ulong * q, const qqbar_t x)

If $y = f(x) / \pi$ is algebraic, where $f$ is the principal branch of
the inverse trigonometric function, sets $p/q$ to $y$ (necessarily
rational) in lowest terms and returns 1; otherwise returns 0. The ranges
are $|y| < \frac{1}{2}$ for atan, $|y| \le \frac{1}{2}$ for asin and
acsc, $0 \le y \le 1$ for acos and asec, and $-\frac{1}{2} < y \le
\frac{1}{2}$ for acot.
:::

## Guessing and simplification {#guessing}

::: function
int qqbar_guess(qqbar_t res, const acb_t z, slong max_deg, slong max_bits, int flags, slong prec)

Tries to find an algebraic number of degree at most `max_deg` and height
of at most `max_bits` bits contained in the ball `z`, using LLL to find
an integer relation between $1, z, \ldots, z^{\mathit{max\_deg}}$ at
working precision `prec`. Returns 1 and sets `res` on success. The
result is only a heuristic: success does not prove that the number
behind `z` equals `res`, and failure does not prove that no such
algebraic number exists.

::: details
The precision should normally be the precision at which `z` was
computed, and of the order of `max_deg` times `max_bits` at least. If
`flags` is 1, a search with `max_deg`/4 is tried first when `max_deg`
exceeds 8. A single search is done; when the size of the answer is
unknown, call the function repeatedly with increasing parameters.
:::
:::

::: function
int qqbar_express_in_field(fmpq_poly_t res, const qqbar_t alpha, const qqbar_t x, slong max_bits, int flags, slong prec)

Tries to express `x` in the number field $\mathbb{Q}(\alpha)$: on
success, returns 1 and sets `res` to a polynomial $f$ of degree less
than $\deg \alpha$ with $f(\alpha) = x$. The identity is verified
exactly, so success is proved. Failure does not prove that $x \notin
\mathbb{Q}(\alpha)$.

::: details
A relation between $1, \alpha, \ldots, \alpha^{d-1}$ and $x$ is searched
with LLL at working precision `prec`; if $x \in \mathbb{Q}(\alpha)$, a
large enough precision always finds it. A rational `x` is handled
directly. The parameters `max_bits` and `flags` are currently ignored.
A single search is done; call the function repeatedly with increasing
`prec` if needed.
:::
:::

## Symbolic expressions and radicals {#fexpr}

The functions in this section use `fexpr_t` (see [](fexpr)) and are
declared only if `fexpr.h` is included before `qqbar.h`. See
[](qqbar/formulas) for examples.

::: function
void qqbar_get_quadratic(fmpz_t res_a, fmpz_t res_b, fmpz_t res_c, fmpz_t res_q, const qqbar_t x, int factoring)

For `x` of degree 1 or 2, computes integers $a$, $b$, $c$, $q$ with $x =
(a + b \sqrt{c})/q$, $q > 0$, $\gcd(a, b, q) = 1$ and $c$ not a perfect
square; for rational `x`, $b = c = 0$.

::: details
For a Gaussian rational, $c = -1$. Otherwise $c$ is derived from the
discriminant according to `factoring`: 0 removes only factors of two,
1 factors completely so that $c$ is squarefree (expensive for large
discriminants), and 2 removes small square factors found by smooth
factorisation, which gives nice output in most cases without the risk
of a hard factorisation.
:::
:::

::: function
int qqbar_set_fexpr(qqbar_t res, const fexpr_t expr)

Sets `res` to the algebraic number given by the expression `expr` and
returns 1, or returns 0 if `expr` is not understood.

::: details
The expression is evaluated statically with `qqbar` arithmetic; no
symbolic simplification is done. Supported are integers, `Decimal`
literals, arithmetic with algebraic operands, `Sqrt`, `Pow` with a
rational exponent, the constants `NumberI` and `GoldenRatio`,
`RootOfUnity`, `Floor`, `Ceil`, `Abs`, `Sign`, `Csgn`, `Conjugate`, `Re`,
`Im`, `Max`, `Min`, trigonometric functions of rational multiples of
`Pi`, `Exp` of rational multiples of `Pi * NumberI`, and the
constructors `AlgebraicNumberSerialized` (whose data is trusted),
`PolynomialRootIndexed` and `PolynomialRootNearest`. This covers the
output of all `qqbar_get_fexpr` functions. Expressions such as `Sub(Pi,
Pi)`, `Div(1, Infinity)` or `Sum(n, For(n, 1, 10))` are not supported,
although their values are algebraic.
:::
:::

::: function
void qqbar_get_fexpr_repr(fexpr_t res, const qqbar_t x)

Sets `res` to `AlgebraicNumberSerialized(List(coeffs), enclosure)`,
which reflects the internal representation exactly. It can be read back
with `qqbar_set_fexpr` cheaply and is the recommended format for
serialisation, although it is not meant for human readers.
:::

::: function
void qqbar_get_fexpr_root_nearest(fexpr_t res, const qqbar_t x)
void qqbar_get_fexpr_root_indexed(fexpr_t res, const qqbar_t x)

Sets `res` to `PolynomialRootNearest(List(coeffs), point)`, where the
decimal `point` is closer to `x` than to any other root, or to
`PolynomialRootIndexed(List(coeffs), index)`, where `index` (starting
from 1) is the position of `x` among the roots in the order of
`qqbar_cmp_root_order`. Both describe `x` unambiguously and readably,
and can be read back with `qqbar_set_fexpr`, at the cost of root
isolation.
:::

::: function
int qqbar_get_fexpr_formula(fexpr_t res, const qqbar_t x, ulong flags)

Tries to write `x` as a closed-form expression with arithmetic
operations, radicals and possibly exponentials or trigonometric
functions, without `PolynomialRootNearest` or `PolynomialRootIndexed`.
Returns 1 on success and 0 on failure. `flags` selects the methods (with
`flags` = 0 only rational numbers are handled).
:::

::: macro
QQBAR_FORMULA_GAUSSIANS
QQBAR_FORMULA_QUADRATICS
QQBAR_FORMULA_CYCLOTOMICS
QQBAR_FORMULA_CUBICS
QQBAR_FORMULA_QUARTICS
QQBAR_FORMULA_QUINTICS
QQBAR_FORMULA_DEPRESSION
QQBAR_FORMULA_DEFLATION
QQBAR_FORMULA_SEPARATION
QQBAR_FORMULA_ALL

Methods for `qqbar_get_fexpr_formula`: recognise Gaussian rationals $a +
bi$; write quadratic numbers as $a + b \sqrt{d}$; recognise elements of
cyclotomic fields, by trying plausible fields, finding candidate
representations with LLL and verifying them exactly (heuristic, not
guaranteed to find all); solve cubics, quartics and quintics (not yet
implemented); depression (not yet implemented); deflation, which
handles numbers $a^{1/n}$ where $a$ has a closed form; separation into
real and imaginary parts $a + bi$ or modulus and sign $m s$, tried as a
fallback when the other methods fail. `QQBAR_FORMULA_ALL` enables all
methods, which can be expensive.
:::

::: macro
QQBAR_FORMULA_EXP_FORM
QQBAR_FORMULA_TRIG_FORM
QQBAR_FORMULA_RADICAL_FORM
QQBAR_FORMULA_AUTO_FORM

The form used for elements of cyclotomic fields. The automatic form (0,
the default) gives radicals for numbers of low degree, trigonometric
functions for real numbers and complex exponentials for nonreal
numbers; the other flags (not fully implemented) request exponentials,
trigonometric functions or radicals.
:::

## Internal functions {#internal}

::: function
void qqbar_fmpz_poly_composed_op(fmpz_poly_t res, const fmpz_poly_t A, const fmpz_poly_t B, int op)

For nonconstant `A` and `B`, sets `res` to a polynomial whose roots are
$a + b$ (`op` = 0), $a - b$ (1), $a b$ (2) or $a / b$ (3) for all roots
$a$ of `A` and $b$ of `B`, with multiplicity. For `op` = 3, `B` must not
have the root zero. The polynomial is computed from power sums with
power series arithmetic over $\mathbb{Q}$, see
[](algorithms/exact/qqbar-arithmetic).
:::

::: function
void qqbar_fmpz_poly_symmetric_composed_op(fmpz_poly_t res, const fmpz_poly_t A, int op)

For `A` of degree $d \ge 2$ with roots $a_1, \ldots, a_d$, sets `res` to
a nonzero integer multiple of the polynomial of degree $d(d-1)/2$ with
roots $a_i + a_j$ (`op` = 0), $(a_i - a_j)^2$ (`op` = 1) or $a_i a_j$
(`op` = 2) for $1 \le i < j \le d$. For two distinct roots $x$, $y$ of an
irreducible `A` (such as complex conjugates), this annihilates $x + y$,
$(x - y)^2$ or $x y$ with half the degree of the polynomial from
`qqbar_fmpz_poly_composed_op`.
:::

::: function
void qqbar_binary_op(qqbar_t res, const qqbar_t x, const qqbar_t y, int op)

Sets `res` to $x + y$, $x - y$, $x y$ or $x / y$ for `op` = 0, 1, 2, 3.
Trivial cases such as rational operands are not handled here (the
public arithmetic functions do that), but structure is exploited to
avoid factoring a composed polynomial of degree $\deg x \deg y$ when
possible.

::: details
In order: equal operands are handled directly; if an operand is
quadratic, closed formulas (both quadratic) or a norm of degree $2 \deg
x$ certified irreducible modulo a prime are used; for operands of equal
degree at least 4, a rational result is guessed and verified; if one
operand lies in the field generated by the other, or both in a common
cyclotomic field (detected by modular tests), the operands are
expressed in that field with LLL and exact verification and the result
is computed by linear algebra there, or the minimal polynomial of the
result is guessed with LLL and proved by a numerical evaluation at
sufficient precision, all within a budget proportional to the
estimated cost of the fallback; distinct conjugates use the symmetric
composed polynomial of half degree; otherwise the composed polynomial
is factored and the factor vanishing at the numerical value is
selected. See [](algorithms/exact/qqbar-arithmetic).
:::
:::

::: function
int _qqbar_validate_uniqueness(acb_t res, const fmpz_poly_t poly, const acb_t z, slong max_prec)

Given a ball `z` known to contain at least one root of `poly`, tries to
prove that it contains exactly one, by one step of the interval Newton
method on a slightly enlarged ball. On success sets `res` to the
resulting (possibly smaller) enclosure of the root and returns 1;
otherwise returns 0. The working precision is chosen from the accuracy
of `z`, up to `max_prec` bits (a value of 0 selects it automatically).
Uniqueness on the enlarged ball implies uniqueness on `z` but not
existence, which must be known beforehand.
:::

::: function
int _qqbar_validate_existence_uniqueness(acb_t res, const fmpz_poly_t poly, const acb_t z, slong max_prec)

Like `_qqbar_validate_uniqueness`, but for an arbitrary ball `z`: proves
that `z` contains exactly one root of `poly` (one interval Newton step
whose result lies in the interior of `z`). For a real (or purely
imaginary) ball the step is done on the real line (or imaginary axis),
which proves that the root lies there.
:::

::: function
void _qqbar_enclosure_raw(acb_t res, const fmpz_poly_t poly, const acb_t z, slong prec)
void qqbar_enclosure_raw(acb_t res, const qqbar_t x, slong prec)

Sets `res` to an enclosure of the root of `poly` isolated by `z` (or of
`x`) with about `prec` bits of accuracy, by interval Newton steps with
doubling precision; if a step fails to improve the accuracy enough, the
roots are recomputed from scratch at higher precision. If `z` is already
accurate enough, it is returned without rounding. When `poly` has degree
above 1, a real or imaginary part of `z` that is exact is kept exact in
`res`. The result is not polished as by `qqbar_get_acb`.
:::

::: function
int _qqbar_acb_lindep(fmpz * rel, acb_srcptr vec, slong len, int check, slong prec)

Tries to find an integer vector `rel` with $\sum_i \mathit{rel}_i
\mathit{vec}_i \approx 0$ using LLL. The working precision is the
smaller of `prec` and the relative accuracy of `vec`; 95% of the bits
go into the LLL matrix and the remaining 5% are used to check the
relation by evaluating it in ball arithmetic. If `check` is set, the
return value says whether this check passed; otherwise it says whether
the algorithm ran normally (it fails, for example, for non-finite
input). A passed check is a heuristic filter against spurious
relations, not a proof.
:::

::: function
int _qqbar_fast_detect_simple_principal_surd(const qqbar_t x)

Returns 1 if `x` is cheaply recognised, from its minimal polynomial $q
t^d - p$ and its enclosure, as the principal root $(p/q)^{1/d}$ of a
positive rational number with $d \ge 2$, and 0 otherwise (0 does not
prove the contrary). Used to speed up `qqbar_root_ui`.
:::
