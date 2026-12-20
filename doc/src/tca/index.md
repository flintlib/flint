---
title: tca.h
header: tca.h
description: Exact real and complex numbers by tower arithmetic: numbers in towers of extension fields built on demand over the rationals, with complete zero tests for algebraic numbers, relation searches for transcendental ones, and the gr interface.
category: Exact real and complex numbers
order: 0.1
---

The module `tca` provides exact real and complex numbers, of type
`tca_t`, computed by *tower arithmetic*. The numbers are used through
[](gr) contexts created by `gr_ctx_init_tca`; such a context is called
a *`tca` field*. The module is the current implementation of tower
arithmetic in FLINT; Calcium (the `ca` modules, [](ca)) is the legacy
implementation.

A `tca` field keeps a collection of towers of field extensions
([](gr_tower)) built on the common ground field $\mathbb{Q}$. Every
element is a number of one of the towers, which are created, extended,
refined and merged on demand as numbers are computed.

Field arithmetic is formal arithmetic in a tower. The zero test is
complete for algebraic numbers (dynamic evaluation). It decides numbers
involving exponentials and logarithms by searching for relations
between the generators (complete by Schanuel's theorem), and the
special functions add their known identities.

The elements are used through the generic functions of `gr.h`
(`gr_add`, `gr_is_zero`, `gr_sqrt`, `gr_exp`, `gr_poly_roots`,
`gr_mat_det`, ...), which dispatch to the functions below. There are
four fields: the complex field of all the numbers the towers can
represent, its real subfield, and the complex and real algebraic
numbers. The contexts are thread-safe.

The design, its guarantees and its relation to Calcium are described in [](guide/types/tower-arithmetic);
[](tca/using) shows how to use the fields; the algorithms are in
[](algorithms/exact).

```c example name=tca_first
#include <flint/flint.h>
#include <flint/gr.h>
#include <flint/tca.h>

int main(void)
{
    gr_ctx_t QQ, K;
    gr_ptr x, y;
    int status = GR_SUCCESS;

    gr_ctx_init_fmpq(QQ);
    gr_ctx_init_tca(K, QQ, 0);
    x = gr_heap_init(K);
    y = gr_heap_init(K);

    /* sqrt(5 + 2 sqrt(6)) - sqrt(2) - sqrt(3) */
    status |= gr_set_str(x, "sqrt(5 + 2*sqrt(6)) - sqrt(2) - sqrt(3)", K);
    flint_printf("zero: %d\n", gr_is_zero(x, K) == T_TRUE);

    /* exp(pi*i/3) */
    status |= gr_set_str(y, "exp(pi*i/3)", K);
    status |= gr_println(y, K);

    gr_heap_clear(x, K);
    gr_heap_clear(y, K);
    gr_ctx_clear(K);
    gr_ctx_clear(QQ);
    flint_cleanup();
    return status;
}
```
```output
zero: 1
a4+1 {a4 = exp(2*pi*i/3)}
```

The first number is zero: $6 = 2 \cdot 3$ makes $\sqrt 6 = \sqrt 2
\sqrt 3$, and the square root of $5 + 2\sqrt 6$ is found in
$\mathbb{Q}(\sqrt 2, \sqrt 3)$ to be $\sqrt 2 + \sqrt 3$.

The second number is printed in terms of the generators of its tower,
followed by their definitions: $e^{\pi i/3} = 1 + \zeta_3$, since the
roots of unity of a `tca` field are products of powers of roots of
unity of prime power orders. The names $a_1, a_2, \ldots$ are given in
order of creation, so that `a4` follows $\sqrt 2$, $\sqrt 3$ and
auxiliary generators of the computation.

## Contexts {#contexts}

::: function
void gr_ctx_init_tca(gr_ctx_t ctx, gr_ctx_t base, int flags)

Initializes `ctx` to a `tca` field over `base` (currently the
rational numbers, `gr_ctx_init_fmpq`). `flags` selects the field:

- by default, the complex field of all the numbers the towers can
  represent;
- with `TCA_REAL`, its real subfield;
- with `TCA_ALGEBRAIC`, the algebraic numbers.

The two flags combine to give the real algebraic numbers. The four
contexts print as "Complex numbers (tca)", "Real numbers (tca)",
"Complex algebraic numbers (tca)" and "Real algebraic numbers (tca)".

With `TCA_UNLIMITED`, no operation fails because a precision, degree
or number of tries was exhausted ([](#unlimited)).
`GR_TOWER_MERGE_EXPRESS` enables low-effort expression searches when
towers are merged.

::: details
In a real context, an operation whose result would not be real fails
with `GR_DOMAIN`: $i$, roots and logarithms of negative numbers,
inverse trigonometric functions outside their real domains,
conversions of nonreal numbers. `gr_poly_roots` returns the real roots
only (for rational polynomials, only the real roots are isolated), and
`gr_factor` gives quadratic factors for the pairs of nonreal roots.
Since all elements are real, the tests are sign tests.

In an algebraic context, $\pi$ is not available, and the elementary
functions are available only at the arguments where their values are
algebraic ($\exp(0)$, $\log(1)$, $\cos(0)$, $1^y$, $x^{p/q}$, ...,
decided by the Lindemann–Weierstrass and Gelfond–Schneider theorems);
at the other arguments they fail with `GR_DOMAIN`.

The restrictions apply to the operations called by the user, not to
the intermediate values of the implementation: $\arccos(1/2) = \pi/3$
in the real field goes through complex logarithms.

The real and algebraic fields can also be created as views of a
complex field sharing its elements (`gr_ctx_init_tca_view`).

Every operation on a context holds a recursive mutex of the context,
because operations may refine or merge the shared towers and update
the cached representation of elements. Operations on one context are
therefore serialized, except for the lock-free arithmetic of rational
elements and of dense elements of the same number field. Distinct
contexts are independent.

How the towers are managed (sharing, collection, naming of generators)
is described in [](tca/using).
:::
:::

::: macro
TCA_REAL
TCA_ALGEBRAIC
TCA_UNLIMITED

Flags of `gr_ctx_init_tca`: the real subfield, the algebraic subfield,
and the unlimited mode (`GR_TOWER_OPT_UNLIMITED`). The flags share their
space with the merge flags of [](gr_tower) (`GR_TOWER_MERGE_EXPRESS`).
:::

::: function
void gr_ctx_init_tca_view(gr_ctx_t ctx, gr_ctx_t parent, int field_flags)
int tca_ctx_same_state(gr_ctx_t ctx1, gr_ctx_t ctx2)

Initializes `ctx` to a *view* of the `tca` field `parent`: a context
sharing its towers, registry, generator names and lock (and hence
its elements), restricted further by `field_flags` (`TCA_REAL`,
`TCA_ALGEBRAIC`, added to those of `parent`). The shared state is
reference counted: `parent` and its views may be cleared in any order.

`gr_set_other` converts elements between contexts:

- between contexts of the same state (`tca_ctx_same_state`), it copies
  the element and checks that it lies in the target field;
- between different states, it transfers the element structurally: the
  generators it involves are recreated in the target state from their
  definitions, with the roots matched by their enclosures, so that
  even roots closer than their printed approximations keep their
  identity.

The real field is thus the real subfield of a complex field whose
computations it shares: its values are computed through the complex
numbers where that is the natural way, and only the values entering it
are checked.

As everywhere in `gr`, the operations of a view assume that their
operands are elements of the view. An element of the complex field can
be used directly in its real view without going through
`gr_set_other`, since the elements have the same representation. Such
an element is not checked for realness, and the sign tests,
comparisons and rounding functions of the view then act on its real
part.

::: details
Membership of the subfield is enforced where values enter it from
outside the operations:

- conversions;
- `gr_set_str`, whose definitions may introduce auxiliary nonreal
  generators, as long as the value is real;
- `gr_gens`, which lists only the definitions lying in the subfield
  (in a real field, not $i$ or $\exp(i)$).

The realness test is numerical when the imaginary part is separated
from zero, and otherwise the exact test $\overline{x} = x$.

The results of the elementary functions, of root finding and of
factorization in a real field are rewritten in real generators (the
tangent normal form of the trigonometric constants, the half-angle
substitution for the trigonometric functions): see
[](algorithms/exact/tower-real-fields).
:::
:::

## The unlimited mode {#unlimited}

A `tca` field gives up on an operation (`GR_UNABLE`, or `T_UNKNOWN`
for a predicate) when the effort it is allowed to spend is exhausted.
The effort is bounded by the *effort limits*:

- the precision of the numerical separations and relation searches;
- the degrees up to which polynomials are factored and irreducibility
  is proved;
- the numbers of places tried;
- the sizes of special values computed exactly.

These bounds are tuning options (`tca_ctx_set_option`,
[](gr_tower#tuning-options)).

In the *unlimited mode* (the flag `TCA_UNLIMITED`, or the option
`GR_TOWER_OPT_UNLIMITED`), an operation which would fail for this
reason is repeated with all the effort limits doubled, and again,
until it succeeds. An unlimited field never fails prematurely, and can
replace [](qqbar) where a computation may take as long as it needs.

The options keep their meaning as the starting values, and the options
which only choose between algorithms are unaffected. Each round tries
all the methods of an operation again with the larger limits, so that
a fast heuristic is never skipped for a slow one.

An operation which fails for other reasons (an unsupported function, a
point on a branch cut) fails at once.

An operation which no method can decide does not terminate in the
unlimited mode; in the limited mode it gives `T_UNKNOWN` after the
effort limits. This is the case of a zero test of a number which is
zero by an identity between transcendental constants that the relation
searches do not know. See [](algorithms/exact/effort-limits).

## Choice of generators, options and printing {#options}

::: function
void tca_ctx_set_gen_flags(gr_ctx_t ctx, int flags)
int tca_ctx_gen_flags(gr_ctx_t ctx)

Sets or gets the flags which determine how new generators are chosen.
By default (the flags 0):

- the square root of a negative rational number is the single
  generator $\sqrt{-A}$;
- roots of unity of composite orders are products of roots of unity of
  prime power orders (linearly disjoint fields: canonical, sparse
  representations, monomials for the powers of roots of unity);
- square roots of positive rationals are products of square roots of
  primes.

Each flag changes one of these choices:

- `GR_TOWER_GENS_SPLIT_IMAGINARY`: the square root of a negative
  rational number is $i \sqrt{A}$, with the generators $i$ and
  $\sqrt{p}$ for the primes $p$ dividing $A$, shared with the real
  square roots.
- `GR_TOWER_GENS_COMPOSITE_ROOTS`: a root of unity is a power of one
  generator $\zeta_N$ (a root of $\Phi_N$) for $N$ the least common
  multiple of the orders requested, as in Calcium.

  Arithmetic within one cyclotomic field is then dense univariate
  (3–4 times faster for $\mathbb{Q}(\zeta_{60})$ and
  $\mathbb{Q}(\zeta_{255})$), but computations involving many orders
  build large fields (the DFT benchmark is several times slower).

  Towers merged in this mode adjoin a missing root of unity as
  $\zeta_L$ for $L$ the least common multiple of its order and those
  present, which become powers of it. This holds up to the degree
  limit and `GR_TOWER_CYCLOTOMIC_ORDER_LIMIT`, beyond which roots of
  prime power orders are used.

  Setting the flag sets the option
  `GR_TOWER_OPT_CYCLOTOMIC_DEGREE_LIMIT` to
  `GR_TOWER_COMPOSITE_ROOTS_DEGREE`, 128, when it is 0; clearing the
  flag sets the option to 0.
- `GR_TOWER_GENS_COMPOSITE_RADICALS`: the square root of a positive
  rational $A B^2 / D^2$ ($A$ squarefree) is $B \sqrt{A} / D$ with
  $\sqrt{A}$ one generator. Relations such as
  $\sqrt{6} = \sqrt{2}\sqrt{3}$ are then found by the merges rather
  than by construction.

The flags are a view of the options `GR_TOWER_OPT_SPLIT_IMAGINARY`,
`GR_TOWER_OPT_CYCLOTOMIC_DEGREE_LIMIT` and
`GR_TOWER_OPT_COMPOSITE_RADICALS`. Elements created before a change
remain valid and compatible with the new ones.
:::

::: function
int tca_ctx_set_option(gr_ctx_t ctx, slong option, slong value)
slong tca_ctx_get_option(gr_ctx_t ctx, slong option)

Sets or gets a tuning option ([](gr_tower#tuning-options)) of the
`tca` field. The options are shared by the views and the towers of the
field; a change takes effect at once, also for the existing elements.
Returns `GR_DOMAIN` for a value out of the range of the option.

The Python interface takes the names of the options
(`gr_tower_option_name`), also as keyword arguments of the
constructors (`ComplexField_tca(cyclotomic_degree_limit=64)`).
:::

::: function
void tca_ctx_set_print(gr_ctx_t ctx, int flags, slong digits)
int tca_ctx_print_flags(gr_ctx_t ctx)
int tca_ctx_field_flags(gr_ctx_t ctx)

`tca_ctx_set_print` selects how elements are printed, by any
combination of:

- `GR_TOWER_PRINT_NUMERIC`: a numerical value with `digits` digits;
- `GR_TOWER_PRINT_SYMBOLIC`: the expression in the generators;
- `GR_TOWER_PRINT_DEFS`: the definitions of the generators the
  expression involves, transitively, in definition order;
- `GR_TOWER_PRINT_REDUCED`: an element computed before its tower was
  simplified is printed in the current form of the tower (a reduced
  copy is made at each printing; the element is not changed).

The default is the expression with the definitions. For instance
$2 + e^2 + 3 e^{e^2}$ prints as
`3*t2+t1+2 {t1 = exp(2); t2 = exp(t1)}`, as `3*t2+t1+2` without the
definitions, as `4863.92` numerically, and as
`4863.92 {3*t2+t1+2 where t1 = exp(2); t2 = exp(t1)}` with
everything. A rational number prints as such.

The definitions are written as `sqrt(x)`, `root(x, n)`, `exp(x)`,
`log(x)`, `exp(2*pi*i/n)` and, for an algebraic generator without a
closed form, `root(m(a), approximation)` with the minimal polynomial
`m` over the field below. They are given in the order of creation of
the generators, so that a definition only involves earlier ones.

The field flags are those of `gr_ctx_init_tca`.

::: details
The numerical value omits a real or imaginary part which is zero
to within the working precision (as for $\sqrt{-163}$, printed as
`12.7671*i`).

The printed form with the definitions is read back by `gr_set_str`:
the definitions are evaluated in order, each in the names defined
before it, then the expression in all of them. The names are local to
the string, so a string printed in one context or session is read in
another.

Printing is cheap: an element is printed as it is stored. A tower
shared by several elements may be simplified after an element was
computed (a zero test refines a modulus, or finds that a generator is
algebraic over the others); the element then keeps its value and its
old normal form until an operation uses it, and prints in that form,
which is correct (it reads back to an equal element) but may involve
generators that the tower now expresses through others. With
$r = \sqrt e$ and $h = e^{1/2}$, after `r - h == 0` has returned true,
`r + h` computed before the test prints as
`a1+t2 {t2 = exp(1/2); t1 = exp(1); a1 = sqrt(t1)}`, and as
`2*t2 {t2 = exp(1/2)}` with `GR_TOWER_PRINT_REDUCED`, which prints a
reduced copy (the reduction may be expensive in a large tower, and is
made at each printing: no operation, and no printing, writes to its
operands).

A `root(m, approximation)` definition takes the unique root of `m`
within the precision of the approximation; the digits printed for a
root are enough to separate it from the other roots of its
polynomial. The string is rejected with `GR_UNABLE` when several
roots agree to the given digits.

A string without definitions is read in the generators of the context
by their names, with `pi`, `i` and the elementary functions
(`sqrt(2)`, `exp(a1)`).

Conversions between `tca` contexts (`gr_set_other`), for instance
from the complex field into the real or algebraic subfield, do not go
through strings but transfer the generators structurally; the
conversion fails if the number does not belong to the target field.
:::
:::

::: macro
GR_TOWER_PRINT_NUMERIC
GR_TOWER_PRINT_SYMBOLIC
GR_TOWER_PRINT_DEFS
GR_TOWER_PRINT_REDUCED

:::

The symbolic expression of an element (`gr_get_fexpr`) is
`Where(expr, Def(a_1, Sqrt(2)), Def(t_1, Exp(a_1)), ...)`. The
generators are the symbols `a_1`, `t_1`, ... (`Pi` and `NumberI` for
$\pi$ and $i$). The definitions are written as `Exp`, `Log`, `Sqrt`,
`Pow(x, Div(1, n))`, `Exp(Div(Mul(2, Pi, NumberI), n))` and
`PolynomialRootNearest(List(...), Decimal(...))`. The last form takes
the origin polynomial over $\mathbb{Q}$ when the generator has one,
and otherwise the coefficients of the minimal polynomial over the
field below as expressions. The LaTeX form follows from
`fexpr_get_str_latex`.

## Conversions and access to the towers {#towers}

::: function
int tca_get_qqbar(qqbar_t res, const tca_t x, gr_ctx_t ctx)
int tca_get_acb(acb_t res, const tca_t x, slong prec, gr_ctx_t ctx)
int tca_get_d(double * res, const tca_t x, gr_ctx_t ctx)
int tca_root_ui(tca_t res, const tca_t x, ulong n, gr_ctx_t ctx)
gr_tower_struct * tca_get_tower(slong * level, const tca_t x, gr_ctx_t ctx)
const fmpz_mpoly_q_struct * tca_get_data(const tca_t x, gr_ctx_t ctx)
void tca_ctx_stats(gr_ctx_t ctx)
slong tca_ctx_num_towers(gr_ctx_t ctx)

Conversions and access to the underlying tower representation of an
element. The tower stays valid while `x` lives in it: towers without
elements are collected.

- `tca_get_qqbar`, the `qqbar` conversion, rebuilds the algebraic part
  of the tower over $\mathbb{Q}$ when the tower has transcendental
  generators which neither the element nor the moduli involve.
- `tca_get_d` returns a double within one ulp of a real element (0
  below the subnormal range). It raises the precision of the enclosure
  until it has 60 bits of relative accuracy, up to the numeric
  precision limit. It returns `GR_DOMAIN` for a nonreal element and
  `GR_UNABLE` when realness is unknown or the limit is reached.
- `tca_get_data` returns the element as a `fmpz_mpoly_q` over the flat
  context of its tower. The element is converted to that
  representation in place if it is currently stored as a rational
  number, in dense form or with a factored denominator (see
  `tca_struct`). The pointer stays valid until the next operation
  involving `x`.
- `tca_ctx_stats` prints the number of towers, their largest degree
  and the number of steps. With the environment variable
  `GR_TOWER_STATS_VERBOSE` set, it also prints the sizes of the moduli
  of every tower with at least two steps (flat terms and coefficient
  bits, or "deferred", and nested coefficients).
- `tca_ctx_num_towers` returns the number of towers of the context
  after collecting the unused ones.
:::

## Elements and their representations {#elements}

::: type
tca_struct
tca_t

The elements of the `tca` fields (`elem_size` of the context); a
`tca_t` is an array of length one of `tca_struct`, permitting it to be
passed by reference.

The structure is public so that its data can be read without copies,
but it must not be written: an element refers to a tower shared with
other elements, and the context converts, reduces and moves the data
of an element lazily, under its lock, when the element is the result
of an operation (never when it is a source operand). The fields:

::: details
* `slong repr`: which member of the union `elem` holds the
  element, one of the constants below.
* `fmpq elem.q` (`TCA_REPR_RATIONAL`): a rational number.
* `fmpz_mpoly_q_struct elem.flat.data` and
  `fmpz_mpoly_ctx_struct * elem.flat.mctx` (`TCA_REPR_FLAT`): a
  fraction over the flat context of the tower. The context and the
  reduction of the data may lag behind the tower: an operation reading
  the element works on a converted copy, and the element itself is
  brought up to date only when it is a result or by `tca_get_data`,
  through which the data should be read.
* `fmpq_poly_struct elem.dense.poly` (`TCA_REPR_DENSE`): a canonical
  polynomial of degree less than $d$ in the first generator $a$ of the
  tower, of degree $d$ (the modulus is obtained with
  `tca_get_fmpq_poly`). The other member of this branch,
  `elem.dense.nf`, is internal.
* `fmpz_mpoly_q_factored_struct elem.factored.data` and
  `fmpz_mpoly_ctx_struct * elem.factored.mctx`
  (`TCA_REPR_FACTORED`): a rational function with a factored
  denominator ([](fmpz_mpoly_q#factored)) in a tower without algebraic
  generators, with the option `GR_TOWER_OPT_FACTORED_DENOMINATORS`.
* `F`, `level`, `structure_version`, `reduced_version`,
  `shallow`: the tower (through `F->T`) and the bookkeeping of
  the lazy updates (internal).

The layout may change between versions of FLINT; the accessors
below are the stable interface. A rational or dense element may be
read while other threads read it; reading a flat element races with
the lock-holding thread, which may convert it to the dense form, so
that it should be read through the locked accessors.
:::
:::

::: macro
TCA_REPR_FLAT
TCA_REPR_RATIONAL
TCA_REPR_DENSE
TCA_REPR_FACTORED

The representations of `tca_struct`.
:::

::: function
int tca_repr(const tca_t x, gr_ctx_t ctx)

The current representation of `x` (one of the constants above). It
is a property of the storage, not of the value: the same number may
be flat in one element and dense in another, and an element may
change representation after an operation that involves it.
:::

::: function
int tca_get_fmpq_poly(fmpq_poly_t res, fmpz_poly_t modulus, const tca_t x, gr_ctx_t ctx)

Sets `res` to `x` as a polynomial in the first generator $a$ of
its tower, of degree less than the degree of $a$, and `modulus`
(unless `NULL`) to the minimal polynomial of $a$ (monic, with
integer coefficients), whatever the representation of `x`. A rational
number is a constant polynomial with modulus $x$. For example,
$(1 + \sqrt{2})^3$ gives $7 + 5x$ with modulus $x^2 - 2$.

The polynomial is canonical when the step of $a$ is proven: equal
elements give equal polynomials.

Returns `GR_DOMAIN` if `x` involves another generator or $a$ is not
algebraic, and `GR_UNABLE` if the modulus of $a$ is not monic
integral or `x` has an algebraic denominator.
:::

## The gr methods {#methods}

::: function
void tca_init(tca_t x, gr_ctx_t ctx)
void tca_clear(tca_t x, gr_ctx_t ctx)
void tca_swap(tca_t x, tca_t y, gr_ctx_t ctx)
void tca_set_shallow(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_randtest(tca_t res, flint_rand_t state, gr_ctx_t ctx)
int tca_write(gr_stream_t out, const tca_t x, gr_ctx_t ctx)
int tca_set_str(tca_t res, const char * s, gr_ctx_t ctx)
int tca_get_fexpr(fexpr_t res, const tca_t x, gr_ctx_t ctx)
int tca_zero(tca_t res, gr_ctx_t ctx)
int tca_one(tca_t res, gr_ctx_t ctx)
int tca_pi(tca_t res, gr_ctx_t ctx)
int tca_i(tca_t res, gr_ctx_t ctx)
int tca_gens(gr_vec_t vec, gr_ctx_t ctx)
int tca_set(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_set_si(tca_t res, slong c, gr_ctx_t ctx)
int tca_set_ui(tca_t res, ulong c, gr_ctx_t ctx)
int tca_set_fmpz(tca_t res, const fmpz_t c, gr_ctx_t ctx)
int tca_set_fmpq(tca_t res, const fmpq_t c, gr_ctx_t ctx)
int tca_set_other(tca_t res, gr_srcptr x, gr_ctx_t x_ctx, gr_ctx_t ctx)
int tca_get_si(slong * res, const tca_t x, gr_ctx_t ctx)
int tca_get_ui(ulong * res, const tca_t x, gr_ctx_t ctx)
int tca_get_fmpz(fmpz_t res, const tca_t x, gr_ctx_t ctx)
int tca_get_fmpq(fmpq_t res, const tca_t x, gr_ctx_t ctx)
truth_t tca_is_zero(const tca_t x, gr_ctx_t ctx)
truth_t tca_is_one(const tca_t x, gr_ctx_t ctx)
truth_t tca_equal(const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_neg(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_add(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_sub(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_mul(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_div(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_inv(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_add_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx)
int tca_add_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx)
int tca_add_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx)
int tca_add_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx)
int tca_sub_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx)
int tca_sub_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx)
int tca_sub_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx)
int tca_sub_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx)
int tca_mul_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx)
int tca_mul_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx)
int tca_mul_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx)
int tca_mul_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx)
int tca_div_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx)
int tca_div_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx)
int tca_div_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx)
int tca_div_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx)
int tca_pow(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_sqrt(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_abs(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_conj(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_exp(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_log(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_poly_mullow(tca_struct * res, const tca_struct * p1, slong len1, const tca_struct * p2, slong len2, slong n, gr_ctx_t ctx)
int tca_poly_roots(gr_vec_t roots, fmpz_vec_t mult, const gr_poly_t poly, int flags, gr_ctx_t ctx)
int tca_poly_factor(gr_poly_t c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t poly, int flags, gr_ctx_t ctx)
int tca_mat_mul(gr_mat_t C, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx)
int tca_mat_det(tca_t res, const gr_mat_t A, gr_ctx_t ctx)
int tca_mat_nonsingular_solve(gr_mat_t X, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx)

The methods of the `gr` interface of the `tca` fields. The generic
element functions of `gr.h` (`gr_add` and so on) dispatch to them, and
they may also be called directly; the semantics are those of the
generic functions.

- `tca_set_other` converts an element `x` of the context `x_ctx`.
- In the real and algebraic views (see `gr_ctx_init_tca_view`),
  operations whose result leaves the subfield return `GR_DOMAIN`.
- Operations on rational elements, and on dense elements of the same
  field (with rational scalars), take lock-free paths; the others hold
  the context's lock.
:::

## Elementary functions, parts and rounding {#elementary}

::: function
int tca_sin(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_cos(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_tan(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_sinh(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_cosh(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_tanh(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_asin(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_acos(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_atan(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_asinh(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_acosh(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_atanh(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_re(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_im(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_arg(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_sgn(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_csgn(tca_t res, const tca_t x, gr_ctx_t ctx)
truth_t tca_is_real(const tca_t x, gr_ctx_t ctx)
int tca_cmp(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_cmpabs(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_sgn_re(int * res, const tca_t x, gr_ctx_t ctx)
int tca_sgn_im(int * res, const tca_t x, gr_ctx_t ctx)
int tca_cmp_re(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_cmp_im(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_cmpabs_re(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_cmpabs_im(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_floor(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_ceil(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_trunc(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_nint(tca_t res, const tca_t x, gr_ctx_t ctx)

The elementary functions and real-number operations of the `tca`
field, as installed in its method table. All of these are exact:
enclosures decide when they separate, and the exact zero test decides
otherwise.

As for `qqbar_t`:

- the rounding functions act on the real part
  (`floor(2 + i sqrt(2)) = 2`). They do not test whether the argument
  is real and do not compute its real part as an element: one enclosure
  answers unless the real part is an integer (a half-integer for
  `nint`) or too close to one for the precision limit of the argument,
  and then the sign of the real part of a difference does;
- `csgn` is the sign of the real part, or of the imaginary part when
  the real part is zero;
- `cmpabs` compares $|x|$ and $|y|$, and `sgn_re`, `sgn_im`, `cmp_re`,
  `cmp_im`, `cmpabs_re`, `cmpabs_im` give the signs and the order of
  real and imaginary parts (`gr_sgn_re`, ..., `gr_cmpabs_im`). They
  compare enclosures of $x$ and $y$ first, each in its own tower, and
  compute a conjugate, a difference or $x \bar x - y \bar y$ only when
  the enclosures do not decide
  ([](algorithms/exact/tower-real-fields#cmp-parts)).

Failure statuses:

- the inverse functions return `GR_UNABLE` on their branch cuts (where
  the logarithmic formulas may differ from the principal branch);
- `cmp` returns `GR_DOMAIN` for elements known to be nonreal
  (`GR_UNABLE` when realness cannot be decided).
:::

## Special functions {#special}

::: function
int tca_gamma(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_rgamma(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_lgamma(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_beta(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx)
int tca_digamma(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_polygamma(tca_t res, const tca_t s, const tca_t x, gr_ctx_t ctx)
int tca_erf(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_erfc(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_erfi(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_lambertw(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_lambertw_fmpz(tca_t res, const tca_t x, const fmpz_t k, gr_ctx_t ctx)
int tca_zeta(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_hurwitz_zeta(tca_t res, const tca_t s, const tca_t a, gr_ctx_t ctx)
int tca_polylog(tca_t res, const tca_t s, const tca_t x, gr_ctx_t ctx)
int tca_lerch_phi(tca_t res, const tca_t z, const tca_t s, const tca_t a, gr_ctx_t ctx)
int tca_dirichlet_l(tca_t res, const dirichlet_group_t G, const dirichlet_char_t chi, const tca_t s, gr_ctx_t ctx)
int tca_dilog(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_elliptic_k(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_elliptic_e(tca_t res, const tca_t x, gr_ctx_t ctx)
int tca_euler(tca_t res, gr_ctx_t ctx)
int tca_catalan(tca_t res, gr_ctx_t ctx)
int tca_hypgeom_0f1(tca_t res, const tca_t b, const tca_t z, int flags, gr_ctx_t ctx)
int tca_hypgeom_1f1(tca_t res, const tca_t a, const tca_t b, const tca_t z, int flags, gr_ctx_t ctx)
int tca_hypgeom_2f1(tca_t res, const tca_t a, const tca_t b, const tca_t c, const tca_t z, int flags, gr_ctx_t ctx)
int tca_hypgeom_pfq(tca_t res, const gr_vec_t a, const gr_vec_t b, const tca_t z, int flags, gr_ctx_t ctx)
int tca_hypgeom_pfq_vec(tca_t res, const tca_struct * a, slong p, const tca_struct * b, slong q, const tca_t z, int flags, gr_ctx_t ctx)

The special functions of the `tca` field, as installed in its method
table, with canonical arguments
([](algorithms/exact/tower-special-functions)).
`gr_dirichlet_l` dispatches to `tca_dirichlet_l` for the `tca` fields.

Restrictions on the arguments:

- the order of `polygamma` must be an integer;
- `polylog` with a non-integer order is evaluated at the roots of
  unity (through the Lerch transcendent), and `lerch_phi` at $z = 1$,
  at the roots of unity, and at $a = 1$ with an integer $s$
  (`GR_UNABLE` otherwise).

The hypergeometric functions take the flag 1 for the regularized
functions (as `gr_hypgeom_pfq`); their normal form is described in
[](algorithms/exact/tower-hypergeometric).

Failure statuses:

- poles give `GR_DOMAIN`;
- in the real fields, a value which is not real gives `GR_DOMAIN`;
- in the algebraic fields, only algebraic values (such as $\Gamma(n)$
  and $\zeta(-n)$) are returned, and `GR_UNABLE` otherwise, since the
  transcendence of special function values is not known in general.

The printed forms (`gamma(...)`, `erf(...)`, `erfi(...)`,
`lambertw(x, k)`, `digamma(...)`, `polygamma(m, x)`, `polylog(s, x)`,
`zeta(...)`, `elliptic_k(...)`, `elliptic_e(...)`, `euler`, `catalan`)
are read back by the parser. Those of the hypergeometric functions, of
several arguments, are not.
:::

## Modular forms, theta and elliptic functions {#modular}

::: function
int tca_modular_lambda(tca_t res, const tca_t tau, gr_ctx_t ctx)
int tca_modular_j(tca_t res, const tca_t tau, gr_ctx_t ctx)
int tca_modular_delta(tca_t res, const tca_t tau, gr_ctx_t ctx)
int tca_dedekind_eta(tca_t res, const tca_t tau, gr_ctx_t ctx)
int tca_eisenstein_e(tca_t res, ulong k, const tca_t tau, gr_ctx_t ctx)
int tca_eisenstein_g(tca_t res, ulong k, const tca_t tau, gr_ctx_t ctx)
int tca_jacobi_theta(tca_t res1, tca_t res2, tca_t res3, tca_t res4, const tca_t z, const tca_t tau, gr_ctx_t ctx)
int tca_jacobi_theta_1(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx)
int tca_jacobi_theta_2(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx)
int tca_jacobi_theta_3(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx)
int tca_jacobi_theta_4(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx)
int tca_weierstrass_p(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx)
int tca_weierstrass_p_prime(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx)
int tca_weierstrass_sigma(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx)
int tca_elliptic_roots(tca_t e1, tca_t e2, tca_t e3, const tca_t tau, gr_ctx_t ctx)
int tca_elliptic_invariants(tca_t g2, tca_t g3, const tca_t tau, gr_ctx_t ctx)

The modular, theta and elliptic functions of the `tca` field, in the
normal form described in [](algorithms/exact/tower-modular):

- the modular lambda function, the $j$-invariant, the discriminant
  $\Delta = \eta^{24}$ and the Dedekind eta function;
- the Eisenstein series $E_k$ (normalized to constant term 1) and
  $G_k = 2\zeta(k) E_k$ for even $k \ge 2$ (`GR_DOMAIN` for other $k$,
  as for the complex numbers; `GR_UNABLE` for $k > 1000$);
- the Jacobi theta functions (with the conventions of
  `acb_modular_theta`, $q = e^{\pi i \tau}$);
- the Weierstrass functions $\wp$, $\wp'$, $\sigma$, the roots
  $e_1, e_2, e_3$ and the invariants $g_2, g_3$ of the lattice
  $\mathbb{Z} + \tau \mathbb{Z}$ (as `acb_elliptic_p`; $\wp$ at a
  lattice point gives `GR_DOMAIN`).

They are installed in the method table of the field (`gr_modular_j`
and so on).

Failure statuses:

- a point with $\operatorname{Im}(\tau) \le 0$ gives `GR_DOMAIN`;
- `GR_UNABLE` is returned when $\tau$ cannot be reduced exactly (for
  instance when the sign of $\operatorname{Im}(\tau)$ is undecided);
- in the algebraic fields, only algebraic values ($j$ and $\lambda$ at
  CM points) are returned.

`modular_lambda`, `modular_j`, `modular_delta` and `dedekind_eta` are
read back by the parser.
:::
