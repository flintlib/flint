---
title: geom2d.h
header: geom2d.h
description: Two-dimensional computational geometry predicates, with points represented as complex numbers in a generic ring.
category: Generic rings
order: 11
---

Points in the plane are represented as elements of a generic ring `ctx`
playing the role of $\mathbb{C}$: the point $(x, y)$ is $x + iy$.
Supported types include exact types (`fmpzi`, `qqbar`, `ca`), complex
balls (`acb`), and complex floating-point numbers (`acf`), interpreted as
exact dyadic numbers.

## Predicates {#predicates}

The predicates write a sign $-1$, $0$ or $+1$ to `res` and return a
status code ([`gr`](gr#status)). They may return `GR_UNABLE` when the
sign cannot be decided, for example over balls. The underscore versions
use the arithmetic of `ctx` and may return incorrect results over
floating-point types. The versions without underscore are correct for all
supported types, and only use exact arithmetic when necessary.

::: function
int _geom2d_orient(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx)
int geom2d_orient(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx)

Sets `res` to the orientation of $(a, b, c)$: $+1$ if counterclockwise,
$-1$ if clockwise, $0$ if collinear, that is, the sign of
$\operatorname{Im}\bigl(\overline{(b - a)}\,(c - a)\bigr)$.
:::

::: function
int geom2d_in_triangle(int * res, gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx)

Sets `res` to $+1$ if `p` is strictly inside the triangle $(a, b, c)$,
$0$ if it is on its boundary, $-1$ if it is outside, whatever the
orientation of the triangle. A degenerate triangle is the segment it
spans and has no interior.
:::

::: function
int _geom2d_in_circle(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_srcptr d, gr_ctx_t ctx)
int geom2d_in_circle(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_srcptr d, gr_ctx_t ctx)

Sets `res` to the sign of the incircle determinant: when $(a, b, c)$ is
counterclockwise, $+1$ if `d` is inside the circle through `a`, `b`,
`c`, $-1$ if outside, $0$ if on it; the signs are reversed when
$(a, b, c)$ is clockwise.
:::

::: function
int _geom2d_on_segment(int * res, gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)
int geom2d_on_segment(int * res, gr_srcptr p, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)

Sets `res` to $+1$ if `p` is strictly inside the segment $[a, b]$, $0$
if it is one of the endpoints, $-1$ otherwise.
:::

::: function
int _geom2d_cmp_lex(int * res, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)
int geom2d_cmp_lex(int * res, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)

Sets `res` to $-1$, $0$ or $+1$ according as `a` is less than, equal to,
or greater than `b` in the lexicographic order on
$(\operatorname{Re} z, \operatorname{Im} z)$.
:::

## Convex hull {#convex-hull}

::: function
int geom2d_convex_hull(fmpz_vec_t hull, const gr_vec_t pts, gr_ctx_t ctx)

Sets `hull` to the indices in `pts` of the vertices of the convex hull of
the points `pts`, in counterclockwise order, starting with the least
point for `geom2d_cmp_lex`. Points on the edges are not vertices. A
vertex that occurs several times in `pts` is given by the index of its
first occurrence. When the points are collinear, the hull has two
vertices, or one if all points are equal.
:::

## Homotopy {#homotopy}

A path is a vector of points, the vertices of a polygonal line. The
functions of this section work in the plane minus the points of the vector
`pts`. They return `GR_DOMAIN` when a path meets one of these
points.

::: function
int geom2d_path_is_null_homotopic(int * res, const gr_vec_t path, const gr_vec_t pts, gr_ctx_t ctx)

Sets `res` to $1$ if the closed polygonal path through the vertices of
`path` and back to the first one is homotopic to zero, and to $0$
otherwise.
:::

::: function
int geom2d_path_homotopic(int * res, const gr_vec_t path1, const gr_vec_t path2, const gr_vec_t pts, gr_ctx_t ctx)

Sets `res` to $1$ if the paths `path1` and `path2` are homotopic with
fixed endpoints, and to $0$ otherwise. More precisely, `res` is set to
$1$ if the closed path formed by `path1` followed by `path2` in reverse
order is homotopic to zero. When the endpoints of the paths differ, this
amounts to joining them by line segments.
:::

## Random generation {#random}

::: function
int geom2d_randtest(gr_ptr res, slong n, flint_rand_t state, gr_ctx_t ctx)

Sets the `n` points of the vector `res` to random values, for testing.
Collinear, concyclic, and coincident points are generated with significant
probability, including, for larger `n`, several groups of collinear or
concyclic points that may share points. Over complex balls, the points are
exact half of the time.
:::

## Helper functions {#helpers}

::: function
int geom2d_predicate_via_acb(int * res, geom2d_pred_func pred, gr_srcptr * pts, slong npts, slong deg, gr_ctx_t ctx)

Evaluates `pred` on the `npts` points `pts` (at most `GEOM2D_MAX_PTS`)
in the same way as the predicates without underscore. The predicate must
only compare polynomials of degree at most `deg` in the coordinates of the
points, computed without division.
:::
