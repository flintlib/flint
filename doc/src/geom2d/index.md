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

## Constructions {#constructions}

::: function
int geom2d_circumcenter(gr_ptr res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx)

Sets `res` to the center of the circle through `a`, `b`, `c`, computed
using the arithmetic of `ctx`. Fails when the points are collinear.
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

## Delaunay triangulation and Voronoi diagram {#delaunay}

::: type
geom2d_delaunay_struct
geom2d_delaunay_t

A Delaunay triangulation of a finite set of points, stored as a half-edge
data structure, together with the corresponding Voronoi diagram. All
indices are of type `slong`. A
`geom2d_delaunay_t` is an array of one `geom2d_delaunay_struct`. Points
are designated by their indices in the input vector. Points equal to an
earlier point are ignored. The fields are:

- `num_points`: the length of the input vector;
- `num_edges`: the number of edges; edge $e$ consists of the half-edges
  $2e$ and $2e + 1$, so that the half-edge opposite to $h$ is `h ^ 1`;
- `num_triangles`: the number of triangles;
- `num_vertices`: the number of vertices of the Voronoi diagram;
- `origin[h]`: the point at which the half-edge $h$ starts;
- `next[h]`, `prev[h]`: the next and previous half-edges along the
  boundary of the face on the left of $h$;
- `triangle[h]`: the triangle on the left of $h$, or $-1$ when it is the
  outer face (the complement of the convex hull);
- `point_edge[p]`: a half-edge starting at the point $p$, or at the first
  occurrence of $p$ when $p$ is a duplicate; for a point on the boundary
  of the convex hull, a half-edge with the outer face on its right; $-1$
  when there are no edges;
- `triangle_edge[t]`: a half-edge on the boundary of the triangle $t$;
- `triangle_vertex[t]`: the Voronoi vertex dual to the triangle $t$,
  that is, the center of its circumcircle.

The boundaries of the triangles are oriented counterclockwise. The
boundary of the outer face is a single cycle that goes clockwise around
the convex hull, through all points of the input lying on its boundary.
When the points are collinear, there are no triangles, the edges join
consecutive points along the line, and the outer face goes along them and
back.

This is the doubly connected edge list of [@BCKO2008, §2.2], with the two
half-edges of each edge stored next to each other as in OpenMesh (CGAL's
`HalfedgeDS` follows the same model), and the cells returned by
`geom2d_voronoi_cell` use the conventions of the `regions` of SciPy's
`scipy.spatial.Voronoi`.

The Voronoi vertices correspond to the faces of the Delaunay subdivision,
in which the triangles with the same circumcircle are merged into a
convex polygon. They are numbered in the order of the first triangles
that map to them. The Voronoi ridges are dual to the Delaunay edges: the
ridge separating the cells of the two points of the edge formed by a
half-edge $h$ and its opposite half-edge goes from the vertex of the face
on the left of $h$ to that of the face on its right. When the face on the left of $h$
is the outer face, the ridge is a ray starting from the vertex on the
right, in the direction of $i\,(b - a)$ where $a$ and $b$ are the origin
and the end of $h$. It is a full line when both faces are the outer face.
When both vertices coincide (on edges inside a merged polygon), the
ridge reduces to a point.

The half-edges starting at a point $p$, obtained by applying
`geom2d_delaunay_rotate` repeatedly to `point_edge[p]`, go around $p$
counterclockwise. The faces on their left, hence their Voronoi vertices,
are the successive faces around $p$. For a point on the boundary of the
convex hull, the last of these faces is the outer face.
:::

::: function
void geom2d_delaunay_init(geom2d_delaunay_t D)
void geom2d_delaunay_clear(geom2d_delaunay_t D)

Initializes `D` to an empty triangulation, or frees the memory used by
`D`.
:::

::: function
int geom2d_delaunay(geom2d_delaunay_t D, const gr_vec_t pts, gr_ctx_t ctx)

Sets `D` to a Delaunay triangulation of the points `pts`, that is, a
triangulation of their convex hull with vertices the distinct points of
`pts` in which no point lies strictly inside the circumcircle of a
triangle. When four or more points lie on the same empty circle, the
choice of the triangulation of the polygon they form is unspecified.
The contents of `D` are unspecified in case of failure.
:::

::: function
slong geom2d_delaunay_dest(const geom2d_delaunay_t D, slong h)
slong geom2d_delaunay_rotate(const geom2d_delaunay_t D, slong h)

Returns the point at which the half-edge $h$ ends, or the next half-edge
counterclockwise around the origin of $h$.
:::

::: function
slong geom2d_delaunay_vertex(const geom2d_delaunay_t D, slong h)

Returns the Voronoi vertex dual to the face on the left of the half-edge
$h$, or $-1$ if it is the outer face.
:::

::: function
int geom2d_voronoi_vertices(gr_vec_t res, const geom2d_delaunay_t D, const gr_vec_t pts, gr_ctx_t ctx)

Sets `res` to the coordinates of the Voronoi vertices of `D`, a
triangulation of the points `pts`: entry $v$ of `res` is the center of
the circumcircle of the triangles $t$ with `triangle_vertex[t]` equal to
$v$, computed using `geom2d_circumcenter`.
:::

::: function
void geom2d_voronoi_cell(fmpz_vec_t res, const geom2d_delaunay_t D, slong p)

Sets `res` to the Voronoi vertices on the boundary of the cell of the
point $p$ in counterclockwise order, with an entry $-1$ for each passage
through infinity. For a point on the boundary of the convex hull of a set
of non-collinear points, there is a single entry $-1$, at the end of the
list. The first entry is then the end of the ray dual to `point_edge[p]`,
and the last vertex before $-1$ is the end of another ray. The cell of a
point that is not on the boundary of the convex hull is bounded, and has
no entry $-1$. When the points are collinear, the cell is a half-plane
(single entry $-1$) or a strip (two entries $-1$), except when there is
only one distinct point, in which case the cell is the whole plane and
`res` is empty.
:::

The Voronoi diagram of the corners of a square and of a point inside it.
The ridges between consecutive corners are rays, and the cell of the
inner point is bounded.

```c example name=geom2d_voronoi
#include <flint/fmpz_vec.h>
#include <flint/gr_vec.h>
#include <flint/geom2d.h>

int main(void)
{
    gr_ctx_t ctx;
    gr_vec_t pts, vert;
    geom2d_delaunay_t D;
    fmpz_vec_t cell;
    slong i, e;
    int status = GR_SUCCESS;

    gr_ctx_init_complex_acb(ctx, 53);
    gr_vec_init(pts, 0, ctx);
    gr_vec_init(vert, 0, ctx);
    fmpz_vec_init(cell, 0);
    geom2d_delaunay_init(D);

    status |= gr_vec_set_str(pts, "[0, 4, 4+4*I, 4*I, 1+I]", 1, ctx);
    status |= geom2d_delaunay(D, pts, ctx);
    status |= geom2d_voronoi_vertices(vert, D, pts, ctx);

    flint_printf("vertices: %{gr*}\n", vert->entries, vert->length, ctx);

    for (e = 0; e < D->num_edges; e++)
        flint_printf("ridge between points %wd and %wd: vertices %wd and %wd\n",
                     D->origin[2 * e], D->origin[2 * e + 1],
                     geom2d_delaunay_vertex(D, 2 * e), geom2d_delaunay_vertex(D, 2 * e + 1));

    for (i = 0; i < pts->length; i++)
    {
        geom2d_voronoi_cell(cell, D, i);
        flint_printf("cell of point %wd: %{fmpz*}\n", i, cell->entries, cell->length);
    }

    geom2d_delaunay_clear(D);
    fmpz_vec_clear(cell);
    gr_vec_clear(pts, ctx);
    gr_vec_clear(vert, ctx);
    gr_ctx_clear(ctx);
    return status;
}
```
```output
vertices: [(-1.000000000000000 + 2.000000000000000*I), (3.000000000000000 + 2.000000000000000*I), (2.000000000000000 - 1.000000000000000*I), (2.000000000000000 + 3.000000000000000*I)]
ridge between points 0 and 3: vertices -1 and 0
ridge between points 3 and 4: vertices 3 and 0
ridge between points 0 and 4: vertices 0 and 2
ridge between points 4 and 2: vertices 3 and 1
ridge between points 4 and 1: vertices 1 and 2
ridge between points 0 and 1: vertices 2 and -1
ridge between points 3 and 2: vertices -1 and 3
ridge between points 1 and 2: vertices 1 and -1
cell of point 0: [2, 0, -1]
cell of point 1: [1, 2, -1]
cell of point 2: [3, 1, -1]
cell of point 3: [0, 3, -1]
cell of point 4: [0, 2, 1, 3]
```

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

::: function
int geom2d_sort_lex(slong * idx, const gr_vec_t pts, gr_ctx_t ctx)

Sets `idx`, which must have room for the length of `pts`, to the indices
of the points of `pts` sorted in increasing order for `geom2d_cmp_lex`.
Equal points appear in increasing order of their indices.
:::
