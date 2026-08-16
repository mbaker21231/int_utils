# int_utils

`int_utils` is a collection of Mata functions for interval arithmetic, interval matrix operations, interval set operations, and related numerical utilities.

Intervals are represented using ordinary Mata matrices rather than a specialized interval class. This makes the functions easy to incorporate into existing Mata programs and numerical routines.

## Installation

The package can be installed directly from GitHub from within Stata:

```stata
net install int_utils, from("https://raw.githubusercontent.com/mbaker21231/int_utils/main/")
```

To reinstall or update an existing installation:

```stata
net install int_utils, from("https://raw.githubusercontent.com/mbaker21231/int_utils/main/") replace
```

After installation, full documentation is available from Stata:

```stata
help int_utils
```

If necessary, Mata's library index can be refreshed with:

```stata
mata: mata mlib index
```

## Interval representation

`int_utils` represents intervals using adjacent pairs of columns in ordinary Mata matrices.

For example,

```mata
X = (1,3)
```

represents the interval

```text
[1,3]
```

and

```mata
X = (1,3,4,6)
```

represents the two intervals

```text
[1,3]  [4,6]
```

More generally, an `r`-by-`c` matrix of intervals is represented by an `r`-by-`2c` Mata matrix. Odd-numbered columns contain lower bounds and even-numbered columns contain the corresponding upper bounds.

For example,

```mata
X = (0,1,2,4) \
    (1,2,5,7)
```

represents the 2-by-2 interval matrix

```text
[ [0,1]  [2,4] ]
[ [1,2]  [5,7] ]
```

## Basic examples

Interval addition:

```mata
int_add((1,3),(4,6))
```

returns

```text
5   9
```

Interval multiplication:

```mata
int_mult((-1,2),(3,5))
```

returns

```text
-5   10
```

Powers of intervals:

```mata
int_pow((-2,3),2)
```

returns

```text
0   9
```

and

```mata
int_pow((-2,3),3)
```

returns

```text
-8   27
```

## Functions

### Basic interval arithmetic

- `int_add()` — interval addition
- `int_sub()` — interval subtraction
- `int_mult()` — interval multiplication
- `int_pow()` — raise intervals to a scalar power

### Interval matrix operations

- `int_matmult()` — interval matrix multiplication
- `int_transpose()` — transpose an interval matrix
- `int_rowmult()` — multiply intervals across rows
- `int_rowadd()` — add intervals across rows

### Row-form matrix operations

These functions are useful when entire interval matrices or vectors are stored in individual rows, allowing many calculations to be carried out in parallel.

- `int_rowmatmult()` — multiply square interval matrices stored as rows
- `int_rowmatvecmult()` — multiply row-form interval matrices by row-form interval vectors
- `int_rowtranspose()` — transpose square interval matrices stored as rows

### Interval set operations

- `int_int()` — interval intersection
- `int_rowint()` — intersections of corresponding row-form intervals
- `int_hun()` — interval hull
- `int_rowhun()` — hulls of corresponding row-form intervals
- `int_rowhull()` — hulls across rows
- `int_collect()` — combine overlapping intervals

For two intervals `[a,b]` and `[c,d]`, `int_hun()` returns their interval hull,

```text
[min(a,c), max(b,d)]
```

which is the smallest interval containing both original intervals.

### Other utilities

- `int_mid()` — interval midpoints returned in interval form
- `mid()` — interval midpoints returned as scalars
- `int_widths()` — interval widths
- `radius()` — interval radii
- `int_mince()` — subdivide an interval coordinate
- `int_mesh()` — construct an interval mesh on `[0,1]^n`
- `r_up()` — round upward
- `r_down()` — round downward

## Outward rounding

Many `int_utils` operations use outward rounding. Lower interval bounds are rounded downward and upper bounds are rounded upward.

This helps ensure that numerical rounding does not inadvertently shrink an interval and exclude values that should be contained in the computed result.

Functions supporting outward rounding generally accept an optional `digits` argument. The default is:

```text
1e-8
```

For example:

```mata
r_up(.1234567891234,1e-4)
```

returns

```text
.124
```

while

```mata
r_down(.1234567891234,1e-4)
```

returns

```text
.123
```

## Documentation

Complete syntax, descriptions, conformability requirements, and examples are available through Stata:

```stata
help int_utils
```

The help files included with the package are:

```text
int_utils.sthlp
mf_int_utils.sthlp
```

## Source code

The Mata source code is contained in:

```text
int_utils_mata.do
```

The source builds the compiled Mata library:

```text
lint_utils.mlib
```

The compiled library is included with the package so users do not need to rebuild it in order to use `int_utils`.

## Tests

Regression tests are contained in:

```text
tests/test_int_utils.do
```

The tests cover the basic arithmetic, matrix, row-form, set-operation, mesh, subdivision, and interval-power functions.

Developers working from a local clone of the repository can run the tests from the repository root with:

```stata
do tests/test_int_utils.do
```

## References

Jaulin, Luc, Michel Kieffer, Olivier Didrit, and Eric Walter. 2001.  
*Applied Interval Analysis*. Springer.

Moore, Ramon E., R. Baker Kearfott, and Michael J. Cloud. 2009.  
*Introduction to Interval Analysis*. SIAM.

## Author

Matthew Baker  
Hunter College and the Graduate Center, CUNY  
matthew.baker@hunter.cuny.edu