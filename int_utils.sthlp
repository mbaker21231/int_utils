{smcl}
{* 15aug2026}{...}
{cmd:help int_utils}
{hline}

{title:Title}

{p 4 4 2}
{bf:int_utils -- Tools for interval analysis and computation in Mata}


{title:Contents}

{col 5}{bf:Help entry}{col 41}{bf:Purpose}
{col 5}{hline}

{col 5}   {c TLC}{hline 27}{c TRC}
{col 5}{hline 3}{c RT}{it: Basic arithmetic functions}{c LT}{hline}
{col 5}   {c BLC}{hline 27}{c BRC}

{col 5}{bf:{help int_utils##int_add:int_add()}}{col 41}Add intervals
{col 5}{bf:{help int_utils##int_sub:int_sub()}}{col 41}Subtract intervals
{col 5}{bf:{help int_utils##int_mult:int_mult()}}{col 41}Multiply intervals element by element
{col 5}{bf:{help int_utils##int_pow:int_pow()}}{col 41}Raise intervals to a scalar power

{col 5}   {c TLC}{hline 30}{c TRC}
{col 5}{hline 3}{c RT}{it: Expanded arithmetic functions}{c LT}{hline}
{col 5}   {c BLC}{hline 30}{c BRC}

{col 5}{bf:{help int_utils##int_matmult:int_matmult()}}{col 41}Multiply interval matrices
{col 5}{bf:{help int_utils##int_rowmult:int_rowmult()}}{col 41}Multiply intervals across rows
{col 5}{bf:{help int_utils##int_rowadd:int_rowadd()}}{col 41}Add intervals across rows
{col 5}{bf:{help int_utils##int_transpose:int_transpose()}}{col 41}Transpose an interval matrix

{col 5}   {c TLC}{hline 46}{c TRC}
{col 5}{hline 3}{c RT}{it: Row-form matrix functions}{c LT}{hline}
{col 5}   {c BLC}{hline 46}{c BRC}

{col 5}{bf:{help int_utils##int_rowmatmult:int_rowmatmult()}}{col 41}Multiply square interval matrices stored as rows
{col 5}{bf:{help int_utils##int_rowmatvecmult:int_rowmatvecmult()}}{col 41}Multiply row-form interval matrices by row-form vectors
{col 5}{bf:{help int_utils##int_rowtranspose:int_rowtranspose()}}{col 41}Transpose square interval matrices stored as rows

{col 5}   {c TLC}{hline 24}{c TRC}
{col 5}{hline 3}{c RT}{it: Interval set operations}{c LT}{hline}
{col 5}   {c BLC}{hline 24}{c BRC}

{col 5}{bf:{help int_utils##int_int:int_int()}}{col 41}Intersect intervals
{col 5}{bf:{help int_utils##int_rowint:int_rowint()}}{col 41}Intersect corresponding row-form intervals
{col 5}{bf:{help int_utils##int_hun:int_hun()}}{col 41}Compute interval hulls
{col 5}{bf:{help int_utils##int_rowhun:int_rowhun()}}{col 41}Compute corresponding row-form interval hulls
{col 5}{bf:{help int_utils##int_rowhull:int_rowhull()}}{col 41}Compute hulls down rows
{col 5}{bf:{help int_utils##int_collect:int_collect()}}{col 41}Collect overlapping intervals

{col 5}   {c TLC}{hline 27}{c TRC}
{col 5}{hline 3}{c RT}{it: Various interval utilities}{c LT}{hline}
{col 5}   {c BLC}{hline 27}{c BRC}

{col 5}{bf:{help int_utils##int_mid:int_mid()}}{col 41}Interval midpoints returned in interval form
{col 5}{bf:{help int_utils##mid:mid()}}{col 41}Interval midpoints returned as scalars
{col 5}{bf:{help int_utils##int_mince:int_mince()}}{col 41}Subdivide one interval coordinate
{col 5}{bf:{help int_utils##int_mesh:int_mesh()}}{col 41}Create an interval mesh on [0,1]^n
{col 5}{bf:{help int_utils##int_widths:int_widths()}}{col 41}Compute interval widths
{col 5}{bf:{help int_utils##radius:radius()}}{col 41}Compute interval radii
{col 5}{bf:{help int_utils##r_up:r_up()}}{col 41}Round upward
{col 5}{bf:{help int_utils##r_down:r_down()}}{col 41}Round downward


{title:Description}

{pstd}
{cmd:int_utils} provides Mata functions for interval arithmetic and related set computations. Intervals are represented using ordinary real matrices rather than a separate interval class. Adjacent pairs of columns represent interval bounds: columns 1 and 2 contain the lower and upper bounds of the first interval, columns 3 and 4 contain the lower and upper bounds of the second interval, and so on.

{pstd}
For example, the Mata row vector

{com}. mata: X=(1,3,4,6)

{pstd}
represents the two intervals [1,3] and [4,6]. An N-by-2 matrix represents an N-vector of intervals, while an r-by-(2c) matrix represents an r-by-c matrix of intervals.

{pstd}
The basic arithmetic functions implement standard interval arithmetic. With a slight abuse of notation,

{col 5}Interval addition:{col 41}[1,3]+[4,6]=[5,9]
{col 5}Interval subtraction:{col 41}[1,3]-[4,6]=[-5,-1]
{col 5}Interval multiplication:{col 41}[1,3]*[4,6]=[4,18]

{pstd}
Many functions use outward rounding. Lower bounds are rounded downward and upper bounds upward so that numerical rounding does not inadvertently shrink a computed interval. The optional argument {it:digits}, where available, is the rounding-control parameter passed to {help int_utils##r_down:r_down()} and {help int_utils##r_up:r_up()}. Its default value is {it:1e-8}.

{pstd}
Unless stated otherwise, these functions do not validate that every lower bound is less than or equal to its corresponding upper bound. They also generally do not validate dimensions beyond what Mata requires during execution. Users should therefore supply correctly formed interval matrices.

{pstd}
The package follows the interval-analysis conventions discussed in Jaulin et al. (2001) and Moore, Kearfott, and Cloud (2009).


{title:Detailed descriptions of operations}


{marker int_add}
{hline}
{bf:int_add() -- Addition of intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_add(}{it:real matrix X, real matrix Y} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_add()} adds two conformable interval matrices. Each adjacent pair of columns is an interval. If X contains [a,b] and Y contains [c,d] in corresponding positions, the returned interval is [a+c,b+d], with outward rounding.

{pstd}
X and Y must have the same dimensions and an even number of columns.

{title:Example}

{com}. mata: X=(-1,1) \ (2,4)
{com}. mata: Y=(2,3)  \ (4,5)
{com}. mata: int_add(X,Y)
{res}       1   4
{res}       6   9
{txt}


{marker int_sub}
{hline}
{bf:int_sub() -- Subtraction of intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_sub(}{it:real matrix X, real matrix Y} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_sub()} subtracts Y from X for conformable interval matrices. If X contains [a,b] and Y contains [c,d] in corresponding positions, the returned interval is [a-d,b-c], with outward rounding.

{pstd}
X and Y must have the same dimensions and an even number of columns.

{title:Example}

{com}. mata: X=(-1,1) \ (2,4)
{com}. mata: Y=(2,3)  \ (4,5)
{com}. mata: int_sub(X,Y)
{res}      -4  -1
{res}      -3   0
{txt}


{marker int_mult}
{hline}
{bf:int_mult() -- Element-by-element multiplication of intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_mult(}{it:real matrix X, real matrix Y} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_mult()} computes row-by-row products of two interval vectors. X and Y must each have two columns. For each row, the function evaluates the four endpoint products and returns the smallest and largest values, with outward rounding.

{pstd}
Thus, if X contains [a,b] and Y contains [c,d], the result is

{p 8 8 2}
[min(ac,ad,bc,bd), max(ac,ad,bc,bd)].

{title:Example}

{com}. mata: X=(-1,1) \ (2,4)
{com}. mata: Y=(2,3)  \ (4,5)
{com}. mata: int_mult(X,Y)
{res}      -3   3
{res}       8  20
{txt}


{marker int_pow}
{hline}
{bf:int_pow() -- Raise intervals to a scalar power}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_pow(}{it:real matrix X, real scalar power} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_pow()} raises each row interval in X to the scalar power {it:power}. X must have two columns. The function returns a two-column matrix of interval bounds and applies outward rounding.

{pstd}
For a positive odd integer power, the power function is increasing on the real line, so the two endpoints are transformed directly. For example, [-2,3]^3=[-8,27].

{pstd}
For a positive even integer power, the result depends on the signs of the endpoints. If the interval is entirely nonnegative or entirely nonpositive, the appropriate endpoint powers determine the bounds. If the interval contains zero, the lower bound is zero and the upper bound is the larger endpoint power. For example, [-3,2]^2=[0,9].

{pstd}
By the package convention, a power of zero returns [1,1] for every nonmissing input interval.

{pstd}
For a positive noninteger power, the interval must be nonnegative. If its lower bound is negative, {cmd:int_pow()} returns missing values for that row.

{pstd}
For a negative power, the current implementation requires the interval to be strictly positive. If the lower bound is zero or negative, {cmd:int_pow()} returns missing values for that row. On a strictly positive interval, a negative power reverses the endpoint order; for example, [2,4]^(-1)=[0.25,0.5].

{pstd}
If either input endpoint is missing, the returned interval is missing.

{title:Examples}

{com}. mata: int_pow((1,2),2)
{res}       1   4
{txt}

{com}. mata: int_pow((-2,-1),3)
{res}      -8  -1
{txt}

{com}. mata: int_pow((-2,3),2)
{res}       0   9
{txt}

{com}. mata: int_pow((1,4),.5)
{res}       1   2
{txt}


{marker int_matmult}
{hline}
{bf:int_matmult() -- Multiplication of interval matrices}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_matmult(}{it:real matrix X, real matrix Y} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_matmult()} performs standard matrix multiplication using interval addition and interval multiplication. An r-by-c matrix of intervals is stored as an r-by-(2c) real matrix. Thus, if X represents an r-by-c interval matrix and Y represents a c-by-d interval matrix, X has r rows and 2c columns, Y has c rows and 2d columns, and the result has r rows and 2d columns.

{title:Example}

{com}. mata: A=(0,1,2,4) \ (1,2,5,7)
{com}. mata: B=(-1,1,4,6) \ (3,4,7,8)
{com}. mata: int_matmult(A,B)
{res}       5  17  14  38
{res}      13  30  39  68
{txt}


{marker int_rowmult}
{hline}
{bf:int_rowmult() -- Products across row-form intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_rowmult(}{it:real matrix X} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_rowmult()} treats each adjacent pair of columns in X as an interval and multiplies all intervals across each row. If X has r rows and 2c columns, the result has r rows and two columns.

{title:Example}

{com}. mata: X=(-1,1,2,4) \ (2,3,4,5)
{com}. mata: int_rowmult(X)
{res}      -4   4
{res}       8  15
{txt}


{marker int_rowadd}
{hline}
{bf:int_rowadd() -- Sums across row-form intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_rowadd(}{it:real matrix X} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_rowadd()} treats each adjacent pair of columns in X as an interval and adds all intervals across each row. If X has r rows and 2c columns, the result has r rows and two columns.

{title:Example}

{com}. mata: X=(-1,1,2,4) \ (2,3,4,5)
{com}. mata: int_rowadd(X)
{res}       1   5
{res}       6   8
{txt}


{marker int_transpose}
{hline}
{bf:int_transpose() -- Transpose an interval matrix}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_transpose(}{it:real matrix X}{cmd:)}

{title:Description}

{pstd}
{cmd:int_transpose()} transposes an interval matrix while preserving each lower/upper pair. If X represents an r-by-c interval matrix and is therefore stored as r-by-(2c), the result represents a c-by-r interval matrix and is stored as c-by-(2r).

{title:Example}

{com}. mata: A=(0,1,2,4) \ (1,2,5,7)
{com}. mata: int_transpose(A)
{res}       0   1   1   2
{res}       2   4   5   7
{txt}


{marker int_rowmatmult}
{hline}
{bf:int_rowmatmult() -- Multiply square interval matrices stored as rows}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_rowmatmult(}{it:real matrix A, real matrix B} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_rowmatmult()} performs interval matrix multiplication in parallel when each square interval matrix has been flattened into a single row. For an r-by-r interval matrix, one row contains 2r^2 real entries. Corresponding rows of A and B are multiplied.

{pstd}
A and B should have the same number of rows and should each represent square interval matrices of the same dimension. The function does not explicitly validate that the number of columns corresponds to a square matrix.

{title:Example}

{com}. mata: A=(0,1,2,4) \ (1,2,5,7)
{com}. mata: B=(-1,1,4,6) \ (3,4,7,8)
{com}. mata: Ar=rowshape(A,1)
{com}. mata: Br=rowshape(B,1)
{com}. mata: int_rowmatmult(Ar,Br)
{res}       5  17  14  38  13  30  39  68
{txt}


{marker int_rowmatvecmult}
{hline}
{bf:int_rowmatvecmult() -- Multiply row-form square interval matrices by row-form interval vectors}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_rowmatvecmult(}{it:real matrix A, real matrix B} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_rowmatvecmult()} multiplies square interval matrices by interval column vectors in parallel. Each row of A contains one flattened r-by-r interval matrix, so A has 2r^2 columns. Each corresponding row of B contains one interval vector of length r, so B has 2r columns. The returned matrix has 2r columns.

{pstd}
A and B should have the same number of rows. The represented matrices should be square and conformable with the represented vectors.

{title:Example}

{com}. mata: A=(0,1,2,4) \ (1,2,5,7)
{com}. mata: b=(-1,1) \ (4,6)
{com}. mata: Ar=rowshape(A,1)
{com}. mata: br=rowshape(b,1)
{com}. mata: int_rowmatvecmult(Ar,br)
{res}       7  25  18  44
{txt}


{marker int_rowtranspose}
{hline}
{bf:int_rowtranspose() -- Transpose square interval matrices stored as rows}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_rowtranspose(}{it:real matrix A}{cmd:)}

{title:Description}

{pstd}
{cmd:int_rowtranspose()} transposes square interval matrices that have been flattened into row form. Each row of A contains 2r^2 real entries representing an r-by-r interval matrix. The result has the same dimensions as A, with interval entries reordered to represent the transpose.

{pstd}
The function does not explicitly check that the number of columns corresponds to a square interval matrix.

{title:Example}

{com}. mata: A=(0,1,2,4) \ (1,2,5,7)
{com}. mata: Ar=rowshape(A,1)
{com}. mata: int_rowtranspose(Ar)
{res}       0   1   1   2   2   4   5   7
{txt}


{marker int_int}
{hline}
{bf:int_int() -- Intersection of intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_int(}{it:real matrix X, real matrix Y}{cmd:)}

{title:Description}

{pstd}
{cmd:int_int()} computes row-by-row intersections of two interval vectors. X and Y must each have two columns. If X contains [a,b] and Y contains [c,d], the intersection is [max(a,c),min(b,d)] when max(a,c)<=min(b,d). If the two intervals do not intersect, both returned bounds are missing.

{pstd}
Intervals that meet at a single endpoint are treated as intersecting and return a degenerate interval at that point.

{title:Example}

{com}. mata: X=(-1,1) \ (2,4)
{com}. mata: Y=(0,3)  \ (5,6)
{com}. mata: int_int(X,Y)
{res}       0   1
{res}       .   .
{txt}


{marker int_rowint}
{hline}
{bf:int_rowint() -- Intersection of corresponding row-form intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_rowint(}{it:real matrix X, real matrix Y}{cmd:)}

{title:Description}

{pstd}
{cmd:int_rowint()} applies {help int_utils##int_int:int_int()} to each adjacent pair of columns of conformable row-form interval matrices X and Y. The output has the same dimensions as the inputs. A pair of missing values marks a pair of intervals that do not intersect.

{title:Example}

{com}. mata: X=(-1,1,0,3) \ (2,4,5,6)
{com}. mata: Y=(0,1,2,3)  \ (1,2,3,4)
{com}. mata: int_rowint(X,Y)
{res}       0   1   2   3
{res}       2   2   .   .
{txt}


{marker int_hun}
{hline}
{bf:int_hun() -- Interval hull}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_hun(}{it:real matrix X, real matrix Y} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_hun()} computes the interval hull of two interval vectors. X and Y must each have two columns. For intervals [a,b] and [c,d], the hull is

{p 8 8 2}
[min(a,c), max(b,d)].

{pstd}
The interval hull is the smallest interval containing both original intervals. Equivalently, in one dimension it is the convex hull of their union. The intervals do not need to intersect. For example, the hull of [1,2] and [4,5] is [1,5].

{pstd}
Lower bounds are rounded downward and upper bounds upward according to {it:digits}.

{title:Example}

{com}. mata: X=(-1,1) \ (2,4)
{com}. mata: Y=(0,3)  \ (5,6)
{com}. mata: int_hun(X,Y)
{res}      -1   3
{res}       2   6
{txt}


{marker int_rowhun}
{hline}
{bf:int_rowhun() -- Hulls of corresponding row-form intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_rowhun(}{it:real matrix X, real matrix Y} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_rowhun()} applies {help int_utils##int_hun:int_hun()} to each adjacent pair of columns of conformable row-form interval matrices X and Y. If X and Y each have r rows and 2c columns, the result also has r rows and 2c columns.

{pstd}
This function computes a hull separately for each corresponding interval pair; it does not collapse all intervals in a row into one interval.

{title:Example}

{com}. mata: X=(0,1,4,5)
{com}. mata: Y=(-1,.5,3,6)
{com}. mata: int_rowhun(X,Y)
{res}      -1   1   3   6
{txt}


{marker int_rowhull}
{hline}
{bf:int_rowhull() -- Hulls down the rows of a row-form interval matrix}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_rowhull(}{it:real matrix X}{cmd:)}

{title:Description}

{pstd}
The documented one-argument form of {cmd:int_rowhull()} computes, for each adjacent pair of columns, the interval hull across all rows of X. If X has r rows and 2c columns, the result is a 1-by-(2c) row vector.

{pstd}
For each interval coordinate, the returned lower bound is the minimum lower bound across rows and the returned upper bound is the maximum upper bound across rows.

{title:Example}

{com}. mata: X=(-1,1,0,3) \ (2,4,5,6)
{com}. mata: int_rowhull(X)
{res}      -1   4   0   6
{txt}


{marker int_collect}
{hline}
{bf:int_collect() -- Collect overlapping intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_collect(}{it:real matrix X}{cmd:)}

{title:Description}

{pstd}
{cmd:int_collect()} combines overlapping rows by replacing them with their rowwise interval hulls. For ordinary one-dimensional intervals, where X has two columns, the function reduces a collection of overlapping intervals to a collection of disjoint intervals whose union covers the same set.

{pstd}
For row-form data with more than two columns, each row contains multiple interval coordinates. The function uses {help int_utils##int_rowint:int_rowint()} to identify overlap and {help int_utils##int_rowhull:int_rowhull()} to combine selected rows.

{pstd}
The order of returned rows need not match the order of the input rows.

{title:Example}

{com}. mata: X=(0,2) \ (1,3) \ (5,6)
{com}. mata: int_collect(X)
{res}       0   3
{res}       5   6
{txt}


{marker int_mid}
{hline}
{bf:int_mid() -- Midpoints returned in interval form}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_mid(}{it:real matrix X} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_mid()} computes the midpoint of each interval represented by adjacent columns of X and returns each midpoint in interval form. If the exact midpoint lies on the rounding grid, the returned pair is degenerate, such as [5,5]. Otherwise outward rounding can return the narrowest interval, at the requested rounding control, that brackets the midpoint.

{pstd}
If X has r rows and 2c columns, the result also has r rows and 2c columns.

{title:Example}

{com}. mata: X=(0,2,4,6) \ (2,4,6,10)
{com}. mata: int_mid(X)
{res}       1   1   5   5
{res}       3   3   8   8
{txt}


{marker mid}
{hline}
{bf:mid() -- Midpoints of intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:mid(}{it:real matrix X}{cmd:)}

{title:Description}

{pstd}
{cmd:mid()} computes ordinary scalar midpoints. Each adjacent pair of columns in X is interpreted as an interval [a,b], and the returned value is (a+b)/2. If X has r rows and 2c columns, the result has r rows and c columns.

{title:Example}

{com}. mata: X=(0,2,4,6) \ (2,4,6,10)
{com}. mata: mid(X)
{res}       1   5
{res}       3   8
{txt}


{marker int_mince}
{hline}
{bf:int_mince() -- Subdivide one interval coordinate}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_mince(}{it:real matrix X, real scalar j, real scalar n} [{cmd:,} {it:real scalar digits}]{cmd:)}

{title:Description}

{pstd}
{cmd:int_mince()} divides the jth interval coordinate of every row of X into n equal subintervals. The jth interval occupies columns 2j-1 and 2j. All other interval coordinates are repeated unchanged.

{pstd}
If X has r rows, the result has r*n rows. Lower and upper bounds of the newly created subintervals are outward-rounded according to {it:digits}.

{pstd}
The function assumes that j identifies an existing interval pair and that n is a positive integer; these conditions are not explicitly checked.

{title:Example}

{com}. mata: X=(0,1,1,2)
{com}. mata: int_mince(X,2,4)
{res}       0   1   1      1.25
{res}       0   1   1.25   1.50
{res}       0   1   1.50   1.75
{res}       0   1   1.75   2
{txt}


{marker int_mesh}
{hline}
{bf:int_mesh() -- Create an interval mesh on [0,1]^n}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_mesh(}{it:real scalar n, real scalar t}{cmd:)}

{title:Description}

{pstd}
{cmd:int_mesh()} partitions the n-dimensional unit cube [0,1]^n into axis-aligned interval boxes. Each dimension is divided into t equal subintervals, so the result contains t^n rows and 2n columns.

{pstd}
Each row is one box. Columns 1 and 2 give the lower and upper bounds for the first coordinate, columns 3 and 4 for the second coordinate, and so on.

{pstd}
The number of rows grows rapidly with n and t. The function assumes positive integer values for n and t and does not explicitly validate them.

{title:Example}

{com}. mata: int_mesh(2,2)
{res}       0   .5   0   .5
{res}      .5    1   0   .5
{res}       0   .5  .5    1
{res}      .5    1  .5    1
{txt}


{marker int_widths}
{hline}
{bf:int_widths() -- Widths of intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:int_widths(}{it:real matrix X}{cmd:)}

{title:Description}

{pstd}
{cmd:int_widths()} computes upper bound minus lower bound for every interval represented by adjacent columns of X. If X has r rows and 2c columns, the result has r rows and c columns.

{title:Example}

{com}. mata: X=(0,2,4,6) \ (2,4,6,10)
{com}. mata: int_widths(X)
{res}       2   2
{res}       2   4
{txt}


{marker radius}
{hline}
{bf:radius() -- Radii of intervals}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:radius(}{it:real matrix X}{cmd:)}

{title:Description}

{pstd}
{cmd:radius()} computes one-half of the width of every interval represented by adjacent columns of X. If X has r rows and 2c columns, the result has r rows and c columns.

{title:Example}

{com}. mata: X=(0,2,4,6) \ (2,4,6,10)
{com}. mata: radius(X)
{res}       1   1
{res}       1   2
{txt}


{marker r_up}
{hline}
{bf:r_up() -- Round upward}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:r_up(}{it:real matrix X, real scalar digits}{cmd:)}

{title:Description}

{pstd}
{cmd:r_up()} rounds each element of X upward using the package's rounding-control parameter {it:digits}. Internally, the function applies an upward ceiling on the grid implied by {it:digits}. It is used to construct conservative upper interval bounds.

{title:Example}

{com}. mata: r_up(.1234567891234,1e-4)
{res}       .124
{txt}

{pstd}
X may be any real matrix.


{marker r_down}
{hline}
{bf:r_down() -- Round downward}

{title:Syntax}

{p 8 18 2}
{it:real matrix} {cmd:r_down(}{it:real matrix X, real scalar digits}{cmd:)}

{title:Description}

{pstd}
{cmd:r_down()} rounds each element of X downward using the package's rounding-control parameter {it:digits}. Internally, the function applies a downward floor on the grid implied by {it:digits}. It is used to construct conservative lower interval bounds.

{title:Example}

{com}. mata: r_down(.1234567891234,1e-4)
{res}       .123
{txt}

{pstd}
X may be any real matrix.


{title:Author}

{p 4 4 2}
Matthew Baker, Hunter College and the Graduate Center, CUNY
{p_end}

{p 4 4 2}
mjbaker@hunter.cuny.edu
{p_end}


{title:References}

{p 4 4 2}
Jaulin, Luc, Michel Kieffer, Olivier Didrit, and Eric Walter. 2001. {it:Applied Interval Analysis}. London: Springer.
{p_end}

{p 4 4 2}
Moore, Ramon E., R. Baker Kearfott, and Michael J. Cloud. 2009. {it:Introduction to Interval Analysis}. Philadelphia: SIAM.
{p_end}
