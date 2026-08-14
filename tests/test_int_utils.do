clear all

* Make the repository root visible to Stata/Mata
adopath ++ "."
mata: mata clear
mata: mata mlib index

mata:


/* ============================================================
   BASIC INTERVAL ARITHMETIC
   ============================================================ */


/* ------------------------------------------------------------
   int_add()
   ------------------------------------------------------------ */

X = (-1,1) \ (2,4)
Y = (2,3)  \ (4,5)

expected = (1,4) \ (6,9)
actual   = int_add(X,Y)

assert(actual == expected)

printf("PASS: int_add()\n")


/* ------------------------------------------------------------
   int_sub()
   ------------------------------------------------------------ */

expected = (-4,-1) \ (-3,0)
actual   = int_sub(X,Y)

assert(actual == expected)

printf("PASS: int_sub()\n")


/* ------------------------------------------------------------
   int_mult()
   ------------------------------------------------------------ */

expected = (-3,3) \ (8,20)
actual   = int_mult(X,Y)

assert(actual == expected)

printf("PASS: int_mult()\n")


/* ------------------------------------------------------------
   r_up() and r_down()
   ------------------------------------------------------------ */

actual = r_up(.1234567891234,1e-4)
assert(abs(actual-.124) < 1e-12)

actual = r_down(.1234567891234,1e-4)
assert(abs(actual-.123) < 1e-12)

printf("PASS: r_up() and r_down()\n")


/* ------------------------------------------------------------
   int_pow() -- basic cases
   ------------------------------------------------------------ */

actual = int_pow((1,2),2)
assert(actual == (1,4))

actual = int_pow((-2,-1),2)
assert(actual == (1,4))

actual = int_pow((-2,3),2)
assert(actual == (0,9))

printf("PASS: int_pow() existing valid cases\n")

/* ------------------------------------------------------------
   int_pow() -- edge cases
   ------------------------------------------------------------ */
   
   actual = int_pow((2,3),0)
   assert(actual == (1,1))

   actual = int_pow((-2,-1),3)
   assert(actual == (-8,-1))

   actual = int_pow((-2,3),3)
   assert(actual == (-8,27))
   
/* even power, negative interval */

   actual = int_pow((-3,-2),2)
   assert(actual == (4,9))

/* even power, interval crossing zero */
   actual = int_pow((-3,2),2)
   assert(actual == (0,9))

/* positive fractional power */
   actual = int_pow((1,4),.5)
   assert(actual == (1,2))

/* negative power */
   actual = int_pow((2,4),-1)
   assert(actual == (.25,.5))

/* negative power with zero in interval -> missing */
   actual = int_pow((0,4),-1)
   assert(missing(actual[1,1]))
   assert(missing(actual[1,2]))   

printf("PASS: int_pow() edge cases\n")   
   
/* ============================================================
   ORDINARY INTERVAL MATRIX OPERATIONS
   ============================================================ */


/* ------------------------------------------------------------
   int_matmult()
   ------------------------------------------------------------ */

A = (0,1,2,4) \ (1,2,5,7)
B = (-1,1,4,6) \ (3,4,7,8)

expected = (5,17,14,38) \ (13,30,39,68)
actual   = int_matmult(A,B)

assert(actual == expected)

printf("PASS: int_matmult()\n")


/* ------------------------------------------------------------
   int_transpose()
   ------------------------------------------------------------ */

expected = (0,1,1,2) \ (2,4,5,7)
actual   = int_transpose(A)

assert(actual == expected)

printf("PASS: int_transpose()\n")


/* ============================================================
   ROWWISE INTERVAL OPERATIONS
   ============================================================ */


/* ------------------------------------------------------------
   int_rowmult()
   ------------------------------------------------------------ */

X = (-1,1,2,4) \ (2,3,4,5)

expected = (-4,4) \ (8,15)
actual   = int_rowmult(X)

assert(actual == expected)

printf("PASS: int_rowmult()\n")


/* ------------------------------------------------------------
   int_rowadd()
   ------------------------------------------------------------ */

expected = (1,5) \ (6,8)
actual   = int_rowadd(X)

assert(actual == expected)

printf("PASS: int_rowadd()\n")


/* ------------------------------------------------------------
   int_mid()
   ------------------------------------------------------------ */

X = (0,2,4,6) \ (2,4,6,10)

expected = (1,1,5,5) \ (3,3,8,8)
actual   = int_mid(X)

assert(actual == expected)

printf("PASS: int_mid()\n")


/* ------------------------------------------------------------
   mid()
   ------------------------------------------------------------ */

expected = (1,5) \ (3,8)
actual   = mid(X)

assert(actual == expected)

printf("PASS: mid()\n")


/* ------------------------------------------------------------
   int_widths()
   ------------------------------------------------------------ */

expected = (2,2) \ (2,4)
actual   = int_widths(X)

assert(actual == expected)

printf("PASS: int_widths()\n")


/* ------------------------------------------------------------
   radius()
   ------------------------------------------------------------ */

expected = (1,1) \ (1,2)
actual   = radius(X)

assert(actual == expected)

printf("PASS: radius()\n")


/* ============================================================
   INTERVAL SET OPERATIONS
   ============================================================ */


/* ------------------------------------------------------------
   int_int()
   ------------------------------------------------------------ */

X = (-1,1) \ (2,4)
Y = (0,3)  \ (5,6)

actual = int_int(X,Y)

assert(actual[1,.] == (0,1))
assert(missing(actual[2,1]))
assert(missing(actual[2,2]))

printf("PASS: int_int()\n")


/* ------------------------------------------------------------
   int_hun()
   ------------------------------------------------------------ */

expected = (-1,3) \ (2,6)
actual   = int_hun(X,Y)

assert(actual == expected)

printf("PASS: int_hun()\n")


/* ------------------------------------------------------------
   int_rowint()
   ------------------------------------------------------------ */

X = (-1,1,0,3) \ (2,4,5,6)
Y = (0,1,2,3)  \ (1,2,3,4)

actual = int_rowint(X,Y)

assert(actual[1,.] == (0,1,2,3))
assert(actual[2,1] == 2)
assert(actual[2,2] == 2)
assert(missing(actual[2,3]))
assert(missing(actual[2,4]))

printf("PASS: int_rowint()\n")


/* ------------------------------------------------------------
   int_rowhull() -- documented one-argument form
   ------------------------------------------------------------ */

X = (-1,1,0,3) \ (2,4,5,6)

expected = (-1,4,0,6)
actual   = int_rowhull(X)

assert(actual == expected)

printf("PASS: int_rowhull()\n")


/* ------------------------------------------------------------
   int_collect()
   ------------------------------------------------------------ */

X = (0,2) \ (1,3) \ (5,6)

expected = (0,3) \ (5,6)
actual   = int_collect(X)

assert(actual == expected)

printf("PASS: int_collect()\n")


/* ------------------------------------------------------------
   int_rowhun() -- currently built but undocumented
   ------------------------------------------------------------ */

X = (0,1,4,5)
Y = (-1,.5,3,6)

expected = (-1,1,3,6)
actual   = int_rowhun(X,Y)

assert(actual == expected)

printf("PASS: int_rowhun() [currently undocumented]\n")


/* ============================================================
   MESH AND SUBDIVISION UTILITIES
   ============================================================ */


/* ------------------------------------------------------------
   int_mince()
   ------------------------------------------------------------ */

X = (0,1,1,2)

expected = (0,1,1,1.25)   \
           (0,1,1.25,1.5) \
           (0,1,1.5,1.75) \
           (0,1,1.75,2)

actual = int_mince(X,2,4)

assert(max(abs(actual:-expected)) < 1e-12)

printf("PASS: int_mince()\n")


/* ------------------------------------------------------------
   int_mesh()
   ------------------------------------------------------------ */

expected = (0,.5,0,.5)  \
           (.5,1,0,.5)  \
           (0,.5,.5,1)  \
           (.5,1,.5,1)

actual = int_mesh(2,2)

assert(actual == expected)

printf("PASS: int_mesh()\n")


/* ============================================================
   ROW-FORM MATRIX OPERATIONS
   ============================================================ */


/* ------------------------------------------------------------
   int_rowtranspose()
   ------------------------------------------------------------ */

A = (0,1,2,4) \ (1,2,5,7)

Ar = rowshape(A,1)

expected = rowshape(int_transpose(A),1)
actual   = int_rowtranspose(Ar)

assert(actual == expected)

printf("PASS: int_rowtranspose()\n")


/* ------------------------------------------------------------
   int_rowmatmult()
   ------------------------------------------------------------ */

A = (0,1,2,4) \ (1,2,5,7)
B = (-1,1,4,6) \ (3,4,7,8)

Ar = rowshape(A,1)
Br = rowshape(B,1)

expected = (5,17,14,38,13,30,39,68)
actual   = int_rowmatmult(Ar,Br)

assert(actual == expected)

printf("PASS: int_rowmatmult()\n")


/* ------------------------------------------------------------
   int_rowmatvecmult()
   ------------------------------------------------------------ */

A = (0,1,2,4) \ (1,2,5,7)
b = (-1,1) \ (4,6)

Ar = rowshape(A,1)
br = rowshape(b,1)

expected = (7,25,18,44)
actual   = int_rowmatvecmult(Ar,br)

assert(actual == expected)

printf("PASS: int_rowmatvecmult()\n")


printf("\nALL CURRENT INT_UTILS TESTS PASSED\n")

end