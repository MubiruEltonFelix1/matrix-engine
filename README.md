# Matrix Engine

A lightweight, zero-dependency linear algebra library for Java. Implements matrix construction, multiplication, determinant computation, and inversion using Gauss-Jordan elimination with partial pivoting.

## Files

| File | Purpose |
|---|---|
| `Matrix.java` | Core data structure — row-major flat-array storage for cache performance |
| `LinearSolver.java` | Static operations — `multiply()`, `determinant()`, `invert()` |
| `main.java` | Test harness exercising all three operations on real and singular matrices |

## Quick Start

```bash
javac Matrix.java LinearSolver.java main.java
java main
```

Expected output includes:

- **Invertible 3x3** — determinant computed, inverse verified by checking `A * A^-1 = Identity`
- **Singular 3x3** — determinant is zero, inversion throws `ArithmeticException` with a clear message
- **Dimension mismatch** — `IllegalArgumentException` thrown before any computation begins

## API

### `Matrix`

```java
// Constructors
new Matrix(int rows, int cols);          // zero-filled
new Matrix(double[][] grid);             // from 2D array

// Accessors
int getRows();
int getCols();
double get(int r, int c);
void set(int r, int c, double val);

// Utilities
Matrix transpose();
void print();                            // formatted 8-wide, 4-decimal output
```

### `LinearSolver` (static)

```java
static Matrix multiply(Matrix A, Matrix B);     // C = A * B
static double determinant(Matrix A);             // |A|
static Matrix invert(Matrix A);                  // A^-1  (throws if singular)
```

All operations validate dimensions up front and throw `IllegalArgumentException` on mismatches. `invert()` throws `ArithmeticException` for singular (non-invertible) matrices.

## Algorithm Notes

- **Multiplication** uses `i-k-j` loop ordering, which minimises cache misses on the flat row-major `data[]` array.
- **Determinant** computes the upper-triangular form via Gaussian elimination, tracking row-swap sign changes. Returns 0.0 for singular matrices (based on a `1e-12` pivot threshold).
- **Inversion** uses Gauss-Jordan elimination on the augmented matrix `[A | I]`, applying the same row operations until `A` is reduced to `I`. The right half is then `A^-1`.
- **Partial pivoting** is used in both determinant and inversion for numerical stability — each column's largest-magnitude entry is brought to the pivot position before elimination.

## License

Free to use, modify, and distribute.
