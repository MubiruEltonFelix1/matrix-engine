<div align="center">

```
███╗   ███╗ █████╗ ████████╗██████╗ ██╗██╗  ██╗
████╗ ████║██╔══██╗╚══██╔══╝██╔══██╗██║╚██╗██╔╝
██╔████╔██║███████║   ██║   ██████╔╝██║ ╚███╔╝ 
██║╚██╔╝██║██╔══██║   ██║   ██╔══██╗██║ ██╔██╗ 
██║ ╚═╝ ██║██║  ██║   ██║   ██║  ██║██║██╔╝ ██╗
╚═╝     ╚═╝╚═╝  ╚═╝   ╚═╝   ╚═╝  ╚═╝╚═╝╚═╝  ╚═╝
                  E N G I N E
```

**A lightweight, zero-dependency linear algebra library for Java.**

[![Java](https://img.shields.io/badge/Java-8%2B-ED8B00?style=for-the-badge&logo=openjdk&logoColor=white)](https://www.java.com/)
[![License](https://img.shields.io/badge/License-Free%20to%20Use-brightgreen?style=for-the-badge)](LICENSE)
[![Zero Dependencies](https://img.shields.io/badge/Dependencies-Zero-blue?style=for-the-badge&logo=checkmarx&logoColor=white)]()
[![Algorithm](https://img.shields.io/badge/Algorithm-Gauss--Jordan-purple?style=for-the-badge)]()

*Matrix construction · Multiplication · Determinants · Inversion*

</div>

---

## ✨ Features

| Operation | Method | Notes |
|-----------|--------|-------|
| 🔢 **Multiply** | `LinearSolver.multiply(A, B)` | Cache-friendly `i-k-j` loop ordering |
| 📐 **Determinant** | `LinearSolver.determinant(A)` | Gaussian elimination with sign tracking |
| 🔄 **Invert** | `LinearSolver.invert(A)` | Gauss-Jordan on augmented `[A \| I]` |
| 🔃 **Transpose** | `matrix.transpose()` | Returns a new transposed matrix |

---

## 📂 Project Structure

```
matrix-engine/
├── Matrix.java          # Core data structure (row-major flat-array storage)
├── LinearSolver.java    # Static operations: multiply, determinant, invert
└── main.java            # Test harness for all three operations
```

| File | Purpose |
|------|---------|
| `Matrix.java` | Core data structure — row-major flat-array storage for cache performance |
| `LinearSolver.java` | Static operations — `multiply()`, `determinant()`, `invert()` |
| `main.java` | Test harness exercising all three operations on real and singular matrices |

---

## 🚀 Quick Start

### Compile & Run

```bash
javac Matrix.java LinearSolver.java main.java
java main
```

### Expected Output

| Test Case | Behaviour |
|-----------|-----------|
| ✅ **Invertible 3×3** | Determinant computed; inverse verified via `A × A⁻¹ = I` |
| ⚠️ **Singular 3×3** | Determinant is `0`; inversion throws `ArithmeticException` |
| ❌ **Dimension mismatch** | `IllegalArgumentException` thrown before any computation |

---

## 📖 API Reference

### `Matrix`

```java
// Constructors
new Matrix(int rows, int cols);       // zero-filled
new Matrix(double[][] grid);          // from 2D array

// Accessors
int    getRows();
int    getCols();
double get(int r, int c);
void   set(int r, int c, double val);

// Utilities
Matrix transpose();
void   print();                       // formatted: 8-wide, 4-decimal places
```

### `LinearSolver` *(static)*

```java
static Matrix multiply(Matrix A, Matrix B);   // C = A × B
static double determinant(Matrix A);           // |A|
static Matrix invert(Matrix A);                // A⁻¹  — throws if singular
```

> **Error handling:** All operations validate dimensions up front.  
> `invert()` throws `ArithmeticException` for singular matrices.  
> Dimension mismatches throw `IllegalArgumentException` immediately.

---

## 🧮 Algorithm Notes

<details>
<summary><strong>Multiplication</strong> — Cache-optimised loop ordering</summary>

Uses `i-k-j` loop ordering rather than the naïve `i-j-k`, which minimises cache misses on the flat row-major `data[]` array. Accessing `B[k][j]` sequentially across the inner loop means each row of `B` stays warm in cache.

</details>

<details>
<summary><strong>Determinant</strong> — Gaussian elimination with partial pivoting</summary>

Reduces the matrix to upper-triangular form, tracking the product of pivot elements and the sign from row swaps. Returns `0.0` for singular matrices based on a `1e-12` pivot threshold.

</details>

<details>
<summary><strong>Inversion</strong> — Gauss-Jordan elimination</summary>

Operates on the augmented matrix `[A | I]`, applying the same row operations to both halves until the left side reduces to `I`. The right half then holds `A⁻¹`.

</details>

<details>
<summary><strong>Partial Pivoting</strong> — Numerical stability</summary>

Used in both `determinant` and `invert`. Before each elimination step, the column's largest-magnitude entry is swapped to the pivot position, preventing division by near-zero values and reducing floating-point error accumulation.

</details>

---

## ⚡ Usage Example

```java
// Build a 3×3 matrix from a 2D array
Matrix A = new Matrix(new double[][] {
    { 2, -1,  0 },
    {-1,  2, -1 },
    { 0, -1,  2 }
});

// Compute determinant
double det = LinearSolver.determinant(A);
System.out.printf("det(A) = %.4f%n", det);   // → 4.0000

// Invert
Matrix Ainv = LinearSolver.invert(A);

// Verify: A * A^-1 should equal I
Matrix I = LinearSolver.multiply(A, Ainv);
I.print();

// Matrix multiplication
Matrix B = new Matrix(new double[][] {{ 1 }, { 0 }, { 0 }});
Matrix x = LinearSolver.multiply(Ainv, B);   // solve A·x = B
x.print();
```

---

## 📋 Requirements

- **Java 8+** — no external libraries, no build tool required
- Compile with any standard `javac` and run with `java`

---

## 📄 License

Free to use, modify, and distribute. No attribution required.

---

<div align="center">

Made with ☕ and linear algebra

</div>
