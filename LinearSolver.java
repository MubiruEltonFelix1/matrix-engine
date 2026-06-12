/**
 * Linear algebra operations for the Matrix class.
 * Provides matrix multiplication, inversion (via Gaussian elimination),
 * and determinant computation with performance-oriented implementations.
 */
public class LinearSolver {

    /**
     * Multiply two matrices: C = A * B
     * Uses i-k-j loop ordering for better cache locality on the flat data array.
     *
     * @param A  left-hand matrix (m x n)
     * @param B  right-hand matrix (n x p)
     * @return   product matrix (m x p)
     * @throws IllegalArgumentException if A.cols != B.rows
     */
    public static Matrix multiply(Matrix A, Matrix B) {
        if (A.getCols() != B.getRows()) {
            throw new IllegalArgumentException(
                "Dimension mismatch: A(" + A.getRows() + "x" + A.getCols()
                + ") * B(" + B.getRows() + "x" + B.getCols() + ")");
        }
        Matrix C = new Matrix(A.getRows(), B.getCols());

        // i-k-j loop structure maximises cache reuse across the flat 1D row
        for (int i = 0; i < A.getRows(); i++) {
            for (int k = 0; k < A.getCols(); k++) {
                double r = A.get(i, k);
                for (int j = 0; j < B.getCols(); j++) {
                    C.set(i, j, C.get(i, j) + r * B.get(k, j));
                }
            }
        }
        return C;
    }

    /**
     * Compute the determinant of a square matrix via row-reduction (upper-triangular form).
     * Uses partial pivoting for numerical stability.
     *
     * @param A  input matrix (n x n)
     * @return   determinant
     * @throws IllegalArgumentException if the matrix is not square
     */
    public static double determinant(Matrix A) {
        if (A.getRows() != A.getCols()) {
            throw new IllegalArgumentException(
                "Determinant requires a square matrix, got " + A.getRows() + "x" + A.getCols());
        }
        int n = A.getRows();
        // Work on a copy so the original is not mutated
        Matrix M = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                M.set(i, j, A.get(i, j));
            }
        }

        double det = 1.0;
        int sign = 1;

        for (int col = 0; col < n; col++) {
            // Partial pivoting: find the row with the largest absolute value in this column
            int pivot = col;
            for (int row = col + 1; row < n; row++) {
                if (Math.abs(M.get(row, col)) > Math.abs(M.get(pivot, col))) {
                    pivot = row;
                }
            }

            if (Math.abs(M.get(pivot, col)) < 1e-12) {
                return 0.0; // singular -- determinant is zero
            }

            // Swap rows if needed
            if (pivot != col) {
                for (int j = col; j < n; j++) {
                    double tmp = M.get(col, j);
                    M.set(col, j, M.get(pivot, j));
                    M.set(pivot, j, tmp);
                }
                sign = -sign;
            }

            double pivotVal = M.get(col, col);
            det *= pivotVal;

            // Eliminate rows below
            for (int row = col + 1; row < n; row++) {
                double factor = M.get(row, col) / pivotVal;
                for (int j = col; j < n; j++) {
                    M.set(row, j, M.get(row, j) - factor * M.get(col, j));
                }
            }
        }

        return sign * det;
    }

    /**
     * Invert a square matrix using Gauss-Jordan elimination with partial pivoting.
     * Augments A with the identity matrix and row-reduces until A becomes I.
     *
     * @param A  matrix to invert (n x n)
     * @return   the inverse of A (n x n)
     * @throws IllegalArgumentException if A is not square
     * @throws ArithmeticException      if A is singular (determinant ~= 0)
     */
    public static Matrix invert(Matrix A) {
        if (A.getRows() != A.getCols()) {
            throw new IllegalArgumentException(
                "Inversion requires a square matrix, got " + A.getRows() + "x" + A.getCols());
        }
        int n = A.getRows();

        // Build augmented matrix [A | I]
        Matrix aug = new Matrix(n, 2 * n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                aug.set(i, j, A.get(i, j));
            }
            aug.set(i, n + i, 1.0); // identity portion
        }

        // Forward elimination (Gaussian)
        for (int col = 0; col < n; col++) {
            // Partial pivot
            int pivot = col;
            for (int row = col + 1; row < n; row++) {
                if (Math.abs(aug.get(row, col)) > Math.abs(aug.get(pivot, col))) {
                    pivot = row;
                }
            }
            if (Math.abs(aug.get(pivot, col)) < 1e-12) {
                throw new ArithmeticException(
                    "Matrix is singular (determinant ~= 0) -- cannot invert.");
            }

            // Swap pivot row into position
            for (int j = col; j < 2 * n; j++) {
                double tmp = aug.get(col, j);
                aug.set(col, j, aug.get(pivot, j));
                aug.set(pivot, j, tmp);
            }

            // Normalize pivot row
            double pivotVal = aug.get(col, col);
            for (int j = col; j < 2 * n; j++) {
                aug.set(col, j, aug.get(col, j) / pivotVal);
            }

            // Eliminate this column from all OTHER rows
            for (int row = 0; row < n; row++) {
                if (row == col) continue;
                double factor = aug.get(row, col);
                for (int j = col; j < 2 * n; j++) {
                    aug.set(row, j, aug.get(row, j) - factor * aug.get(col, j));
                }
            }
        }

        // Extract inverse from augmented matrix (right half)
        Matrix inv = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                inv.set(i, j, aug.get(i, n + j));
            }
        }
        return inv;
    }
}
