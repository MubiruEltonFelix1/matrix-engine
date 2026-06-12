/**
 * LinearSolver — static methods for matrix multiplication, determinant, and
 * inversion via Gaussian / Gauss-Jordan elimination.
 *
 * <h3>Numerical stability</h3>
 * Every elimination pass uses <b>partial pivoting</b>: the row with the
 * largest-magnitude entry in the current column is swapped into the pivot
 * position.  This keeps the multipliers bounded and prevents small pivots
 * from amplifying floating-point error.
 *
 * <h3>Singularity detection</h3>
 * If any pivot falls below {@code 1e-12} in absolute value the matrix is
 * treated as singular &mdash; {@code determinant} returns {@code 0.0} and
 * {@code invert} throws {@link ArithmeticException}.
 */
public class LinearSolver {

    /**
     * Multiply two matrices: {@code C = A × B}.
     *
     * Uses the {@code i-k-j} loop ordering for better cache locality:
     * the innermost loop walks {@code B}'s rows contiguously in the row-major
     * flat array.
     *
     * @throws IllegalArgumentException if {@code A.cols ≠ B.rows}
     */
    public static Matrix multiply(Matrix A, Matrix B) {
        if (A.getCols() != B.getRows())
            throw new IllegalArgumentException(
                "Dimension mismatch: A is " + A.getRows() + "x" + A.getCols() +
                ", B is " + B.getRows() + "x" + B.getCols());
        int n = A.getRows(), m = B.getCols(), k = A.getCols();
        Matrix C = new Matrix(n, m);
        for (int i = 0; i < n; i++)
            for (int p = 0; p < k; p++) {
                double aip = A.get(i, p);
                for (int j = 0; j < m; j++)
                    C.set(i, j, C.get(i, j) + aip * B.get(p, j));
            }
        return C;
    }

    /**
     * Compute the determinant of a square matrix via Gaussian elimination.
     *
     * The matrix is reduced to upper-triangular form.  The determinant is the
     * product of the diagonal entries, negated once for each row swap performed
     * during partial pivoting.
     *
     * @return the determinant, or {@code 0.0} if the matrix is singular
     *         (any pivot &lt; {@code 1e-12}).
     * @throws IllegalArgumentException if the matrix is not square
     */
    public static double determinant(Matrix A) {
        if (A.getRows() != A.getCols())
            throw new IllegalArgumentException("Matrix must be square for determinant");
        int n = A.getRows();
        double[][] m = copyGrid(A);
        double det = 1.0;
        for (int col = 0; col < n; col++) {
            // --- Partial pivot: find the largest entry in this column ---
            int pivot = col;
            for (int row = col + 1; row < n; row++)
                if (Math.abs(m[row][col]) > Math.abs(m[pivot][col])) pivot = row;
            if (pivot != col) {
                double[] tmp = m[col]; m[col] = m[pivot]; m[pivot] = tmp;
                det *= -1; // row swap flips the determinant sign
            }
            // --- Singularity check ---
            if (Math.abs(m[col][col]) < 1e-12) return 0.0;
            det *= m[col][col];
            // --- Eliminate rows below the pivot ---
            for (int row = col + 1; row < n; row++) {
                double factor = m[row][col] / m[col][col];
                for (int j = col; j < n; j++)
                    m[row][j] -= factor * m[col][j];
            }
        }
        return det;
    }

    /**
     * Compute the inverse of a square matrix using Gauss-Jordan elimination
     * on the augmented matrix {@code [A | I]}.
     *
     * <ol>
     *   <li>Build the {@code n × 2n} augmented matrix.
     *   <li>For each column: partial pivot, normalize the pivot row, then
     *       eliminate from <b>all</b> other rows (both above and below).
     *   <li>When the left half is the identity, the right half is {@code A⁻¹}.
     * </ol>
     *
     * @return a new Matrix containing the inverse
     * @throws IllegalArgumentException if the matrix is not square
     * @throws ArithmeticException if the matrix is singular
     */
    public static Matrix invert(Matrix A) {
        if (A.getRows() != A.getCols())
            throw new IllegalArgumentException("Matrix must be square to invert");
        int n = A.getRows();
        double[][] aug = new double[n][2 * n];
        for (int r = 0; r < n; r++) {
            for (int c = 0; c < n; c++) aug[r][c] = A.get(r, c);
            aug[r][n + r] = 1.0;
        }
        for (int col = 0; col < n; col++) {
            // --- Partial pivot ---
            int pivot = col;
            for (int row = col + 1; row < n; row++)
                if (Math.abs(aug[row][col]) > Math.abs(aug[pivot][col])) pivot = row;
            double[] tmp = aug[col]; aug[col] = aug[pivot]; aug[pivot] = tmp;
            if (Math.abs(aug[col][col]) < 1e-12)
                throw new ArithmeticException("Matrix is singular and cannot be inverted");
            // --- Normalize the pivot row ---
            double scale = aug[col][col];
            for (int j = 0; j < 2 * n; j++) aug[col][j] /= scale;
            // --- Eliminate from ALL other rows ---
            for (int row = 0; row < n; row++) {
                if (row == col) continue;
                double factor = aug[row][col];
                for (int j = 0; j < 2 * n; j++)
                    aug[row][j] -= factor * aug[col][j];
            }
        }
        // --- Extract the right half ---
        Matrix inv = new Matrix(n, n);
        for (int r = 0; r < n; r++)
            for (int c = 0; c < n; c++)
                inv.set(r, c, aug[r][n + c]);
        return inv;
    }

    // ─── Step-by-step versions (visualisation helpers) ─────────────────────

    /**
     * Step-by-step Gauss-Jordan inversion.  Each {@link StepFrame} captures
     * the augmented matrix state after one operation so a UI can replay the
     * process.
     *
     * @return ordered list of frames from initial {@code [A | I]} to final
     *         inverse.
     * @throws IllegalArgumentException if the matrix is not square
     * @throws ArithmeticException if the matrix is singular
     */
    public static java.util.List<StepFrame> invertSteps(Matrix A) {
        if (A.getRows() != A.getCols())
            throw new IllegalArgumentException("Matrix must be square to invert");
        int n = A.getRows();
        java.util.List<StepFrame> steps = new java.util.ArrayList<>();
        double[][] aug = new double[n][2 * n];
        for (int r = 0; r < n; r++) {
            for (int c = 0; c < n; c++) aug[r][c] = A.get(r, c);
            aug[r][n + r] = 1.0;
        }
        steps.add(new StepFrame(deepCopy(aug), -1, -1, "Initial augmented matrix [A | I]"));
        for (int col = 0; col < n; col++) {
            // --- Partial pivot ---
            int pivot = col;
            for (int row = col + 1; row < n; row++)
                if (Math.abs(aug[row][col]) > Math.abs(aug[pivot][col])) pivot = row;
            if (pivot != col) {
                double[] tmp = aug[col]; aug[col] = aug[pivot]; aug[pivot] = tmp;
                steps.add(new StepFrame(deepCopy(aug), pivot, col,
                    "Swap row " + col + " ↔ row " + pivot + " (partial pivot)"));
            }
            if (Math.abs(aug[col][col]) < 1e-12)
                throw new ArithmeticException("Matrix is singular and cannot be inverted");
            double scale = aug[col][col];
            for (int j = 0; j < 2 * n; j++) aug[col][j] /= scale;
            steps.add(new StepFrame(deepCopy(aug), col, col,
                "Scale row " + col + " by 1/" + String.format("%.4f", scale)));
            // --- Eliminate from ALL other rows ---
            for (int row = 0; row < n; row++) {
                if (row == col) continue;
                double factor = aug[row][col];
                if (Math.abs(factor) < 1e-15) continue;
                for (int j = 0; j < 2 * n; j++)
                    aug[row][j] -= factor * aug[col][j];
                steps.add(new StepFrame(deepCopy(aug), row, col,
                    "Eliminate: R" + row + " = R" + row + " - " +
                    String.format("%.4f", factor) + "×R" + col));
            }
        }
        steps.add(new StepFrame(deepCopy(aug), -1, -1, "Done — right half is A⁻¹"));
        return steps;
    }

    /**
     * Step-by-step determinant via Gaussian elimination.
     * Each {@link StepFrame} shows the matrix state and the running
     * determinant value.
     *
     * @return ordered list of frames from the initial matrix through the
     *         upper-triangular result.
     * @throws IllegalArgumentException if the matrix is not square
     */
    public static java.util.List<StepFrame> determinantSteps(Matrix A) {
        if (A.getRows() != A.getCols())
            throw new IllegalArgumentException("Matrix must be square");
        int n = A.getRows();
        java.util.List<StepFrame> steps = new java.util.ArrayList<>();
        double[][] m = copyGrid(A);
        double det = 1.0;
        steps.add(new StepFrame(deepCopySquare(m, n), -1, -1, "Initial matrix"));
        for (int col = 0; col < n; col++) {
            // --- Partial pivot ---
            int pivot = col;
            for (int row = col + 1; row < n; row++)
                if (Math.abs(m[row][col]) > Math.abs(m[pivot][col])) pivot = row;
            if (pivot != col) {
                double[] tmp = m[col]; m[col] = m[pivot]; m[pivot] = tmp;
                det *= -1;
                steps.add(new StepFrame(deepCopySquare(m, n), pivot, col,
                    "Swap row " + col + " ↔ row " + pivot + " (det sign flips)"));
            }
            if (Math.abs(m[col][col]) < 1e-12) {
                steps.add(new StepFrame(deepCopySquare(m, n), col, col,
                    "Pivot ≈ 0 → matrix is singular, det = 0"));
                return steps;
            }
            det *= m[col][col];
            // --- Eliminate rows below the pivot ---
            for (int row = col + 1; row < n; row++) {
                double factor = m[row][col] / m[col][col];
                for (int j = col; j < n; j++)
                    m[row][j] -= factor * m[col][j];
            }
            steps.add(new StepFrame(deepCopySquare(m, n), col, col,
                "Eliminate below pivot [" + col + "," + col + "] = " +
                String.format("%.4f", m[col][col]) + ", running det = " +
                String.format("%.4f", det)));
        }
        steps.add(new StepFrame(deepCopySquare(m, n), -1, -1,
            "Upper triangular form. det = " + String.format("%.6f", det)));
        return steps;
    }

    // ─── Internal helpers ─────────────────────────────────────────────────

    /** Deep-copy a square matrix into a 2D grid. */
    private static double[][] copyGrid(Matrix A) {
        int n = A.getRows();
        double[][] m = new double[n][n];
        for (int r = 0; r < n; r++)
            for (int c = 0; c < n; c++)
                m[r][c] = A.get(r, c);
        return m;
    }

    /** Full deep copy of a jagged 2D array. */
    private static double[][] deepCopy(double[][] src) {
        double[][] copy = new double[src.length][];
        for (int i = 0; i < src.length; i++) copy[i] = src[i].clone();
        return copy;
    }

    /** Deep copy only the first {@code n} rows of a 2D array. */
    private static double[][] deepCopySquare(double[][] src, int n) {
        double[][] copy = new double[n][];
        for (int i = 0; i < n; i++) copy[i] = src[i].clone();
        return copy;
    }

    /**
     * A single snapshot in a step-by-step elimination sequence.
     * Used by {@link #invertSteps} and {@link #determinantSteps} to return
     * the matrix state at each operation, along with a human-readable
     * description and the coordinates of the row/column that was just
     * operated on (for UI highlighting).
     */
    public static class StepFrame {
        /** The matrix (or augmented matrix) state at this step. */
        public double[][] matrix;
        /**
         * The row that was just modified, or {@code -1} for
         * initial/final frames.
         */
        public int highlightRow;
        /**
         * The pivot column, or {@code -1} for initial/final frames.
         */
        public int highlightCol;
        /** Human-readable description of the operation. */
        public String description;

        public StepFrame(double[][] matrix, int highlightRow, int highlightCol, String description) {
            this.matrix = matrix;
            this.highlightRow = highlightRow;
            this.highlightCol = highlightCol;
            this.description = description;
        }
    }
}