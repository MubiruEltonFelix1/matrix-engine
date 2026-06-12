import java.util.List;

/**
 * MatrixBridge — public FFI surface called via JPype (Python ↔ Java bridge).
 *
 * Every method accepts and returns only Java primitives ({@code double[]},
 * {@code int}, {@code String}) so the JPype boundary stays clean.  Internally
 * each call converts to/from the {@link Matrix} and {@link LinearSolver}
 * classes.
 */
public class MatrixBridge {

    // ── Internal helpers ──────────────────────────────────────────────────

    /** Deserialise a flat row-major array into a {@link Matrix}. */
    private static Matrix fromFlat(double[] flat, int rows, int cols) {
        Matrix m = new Matrix(rows, cols);
        for (int r = 0; r < rows; r++)
            for (int c = 0; c < cols; c++)
                m.set(r, c, flat[r * cols + c]);
        return m;
    }

    /** Flatten a {@link Matrix} back to a row-major {@code double[]}. */
    private static double[] toFlat(Matrix m) {
        int n = m.getRows() * m.getCols();
        double[] flat = new double[n];
        for (int r = 0; r < m.getRows(); r++)
            for (int c = 0; c < m.getCols(); c++)
                flat[r * m.getCols() + c] = m.get(r, c);
        return flat;
    }

    // ── Core Operations ─────────────────────────────────────────────────────

    /**
     * Multiply two matrices supplied as flat arrays.
     *
     * @param a  left-hand side, row-major
     * @param ar rows in {@code a}
     * @param ac columns in {@code a}
     * @param b  right-hand side, row-major
     * @param br rows in {@code b}
     * @param bc columns in {@code b}
     * @return product matrix as a flat row-major array
     */
    public static double[] multiply(double[] a, int ar, int ac,
                                    double[] b, int br, int bc) {
        Matrix A = fromFlat(a, ar, ac);
        Matrix B = fromFlat(b, br, bc);
        Matrix C = LinearSolver.multiply(A, B);
        return toFlat(C);
    }

    /**
     * Determinant of a square matrix supplied as a flat array.
     *
     * @param a square matrix in row-major order
     * @param n dimension ({@code n × n})
     * @return the determinant
     */
    public static double determinant(double[] a, int n) {
        return LinearSolver.determinant(fromFlat(a, n, n));
    }

    /**
     * Inverse of a square matrix supplied as a flat array.
     *
     * @param a square matrix in row-major order
     * @param n dimension ({@code n × n})
     * @return inverse as a flat row-major array
     */
    public static double[] invert(double[] a, int n) {
        return toFlat(LinearSolver.invert(fromFlat(a, n, n)));
    }

    /**
     * Transpose of a matrix supplied as a flat array.
     *
     * @param a    matrix in row-major order
     * @param rows number of rows
     * @param cols number of columns
     * @return transposed matrix as a flat row-major array
     */
    public static double[] transpose(double[] a, int rows, int cols) {
        return toFlat(fromFlat(a, rows, cols).transpose());
    }

    // ── Step-by-step (returns JSON strings for the Python UI) ──────────────

    /**
     * Gauss-Jordan inversion step-by-step, returned as a JSON array.
     * Each element is a frame with {@code matrix}, {@code highlightRow},
     * {@code highlightCol}, and {@code description}.
     *
     * @param a square matrix in row-major order
     * @param n dimension ({@code n × n})
     * @return JSON string describing every elimination step
     */
    public static String invertStepsJson(double[] a, int n) {
        List<LinearSolver.StepFrame> steps =
            LinearSolver.invertSteps(fromFlat(a, n, n));
        return stepsToJson(steps, n * 2); // augmented matrix is n × 2n
    }

    /**
     * Determinant step-by-step, returned as a JSON array.
     *
     * @param a square matrix in row-major order
     * @param n dimension ({@code n × n})
     * @return JSON string describing every elimination step
     */
    public static String determinantStepsJson(double[] a, int n) {
        List<LinearSolver.StepFrame> steps =
            LinearSolver.determinantSteps(fromFlat(a, n, n));
        return stepsToJson(steps, n);
    }

    /** Serialise a list of {@link LinearSolver.StepFrame} to a JSON array. */
    private static String stepsToJson(List<LinearSolver.StepFrame> steps,
                                      int cols) {
        StringBuilder sb = new StringBuilder("[");
        for (int i = 0; i < steps.size(); i++) {
            LinearSolver.StepFrame f = steps.get(i);
            sb.append("{");
            sb.append("\"description\":\"")
              .append(escapeJson(f.description)).append("\",");
            sb.append("\"highlightRow\":").append(f.highlightRow).append(",");
            sb.append("\"highlightCol\":").append(f.highlightCol).append(",");
            sb.append("\"matrix\":[");
            for (int r = 0; r < f.matrix.length; r++) {
                sb.append("[");
                for (int c = 0; c < f.matrix[r].length; c++) {
                    sb.append(String.format("%.6f", f.matrix[r][c]));
                    if (c < f.matrix[r].length - 1) sb.append(",");
                }
                sb.append("]");
                if (r < f.matrix.length - 1) sb.append(",");
            }
            sb.append("]}");
            if (i < steps.size() - 1) sb.append(",");
        }
        sb.append("]");
        return sb.toString();
    }

    /** JSON-escape a string (backslash, quote, newline, carriage-return). */
    private static String escapeJson(String s) {
        return s.replace("\\", "\\\\").replace("\"", "\\\"")
                .replace("\n", "\\n").replace("\r", "\\r");
    }
}
