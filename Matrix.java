/**
 * Matrix — row-major dense matrix backed by a flat double array.
 *
 * Storage is a single contiguous array ({@code double[]}) indexed as
 * {@code data[row * cols + col]}. This is cache-friendly and avoids the
 * overhead of Java's jagged 2D array layout.
 */
public class Matrix {
    private final int rows;
    private final int cols;
    private final double[] data;

    /** Create a {@code rows × cols} zero-filled matrix. */
    public Matrix(int rows, int cols) {
        this.rows = rows;
        this.cols = cols;
        this.data = new double[rows * cols];
    }

    /**
     * Create a matrix from a 2D double array (deep copy).
     * Every row must have the same length (taken from {@code grid[0]}).
     */
    public Matrix(double[][] grid) {
        this.rows = grid.length;
        this.cols = grid[0].length;
        this.data = new double[rows * cols];
        for (int r = 0; r < rows; r++)
            for (int c = 0; c < cols; c++)
                data[r * cols + c] = grid[r][c];
    }

    /** Number of rows. */
    public int getRows() { return rows; }

    /** Number of columns. */
    public int getCols() { return cols; }

    /** Get the element at {@code (row, col)}. */
    public double get(int r, int c) { return data[r * cols + c]; }

    /** Set the element at {@code (row, col)} to {@code val}. */
    public void set(int r, int c, double val) { data[r * cols + c] = val; }

    /**
     * Return a defensive copy of the internal flat array.
     * Modifying the returned array does NOT affect this matrix.
     */
    public double[] getData() { return data.clone(); }

    /**
     * Return a new matrix that is the transpose of this one.
     * Element {@code (i, j)} in the result comes from {@code (j, i)} in the
     * original.  This creates an entirely new backing array.
     */
    public Matrix transpose() {
        Matrix T = new Matrix(cols, rows);
        for (int r = 0; r < rows; r++)
            for (int c = 0; c < cols; c++)
                T.set(c, r, get(r, c));
        return T;
    }

    /** Convert to a 2D {@code double[][]} grid (deep copy). */
    public double[][] toGrid() {
        double[][] grid = new double[rows][cols];
        for (int r = 0; r < rows; r++)
            for (int c = 0; c < cols; c++)
                grid[r][c] = get(r, c);
        return grid;
    }

    /** Pretty-print to stdout with 8-wide, 4-decimal formatting. */
    public void print() {
        for (int r = 0; r < rows; r++) {
            for (int c = 0; c < cols; c++)
                System.out.printf("%8.4f ", get(r, c));
            System.out.println();
        }
    }

    /**
     * String representation: bracketed rows joined by newlines.
     * Each entry is formatted to 4 decimal places.
     */
    @Override
    public String toString() {
        StringBuilder sb = new StringBuilder();
        for (int r = 0; r < rows; r++) {
            sb.append("[");
            for (int c = 0; c < cols; c++) {
                sb.append(String.format("%.4f", get(r, c)));
                if (c < cols - 1) sb.append(", ");
            }
            sb.append("]");
            if (r < rows - 1) sb.append("\n");
        }
        return sb.toString();
    }
}