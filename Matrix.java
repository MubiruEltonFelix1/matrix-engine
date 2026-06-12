public class Matrix {
    private final int rows;
    private final int cols;
    private final double[] data; // Flat 1D array for raw cache performance

    // Initialize an empty matrix
    public Matrix(int rows, int cols) {
        this.rows = rows;
        this.cols = cols;
        this.data = new double[rows * cols];
    }

    // Initialize with a known 2D grid layout
    public Matrix(double[][] grid) {
        this.rows = grid.length;
        this.cols = grid[0].length;
        this.data = new double[rows * cols];
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                this.data[i * cols + j] = grid[i][j];
            }
        }
    }

    public int getRows() { return rows; }
    public int getCols() { return cols; }

    public double get(int r, int c) {
        return data[r * cols + c];
    }

    public void set(int r, int c, double val) {
        data[r * cols + c] = val;
    }

    // High-performance Transpose operation
    public Matrix transpose() {
        Matrix T = new Matrix(this.cols, this.rows);
        for (int i = 0; i < this.rows; i++) {
            for (int j = 0; j < this.cols; j++) {
                T.set(j, i, this.get(i, j));
            }
        }
        return T;
    }

    public void print() {
        for (int i = 0; i < rows; i++) {
            System.out.print("[ ");
            for (int j = 0; j < cols; j++) {
                System.out.printf("%8.4f ", get(i, j));
            }
            System.out.println("]");
        }
    }
}