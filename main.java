/**
 * Matrix Engine — test harness.
 *
 * Exercises matrix construction, multiplication, determinant, and inversion
 * on both a well-conditioned invertible matrix and a singular (non-invertible)
 * matrix to demonstrate graceful error handling.
 *
 * <h3>Test cases</h3>
 * <ol>
 *   <li><b>Invertible 3×3</b> — determinant computed, inverse verified via
 *       {@code A × A⁻¹ = I}.</li>
 *   <li><b>Singular 3×3</b> — determinant returns {@code 0.0}, inversion
 *       throws {@link ArithmeticException}.</li>
 *   <li><b>Dimension mismatch</b> — multiplication of incompatible shapes
 *       throws {@link IllegalArgumentException}.</li>
 * </ol>
 */
public class main {

    public static void main(String[] args) {

        System.out.println("========================================");
        System.out.println("      MATRIX ENGINE -- TEST SUITE");
        System.out.println("========================================\n");

        // ── Test Case 1: Standard Invertible Matrix ────────────────────────
        System.out.println("--- Test 1: Invertible 3x3 Matrix ---");
        Matrix A = new Matrix(new double[][]{
            {2,  1, -1},
            {-3, -1,  2},
            {-2,  1,  2}
        });
        A.print();

        double detA = LinearSolver.determinant(A);
        System.out.println("  Determinant = " + detA);

        Matrix Ainv = LinearSolver.invert(A);
        System.out.println("\nA^-1:");
        Ainv.print();

        // Verify: A * A^-1 should equal the identity matrix (approx.)
        Matrix identity = LinearSolver.multiply(A, Ainv);
        System.out.println("\nA x A^-1 (should be ~ Identity):");
        identity.print();

        System.out.println();

        // ── Test Case 2: Singular Matrix (should fail gracefully) ──────────
        System.out.println("--- Test 2: Singular 3x3 Matrix -----");
        Matrix singular = new Matrix(new double[][]{
            {1, 2, 3},
            {4, 5, 6},
            {7, 8, 9}
        });
        singular.print();

        double detS = LinearSolver.determinant(singular);
        System.out.println("  Determinant = " + detS);

        try {
            LinearSolver.invert(singular);
            System.out.println("  [UNEXPECTED] inversion succeeded on a singular matrix!");
        } catch (ArithmeticException e) {
            System.out.println("  [EXPECTED] " + e.getMessage());
        }

        System.out.println();

        // ── Test Case 3: Multiplication with dimension mismatch ────────────
        System.out.println("--- Test 3: Dimension Mismatch ------");
        Matrix tall = new Matrix(3, 2);  // 3x2
        Matrix wide = new Matrix(4, 3);  // 4x3
        try {
            LinearSolver.multiply(tall, wide);
            System.out.println("  [UNEXPECTED] mismatched multiply succeeded!");
        } catch (IllegalArgumentException e) {
            System.out.println("  [EXPECTED] " + e.getMessage());
        }

        System.out.println("\n========================================");
        System.out.println("      ALL TESTS COMPLETE");
        System.out.println("========================================");
    }
}
