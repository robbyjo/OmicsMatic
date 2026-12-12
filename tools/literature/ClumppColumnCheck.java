/* SPDX-License-Identifier: GPL-3.0-or-later */
import java.util.Locale;
import java.util.Scanner;
import org.jlinalg.genetics.ClumppAlignment;

/** Batch driver for the version-specific column-matching comparisons on synthetic matrices. */
class ClumppColumnCheck {
    public static void main(String[] args) {
        try (var values = new Scanner(System.in).useLocale(Locale.ROOT)) {
            int cases = values.nextInt();
            for (int i = 0; i < cases; i++) {
                double[][][] q = new double[values.nextInt()][6][4];
                for (double[][] run : q) {
                    for (double[] row : run) for (int k = 0; k < row.length; k++) row[k] = values.nextDouble();
                }
                for (var metric : ClumppAlignment.Metric.values()) {
                    var result = ClumppAlignment.align(q, ClumppAlignment.Method.LARGE_K_GREEDY, metric, 1, 1);
                    var line = new StringBuilder().append(result.score());
                    for (int[] p : result.permutations()) for (int k : p) line.append(' ').append(k);
                    System.out.println(line);
                }
            }
        }
    }
}
