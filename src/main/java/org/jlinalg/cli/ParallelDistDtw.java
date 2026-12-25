/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/**
 * Scalar row DTW with parallelDist 0.2.6/0.2.7 step costs and tie order.
 * See the package's StepPattern.h and DistanceDTWGeneric.h. Only the last
 * three predecessor rows are needed, even for the longer compound steps.
 */
final class ParallelDistDtw {
    private ParallelDistDtw() {}

    static void validate(String pattern, String normalize, int window, int width) {
        if (width < 1) throw new IllegalArgumentException("DTW requires at least one value per row");
        if (window < -1) throw new IllegalArgumentException("Specify a nonnegative DTW window or omit it");
        switch (pattern) {
            case "symmetric1", "symmetric2", "symmetricP0", "symmetricP05", "symmetricP1", "symmetricP2",
                 "asymmetric", "asymmetricP0", "asymmetricP05", "asymmetricP1", "asymmetricP2" -> {}
            default -> throw new IllegalArgumentException("Unknown DTW step pattern " + pattern);
        }
        switch (normalize) {
            case "none", "n", "n+m" -> {}
            case "path.length" -> {
                // Upstream traceback handles only indices 0..2 and can leave a finite band.
                if (pattern.endsWith("P05") || window >= 0 || width == 1)
                    throw new IllegalArgumentException("DTW path.length needs an unrestricted window, at least "
                            + "two values and a three-transition pattern. Use n, n+m or none instead");
            }
            default -> throw new IllegalArgumentException("Choose DTW normalization none, n, n+m or path.length");
        }
    }

    /** Lower triangle order: first is the earlier input row, second the later one. */
    static double distance(double[] first, double[] second, String pattern, String normalize, int window) {
        int n = first.length;
        if (n != second.length) throw new IllegalArgumentException("DTW requires equally long rows");
        validate(pattern, normalize, window, n);
        for (int j = 0; j < n; j++) {
            if (!Double.isFinite(first[j]) || !Double.isFinite(second[j]))
                throw new IllegalArgumentException("DTW requires finite input values");
        }
        // parallelDist evaluates the later row as its first argument.
        double[] a = second, b = first;
        int radius = window < 0 ? n - 1 : Math.min(n - 1, window);
        Band costs = new Band(n, radius);
        int[][] lengths = normalize.equals("path.length") ? new int[2][n] : null;
        double[] choices = new double[5];
        boolean symmetric = pattern.startsWith("symmetric");
        int weight = symmetric ? 2 : 1;
        boolean five = pattern.endsWith("P05");

        for (int i = 0; i < n; i++) {
            int start = Math.max(0, i - radius);
            int end = (int) Math.min(n, (long) i + radius + 1);
            double[] row = costs.rows[i & 3];
            for (int j = start; j < end; j++) {
                double d = local(a, b, i, j);
                if (i == 0 && j == 0) {
                    row[0] = d;
                    continue;
                }
                double diag = costs.at(i - 1, j - 1);
                double common = 0;
                switch (pattern) {
                    case "symmetric1" -> {
                        // This pattern compares predecessor costs before adding d.
                        choices[0] = diag;
                        choices[1] = costs.at(i, j - 1);
                        choices[2] = costs.at(i - 1, j);
                        common = d;
                    }
                    case "symmetric2", "symmetricP0" -> {
                        choices[0] = diag + 2 * d;
                        choices[1] = costs.at(i, j - 1) + d;
                        choices[2] = costs.at(i - 1, j) + d;
                    }
                    case "asymmetric" -> {
                        choices[0] = costs.at(i - 1, j) + d;
                        choices[1] = diag + d;
                        choices[2] = costs.at(i - 1, j - 2) + d;
                    }
                    case "asymmetricP0" -> {
                        choices[0] = costs.at(i, j - 1);
                        choices[1] = diag + d;
                        choices[2] = costs.at(i - 1, j) + d;
                    }
                    case "symmetricP1", "asymmetricP1", "symmetricP05", "asymmetricP05" -> {
                        int k = five ? 1 : 0;
                        double left = local(a, b, i, j - 1);
                        double up = local(a, b, i - 1, j);
                        choices[k] = costs.at(i - 1, j - 2)
                                + (symmetric ? 2 : 0.5) * left + (symmetric ? 1 : 0.5) * d;
                        choices[k + 1] = diag + weight * d;
                        choices[k + 2] = costs.at(i - 2, j - 1) + weight * up + d;
                        if (five) {
                            double far = local(a, b, i, j - 2);
                            double third = 1.0 / 3;
                            choices[0] = costs.at(i - 1, j - 3)
                                    + (symmetric ? 2 : third) * far
                                    + (symmetric ? 1 : third) * left
                                    + (symmetric ? 1 : third) * d;
                            choices[4] = costs.at(i - 3, j - 1) + weight * local(a, b, i - 2, j) + up + d;
                        }
                    }
                    case "symmetricP2", "asymmetricP2" -> {
                        double lead = symmetric ? 2 : 2.0 / 3;
                        choices[0] = costs.at(i - 2, j - 3) + lead * local(a, b, i - 1, j - 2)
                                + lead * local(a, b, i, j - 1) + (symmetric ? 1 : lead) * d;
                        choices[1] = diag + weight * d;
                        choices[2] = costs.at(i - 3, j - 2) + weight * local(a, b, i - 2, j - 1)
                                + weight * local(a, b, i - 1, j) + d;
                    }
                    default -> throw new AssertionError(pattern);
                }
                int best = 0;
                for (int k = 1; k < (five ? 5 : 3); k++)
                    if (choices[k] < choices[best]) best = k;
                row[j - start] = common + choices[best];
                if (lengths != null) lengths[i & 1][j] = traceLength(lengths, i, j, best);
            }
        }
        double total = costs.at(n - 1, n - 1);
        return switch (normalize) {
            case "n" -> total / n;
            case "n+m" -> total / (2.0 * n);
            case "path.length" -> total / lengths[(n - 1) & 1][n - 1];
            default -> total;
        };
    }

    private static double local(double[] a, double[] b, int i, int j) {
        if (i < 0 || j < 0) return Double.POSITIVE_INFINITY;
        double delta = a[i] - b[j];
        return Math.sqrt(delta * delta);
    }

    // The package traces candidate indices as north, northwest, west regardless of
    // pattern. Propagate that trace length forward, including its special edge rule.
    private static int traceLength(int[][] lengths, int i, int j, int best) {
        if (i == 0 || j == 0) return 0;
        if (i == 1) return j;
        if (j == 1) return i;
        int r = best == 2 ? i : i - 1;
        int c = best == 0 ? j : j - 1;
        return 1 + lengths[r & 1][c];
    }

    private static final class Band {
        final double[][] rows;
        final int radius;

        Band(int n, int radius) {
            this.radius = radius;
            rows = new double[4][(int) Math.min(n, 2L * radius + 1)];
        }

        double at(int i, int j) {
            if (i < 0 || j < 0 || Math.abs(i - j) > radius) return Double.POSITIVE_INFINITY;
            return rows[i & 3][j - Math.max(0, i - radius)];
        }
    }
}
