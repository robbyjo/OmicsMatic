/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.math3.special.Erf;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class MtagMaxFdrCliTest {
    @TempDir Path dir;
    private static final String OMEGA = "0.0001 0\n0 0.0004\n";
    private static final String SIGMA = "1\t0\n0\t2\n";
    private static final String HEADER = "variant\tZ1\tN1\tZ2\tN2\n";
    private static final String A = "rs1\t3\t12000.5\t2\t8001.5\n";
    private static final String B = "rs2\t-1\t12000.5\t-4\t8001.5\n";
    private static final String C = "rs3\t4\t3001.5\t1\t12400.5\n";
    private static final String DATA = HEADER + A + B + C;
    private static final String SUMMARY = "trait\tvariants\tn_max\tn_mean\tgwas_mean_chi2\tmtag_mean_chi2"
            + "\tequivalent_n\tmax_fdr\tgrid_index";

    private Path run(int code, String omega, String sigma, String data, int intervals, String... extra)
            throws Exception {
        Path job = Files.createTempDirectory(dir, "mtag case ");
        Path om = job.resolve("omega.txt"), sg = job.resolve("sigma.txt");
        Path in = job.resolve("input.tsv"), out = job.resolve("results");
        if (omega != null) Files.writeString(om, omega);
        if (sigma != null) Files.writeString(sg, sigma);
        if (data != null) Files.writeString(in, data);
        var args = new ArrayList<>(List.of("maxfdr", "--omega", om.toString(), "--sigma", sg.toString(),
                "--input", in.toString(), "--intervals", Integer.toString(intervals), "--out", out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(code, MtagToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        for (String file : List.of("prob_grid.txt", "fdr_mat.txt", "summary.tsv"))
            assertEquals(code == 0, Files.exists(out.resolve(file)), file);
        if (code != 0) {
            assertTrue(log.toString(UTF_8).contains(code == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
        } else {
            for (String file : List.of("manifest.yaml", "WARNINGS.md", "analysis-status.json"))
                assertFalse(Files.readString(out.resolve(file)).isBlank(), file);
        }
        return out;
    }

    private static double[][] table(Path out, String file, int rows, int columns) throws Exception {
        var lines = Files.readAllLines(out.resolve(file));
        if (file.equals("summary.tsv")) assertEquals(SUMMARY, lines.remove(0));
        assertEquals(rows, lines.size(), file);
        double[][] x = new double[rows][];
        for (int i = 0; i < rows; i++) {
            x[i] = Arrays.stream(lines.get(i).split("\t", -1)).mapToDouble(Double::parseDouble).toArray();
            assertEquals(columns, x[i].length, file);
            for (double v : x[i]) assertTrue(Double.isFinite(v), file);
        }
        return x;
    }

    // With diagonal matrices the target's conditional variance is 1 under the null,
    // and 1 + N * omega / (sigma * pi) when causal. Here pi = 1/2.
    private static double halfNull(double ratio, double... n) {
        double power = 0;
        for (double size : n)
            power += Erf.erfc(1.959963984540054 / Math.sqrt(2 * (1 + 2 * size * ratio)));
        return 0.05 / (0.05 + power / n.length);
    }

    @Test void exactGridWeightsRepeatedPairsAndUsesTheFirstMaximum() throws Exception {
        Path out = run(0, OMEGA, SIGMA, DATA, 2, "--n-mode", "exact", "--p-sig", "0.05");
        double[][] grid = table(out, "prob_grid.txt", 4, 4);
        // States are 00, 01, 10, 11. Positive joint mass is required even if omega12 is zero.
        assertArrayEquals(new double[]{0, 0, 0, 1}, grid[0], 0);
        assertArrayEquals(new double[]{0, 0, .5, .5}, grid[1], 0);
        assertArrayEquals(new double[]{0, .5, 0, .5}, grid[2], 0);
        assertArrayEquals(new double[]{.5, 0, 0, .5}, grid[3], 0);
        double t1 = halfNull(.0001, 12000, 12000, 3002);
        double t2 = halfNull(.0002, 8002, 8002, 12400);
        double[][] fdr = table(out, "fdr_mat.txt", 4, 2);
        assertArrayEquals(new double[]{0, 0}, fdr[0], 0);
        assertArrayEquals(new double[]{0, t2}, fdr[1], 1e-12);
        assertArrayEquals(new double[]{t1, 0}, fdr[2], 1e-12);
        assertArrayEquals(new double[]{t1, t2}, fdr[3], 1e-12);
        double[][] summary = table(out, "summary.tsv", 2, 9);
        assertArrayEquals(new double[]{1, 3, 12000, 9000, 26./3, 26./3, 12000, t1, 2}, summary[0], 1e-11);
        assertArrayEquals(new double[]{2, 3, 12400, 9467, 3.5, 3.5, 12400, t2, 1}, summary[1], 1e-11);
    }

    @Test void defaultsUseRoundedMeanSizesAndPreserveResultsAcrossRowOrders() throws Exception {
        Path out = run(0, OMEGA, SIGMA, DATA, 10);
        Path permuted = run(0, OMEGA, SIGMA, HEADER + C + B + A, 10,
                "--n-mode", "mean", "--p-sig", "5e-8");
        // Ten tenths distributed across four states with the final cell strictly positive.
        for (String file : List.of("prob_grid.txt", "fdr_mat.txt", "summary.tsv")) {
            int rows = file.equals("summary.tsv") ? 2 : 220;
            int cols = file.equals("summary.tsv") ? 9 : file.equals("prob_grid.txt") ? 4 : 2;
            double[][] a = table(out, file, rows, cols), b = table(permuted, file, rows, cols);
            for (int row = 0; row < rows; row++) assertArrayEquals(a[row], b[row], 1e-11);
        }
        Path mean = run(0, OMEGA, SIGMA, DATA, 2, "--p-sig", "0.05");
        double[][] fdr = table(mean, "fdr_mat.txt", 4, 2);
        assertEquals(halfNull(.0001, 27002./3), fdr[3][0], 1e-12);
        assertEquals(halfNull(.0002, 28404./3), fdr[3][1], 1e-12);
    }

    @Test void correlatedTraitsRejectIndefiniteSlabsAndTruncateOnlyAfterScaling() throws Exception {
        String omega = ".0001 .00008\n.00008 .0001\n";
        String data = HEADER + "a\t0.5\t10000.75\t3\t10000.75\nb\t0.5\t10000.75\t2\t10000.75\n";
        Path out = run(0, omega, "1 0\n0 1\n", data, 2);
        double[][] grid = table(out, "prob_grid.txt", 2, 4);
        assertArrayEquals(new double[]{0, 0, 0, 1}, grid[0], 0);
        assertArrayEquals(new double[]{.5, 0, 0, .5}, grid[1], 0);
        // Scalar two-trait solution for equal N, correlation .8, residual covariance I.
        double a = .8 / (1 + 10000.75 * .0001 * (1 - .8 * .8));
        double m1 = (Math.pow(.5 + 3*a, 2) + Math.pow(.5 + 2*a, 2)) / (2 * (1 + .8*a));
        double m2 = (Math.pow(3 + .5*a, 2) + Math.pow(2 + .5*a, 2)) / (2 * (1 + .8*a));
        double[][] summary = table(out, "summary.tsv", 2, 9);
        double[][] fdr = table(out, "fdr_mat.txt", 2, 2);
        assertTrue(fdr[1][0] > 0 && fdr[1][0] < 1);
        assertEquals(fdr[1][0], fdr[1][1], 1e-12);
        // First untruncated estimate is -22659.677... . Flooring or scaling by 10000 gives a different N.
        assertArrayEquals(new double[]{1, 2, 10000, 10000, .25, m1, -22659, fdr[1][0], 1}, summary[0], 1e-11);
        assertArrayEquals(new double[]{2, 2, 10000, 10000, 6.5, m2, 8143, fdr[1][1], 1}, summary[1], 1e-11);
    }

    @Test void missingInputsAreSkips() throws Exception {
        run(3, null, SIGMA, DATA, 2);
        run(3, OMEGA, null, DATA, 2);
        run(3, OMEGA, SIGMA, null, 2);
    }

    @Test void invalidRowsAndUndefinedEquivalentNFailWithoutResults() throws Exception {
        for (String data : List.of(DATA + A, DATA.replace("rs3", ""), DATA.replace("Z2\tN2", "N2\tZ2"),
                DATA.replace("3001.5", "0"), DATA.replace("8001.5", "-2"), DATA.replace("-4", "NaN"),
                DATA.replace("12400.5", "Infinity"), DATA.replace("\t12000.5", ""),
                HEADER + "a\t1\t12001\t2\t8002\nb\t-1\t12001\t3\t8002\n"))
            run(2, OMEGA, SIGMA, data, 2);
    }

    @Test void covarianceMatricesAndScientificOptionsAreChecked() throws Exception {
        for (String invalid : List.of("1 2\n2 1\n", "1 1\n1 1\n", "1 0.1\n0 1\n", "1 2\n3\n", "NaN 0\n0 1\n")) {
            run(2, OMEGA, invalid, DATA, 2);
            run(2, invalid, SIGMA, DATA, 2);
        }
        run(2, OMEGA, SIGMA, DATA, 0);
        run(2, OMEGA, SIGMA, DATA, 2, "--p-sig", "0");
        run(2, OMEGA, SIGMA, DATA, 2, "--p-sig", "1.01");
        run(2, OMEGA, SIGMA, DATA, 2, "--n-mode", "median");
        run(2, OMEGA, SIGMA, DATA, 2, "--unknown", "x");
    }

    private Path independent(int traits, int intervals, int code) throws Exception {
        var matrix = new StringBuilder();
        var header = new StringBuilder("variant");
        var row = new StringBuilder();
        for (int i = 1; i <= traits; i++) {
            for (int j = 1; j <= traits; j++) matrix.append(i == j ? "1" : "0").append(j == traits ? '\n' : ' ');
            header.append("\tZ").append(i).append("\tN").append(i);
            row.append("\t2\t100");
        }
        return run(code, matrix.toString(), matrix.toString(), header + "\nx" + row + "\ny" + row + "\n", intervals);
    }

    @Test void traitScopeAndPreFilterCapacityAreEnforced() throws Exception {
        independent(1, 1, 2);
        independent(9, 1, 2);
        // 26 choose 11 = 7,726,160 before filtering by joint mass.
        independent(4, 11, 2);
        Path out = independent(8, 1, 0);
        double[][] grid = table(out, "prob_grid.txt", 1, 256);
        assertEquals(1, grid[0][255]);
        double[][] fdr = table(out, "fdr_mat.txt", 1, 8);
        assertArrayEquals(new double[8], fdr[0], 0);
    }
}
