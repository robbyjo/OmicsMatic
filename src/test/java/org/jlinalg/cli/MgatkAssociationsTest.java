/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.function.IntFunction;
import java.util.function.IntUnaryOperator;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MgatkAssociationsTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private static Map<String,double[]> doses(int count, IntFunction<double[]> sample) {
        // Different order than the expression matrix.
        Map<String,double[]> values = new LinkedHashMap<>();
        for (int i=count-1; i>=0; i--) values.put("c"+i, sample.apply(i));
        return values;
    }

    private static String header(int n) {
        var line = new StringBuilder("gene\textra");
        for (int i=0; i<n; i++) line.append("\tc").append(i);
        return line.append('\n').toString();
    }

    private static String row(String gene, int n, IntUnaryOperator get) {
        var line = new StringBuilder(gene).append("\t9999");
        for (int i=0; i<n; i++) line.append('\t').append(get.applyAsInt(i));
        return line.append('\n').toString();
    }

    private void run(String matrix, Map<String,double[]> cells) throws IOException {
        var input = Files.writeString(dir.resolve("expression.tsv"), matrix);
        MgatkAssociations.run(input, cells, dir, warnings);
    }

    private List<String> result(String file) throws IOException {
        return Files.readAllLines(dir.resolve(file+".tsv"));
    }

    private static void near(double expected, String value) {
        assertEquals(expected, Double.parseDouble(value), 1e-12);
    }

    // R references use i=0:200, x=i/200, y=(13*i)%%24+1 and cor(method="spearman").
    @Test void sidesAreRerankedExcludeEqualityAndAdmitExactlyOneHundred() throws IOException {
        String matrix = header(201) + row("tied",201,i -> i*13%24+1)
                + row("dropout",201,i -> i*13%24);
        var gz = dir.resolve("matrix.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(gz))) {
            stream.write(matrix.getBytes(StandardCharsets.UTF_8));
        }
        MgatkAssociations.run(gz, doses(201,i -> new double[]{i/200.0}), dir, warnings);
        var list = result("associations");
        assertEquals("gene\tn\trho\tz\tstatus", list.get(0));
        String[] tied = list.get(1).split("\t");
        assertEquals("tied", tied[0]);
        assertEquals("201", tied[1]);
        near(0.0061025144308830851, tied[2]);
        near(0.0061025901865096851, tied[3]);
        assertEquals("OK", tied[4]);
        String[] drop = list.get(2).split("\t");
        assertEquals("192", drop[1]);
        near(0.0015952407827311342, drop[2]);
        var bins = result("thresholds");
        assertEquals(19, bins.size());
        assertEquals("gene\tthreshold\tlower_n\tlower_rho\tlower_z\tlower_status"
                + "\tupper_n\tupper_rho\tupper_z\tupper_status\tabs_delta_z", bins.get(0));
        String[] mid = bins.get(5).split("\t");
        assertEquals("0.5", mid[1]);
        assertEquals("100", mid[2]);
        assertEquals("100", mid[6]);
        near(0.01917002659454883, mid[3]);
        near(-0.046892095128520446, mid[7]);
        near(0.066098885772670701, mid[10]);
        assertEquals("dropout\t0.5\t95\tNA\tNA\tLOW_N\t96\tNA\tNA\tLOW_N\tNA", bins.get(14));
        assertFalse(Files.exists(dir.resolve("adjusted.tsv")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Excluded 1 expression")));
    }

    @Test void focalTiesZerosAndStrictFiftyCellLimit() throws IOException {
        run(header(201) + row("fifty",201,i -> i<50 ? i+1 : 0)
                        + row("fiftyOne",201,i -> i<51 ? i*13%24+1 : 0)
                        + row("bothTied",201,i -> i*13%24),
                doses(201,i -> new double[]{i%21/20.0}));
        var lines = result("associations");
        assertTrue(lines.get(1).startsWith("fiftyOne\t51\t"));
        near(0.045467941611090433, lines.get(1).split("\t")[2]);
        near(0.012885718048634769, lines.get(2).split("\t")[2]);
        near(0.012886431308665444, lines.get(2).split("\t")[3]);
        assertEquals("fifty\t50\tNA\tNA\tLOW_N", lines.get(3));
    }

    @Test void infiniteLimitsAndUndefinedContrastsAreExplicit() throws IOException {
        run(header(201) + row("constant",201,i -> 1)
                        + row("down",201,i -> 201-i) + row("up",201,i -> i+1)
                        + row("peak",201,i -> 201-Math.abs(i-100)),
                doses(201,i -> new double[]{i/200.0}));
        var lines = result("associations");
        assertEquals("up\t201\t1.0\tInf\tPERFECT", lines.get(1));
        assertEquals("down\t201\t-1.0\t-Inf\tPERFECT", lines.get(3));
        assertEquals("constant\t201\tNA\tNA\tCONSTANT", lines.get(4));
        var bins = result("thresholds");
        assertTrue(bins.get(23).endsWith("\tPERFECT\tNA"));
        assertTrue(bins.get(32).endsWith("\tPERFECT\tInf"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("PERFECT")));
    }

    // R summary(lm(y ~ x+a+b+c)), y=(13*i)%%24, a=i%%7/6, b=i%%11/10, c=i%%13/12, c[1]=NA.
    @Test void linearModelIncludesZerosDropsOnlyIncompleteCovariates() throws IOException {
        run(header(201) + row("tied",201,i -> i*13%24) + row("zero",201,i -> 0),
                doses(201,i -> new double[]{i/200.0, i%7/6.0, i%11/10.0, i==0 ? Double.NaN : i%13/12.0}));
        var adjusted = result("adjusted");
        assertEquals("gene\tn\tbeta\tse\tp\tstatus", adjusted.get(0));
        String[] fit = adjusted.get(1).split("\t");
        assertEquals("200", fit[1]);
        near(-0.19653806461039341, fit[2]);
        near(1.6999927138439346, fit[3]);
        near(0.90807971504836371, fit[4]);
        assertEquals("OK", fit[5]);
        assertEquals("zero\t200\tNA\tNA\tNA\tCONSTANT", adjusted.get(2));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("missing covariates")));
    }

    @Test void noInferenceForCollinearOrTooSmallModels() throws IOException {
        for (int n : new int[]{5,60}) {
            run(header(n)+row("a",n,i -> i%3),
                    doses(n,i -> new double[]{i/60.0, i/60.0, i%3/3.0, i%7/7.0}));
            String status = n==5 ? "INSUFFICIENT_DF" : "RANK_DEFICIENT";
            assertEquals("a\t"+n+"\tNA\tNA\tNA\t"+status, result("adjusted").get(1));
            assertTrue(warnings.stream().anyMatch(s -> s.contains(status)));
        }
    }

    @Test void rejectsInvalidOrAmbiguousMatricesIncludingExcludedColumns() {
        var cells = doses(1,i -> new double[]{0.1});
        String valid = "gene\tc0\ng1\t0\n";
        for (String matrix : List.of("", "gene\tc0\n", valid+"g1\t0\n", "gene\tc1\ng\t1\n",
                "gene\tc0\tc0\ng\t0\t0\n", "id\tc0\ng\t1\n", "gene\tc0\tother\ng\t1\tNA\n",
                valid+"g2\n", valid+"g2\t\n", valid+"\t1\n", valid+"g2\t-1\n", valid+"g2\t1e-9999\n",
                valid+"g2\tNaN\n", valid+"g2\tInfinity\n", valid+"g2\t1f\n", valid+"g2\t0\t0\n"))
            assertThrows(IOException.class, () -> run(matrix, cells), matrix);
        for (double[] v : List.of(new double[0], new double[2], new double[]{1.1}, new double[]{Double.NaN},
                new double[]{0,0,0,Double.POSITIVE_INFINITY}))
            assertThrows(IOException.class, () -> run(valid, Map.of("c0", v)));
    }
}
