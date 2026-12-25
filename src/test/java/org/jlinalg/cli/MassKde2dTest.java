/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Synthetic checks against R 4.6.1 and MASS 7.3-65. The references require no runtime R installation. */
final class MassKde2dTest {
    private static final String GROUPED = """
            Y\tid\thub\tX
            .75\ta1\tA\t-2
            0\tb1\tB\t0
            -2.2\ta2\tA\t-.8
            0\tb2\tB\t0
            1.2\ta3\tA\t.25
            2\tb3\tB\t2
            4.5\ta4\tA\t1.1
            3\tb4\tB\t3
            -.4\ta5\tA\t2.3
            3\tb5\tB\t3
            .1\ta6\tA\t3.5
            3\tb6\tB\t3
            .1\ta7\tA\t3.5
            4\tb7\tB\t4
            """;
    private static final String SINGLE = GROUPED.lines().filter(line -> !line.contains("\tB\t"))
            .collect(java.util.stream.Collectors.joining("\n", "", "\n"));
    @TempDir Path dir;
    private int attempt;

    private Path run(int expected, String data, String... options) throws IOException {
        String name = "run" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("--input", input.toString(), "--out", out.toString(),
                "--x", "X", "--y", "Y"));
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = MassKde2dCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        if (expected != 0) {
            assertFalse(log.toString(UTF_8).isBlank());
            for (String file : List.of("grid.tsv", "summary.tsv", "points.tsv"))
                assertFalse(Files.exists(out.resolve(file)), file);
        }
        return out;
    }

    private static List<CSVRecord> read(Path out, String name) throws IOException {
        try (var reader = Files.newBufferedReader(out.resolve(name + ".tsv"));
             var parser = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            return parser.getRecords();
        }
    }

    private static CSVRecord summary(Path out, String group) throws IOException {
        var matches = read(out, "summary").stream().filter(r -> group.equals(r.get("group"))).toList();
        assertEquals(1, matches.size(), group);
        return matches.get(0);
    }

    private static void check(CSVRecord r, String field, double expected) {
        assertEquals(expected, Double.parseDouble(r.get(field)), 2e-12, field);
    }

    @Test void asymmetricGridMatchesColumnMajorMassValuesWithSuppliedBandwidths() throws IOException {
        // kde2d(x, y, n=c(8,11), h=c(4,8), lims=c(-3,4,-3,5))
        Path out = run(0, SINGLE, "--n", "8,11", "--h", "4,8", "--lims", "-3,4,-3,5");
        var s = summary(out, "all");
        check(s, "points", 7);
        check(s, "nx", 8);
        check(s, "ny", 11);
        check(s, "hx", 4);
        check(s, "hy", 8);
        check(s, "sigma_x", 1);
        check(s, "sigma_y", 2);
        var grid = read(out, "grid");
        assertEquals(88, grid.size());
        double sum = 0;
        for (int i = 0; i < grid.size(); i++) {
            var r = grid.get(i);
            assertEquals("all", r.get("group"));
            check(r, "ix", 1 + i % 8);
            check(r, "iy", 1 + i / 8);
            check(r, "x", -3 + i % 8);
            check(r, "y", -3 + .8 * (i / 8));
            sum += Double.parseDouble(r.get("density"));
        }
        check(grid.get(0), "density", .0021284163569810313);
        check(grid.get(1), "density", .0071684632080861151);
        check(grid.get(8), "density", .0033478716859188453);
        check(grid.get(7 * 8 + 3), "density", .0143288060836208302);
        check(grid.get(87), "density", .0012337829748742836);
        assertEquals(1.0430378943406244, sum, 2e-12);
        assertFalse(Files.exists(out.resolve("points.tsv")));
    }

    @Test void automaticBandwidthUsesSeparateRobustScalesAndPreservesRepeatedPoints() throws IOException {
        // MASS::bandwidth.nrd uses the sample standard deviation for X and the scaled IQR for Y here.
        Path out = run(0, SINGLE, "--id", "id");
        var s = summary(out, "all");
        check(s, "points", 7);
        check(s, "nx", 25);
        check(s, "ny", 25);
        check(s, "xmin", -2);
        check(s, "xmax", 3.5);
        check(s, "ymin", -2.2);
        check(s, "ymax", 4.5);
        check(s, "hx", 6.0833246943970067);
        check(s, "hy", 2.4120925797912642);
        check(s, "sigma_x", 6.0833246943970067 / 4);
        check(s, "sigma_y", 2.4120925797912642 / 4);
        var grid = read(out, "grid");
        assertEquals(625, grid.size());
        check(grid.get(0), "density", .0181654197911820282);
        check(grid.get(1), "density", .0202300461601541276);
        check(grid.get(25), "density", .0163351273427726346);
        check(grid.get(624), "density", .0071373076546767961);
        assertFalse(Files.exists(out.resolve("points.tsv")));
    }

    @Test void scalarOptionsApplyToBothAxes() throws IOException {
        Path out = run(0, SINGLE, "--h", "4", "--n", "7");
        var s = summary(out, "all");
        check(s, "nx", 7);
        check(s, "ny", 7);
        check(s, "sigma_x", 1);
        check(s, "sigma_y", 1);
        assertEquals(49, read(out, "grid").size());
    }

    private static List<CSVRecord> groupedPoints(Path out) throws IOException {
        assertEquals(2, read(out, "summary").size());
        for (String group : List.of("A", "B")) {
            var s = summary(out, group);
            check(s, "points", 7);
            check(s, "nx", 100);
            check(s, "ny", 100);
        }
        var points = read(out, "points");
        assertEquals(14, points.size());
        var source = GROUPED.lines().skip(1).toList();
        for (int i = 0; i < points.size(); i++) {
            var r = points.get(i);
            String[] fields = source.get(i).split("\t");
            check(r, "row", i + 1);
            assertEquals(fields[1], r.get("id"));
            assertEquals(fields[2], r.get("group"));
            check(r, "x", Double.parseDouble(fields[3]));
            check(r, "y", Double.parseDouble(fields[0]));
        }
        return points;
    }

    @Test void displayUsesNearestGridDensityAndIncludesTiedLowerTail() throws IOException {
        // Per group, sample kde2d(n=100) at the nearest x and y indices, then quantile(d, .15, type=7).
        Path out = run(0, GROUPED, "--id", "id", "--group", "hub", "--profile", "display", "--assign", "nearest");
        var points = groupedPoints(out);
        check(summary(out, "A"), "cutoff", .024823448268610042);
        check(summary(out, "A"), "selected", 6);
        check(points.get(0), "density", .031366029289289540);
        check(points.get(2), "density", .024827043580674488);
        check(points.get(6), "density", .024791090460030033);
        // Two identical B points tie at the 15th percentile. Both pass.
        check(summary(out, "B"), "cutoff", .040199423313135238);
        check(points.get(1), "density", .040199423313135238);
        check(points.get(3), "density", .040199423313135238);
        check(summary(out, "B"), "selected", 7);
        for (var r : points)
            assertEquals(r.get("id").equals("a4") ? "false" : "true", r.get("selected"));
    }

    @Test void coreInterpolatesBilinearlyAndExcludesTiedUpperTail() throws IOException {
        // Apply R approx() successively along x and y, then quantile(d, .80, type=7).
        Path out = run(0, GROUPED, "--id", "id", "--group", "hub", "--profile", "core", "--assign", "bilinear");
        var points = groupedPoints(out);
        check(summary(out, "A"), "cutoff", .060544186734123290);
        check(summary(out, "A"), "selected", 2);
        check(points.get(0), "density", .031146246433311285);
        check(points.get(4), "density", .032297988202970793);
        check(points.get(10), "density", .062954979036494219);
        check(points.get(12), "density", .062954979036494219);
        // Three identical B points tie exactly at the 80th percentile. None passes.
        check(summary(out, "B"), "cutoff", .075923913060634882);
        check(points.get(7), "density", .075923913060634882);
        check(summary(out, "B"), "selected", 0);
        for (var r : points)
            assertEquals(List.of("a6", "a7").contains(r.get("id")) ? "true" : "false", r.get("selected"));
    }

    @Test void malformedCoordinatesAndIdsFailAndUnavailableInputSkips() throws IOException {
        run(3, null);
        run(2, SINGLE.replace("\ta7\t", "\ta6\t"), "--id", "id");
        run(2, SINGLE.replace("\tX\n", "\tother\n"));
        for (String bad : List.of("NaN", "NA", "Infinity", "-Infinity", "oops"))
            run(2, SINGLE.replace(".75\ta1", bad + "\ta1"));
        run(2, SINGLE.replace("\t-2\n", "\tNaN\n"));
    }

    @Test void rejectsZeroRobustSpreadAndInvalidGridArguments() throws IOException {
        // The X range is positive but both sample quartiles are zero.
        String flat = "X\tY\n0\t0\n0\t1\n0\t2\n0\t3\n1\t4\n";
        run(2, flat);
        run(0, flat, "--h", "4");
        run(2, SINGLE, "--h", "4,0");
        run(2, SINGLE, "--h", "-1");
        run(2, SINGLE, "--n", "8,0");
        run(2, SINGLE, "--lims", "3,-3,-2,5");
        run(2, SINGLE, "--lims", "-3,4,5,5");
    }

    @Test void profilesRequireExplicitAssignmentAndFixedGridDefaults() throws IOException {
        run(2, SINGLE, "--assign", "nearest");
        run(2, GROUPED, "--profile", "core", "--assign", "bilinear");
        run(2, GROUPED, "--profile", "display", "--group", "hub");
        run(2, GROUPED, "--profile", "display", "--group", "hub", "--assign", "unknown");
        run(2, GROUPED, "--profile", "core", "--group", "hub", "--assign", "nearest", "--h", "4");
        run(2, GROUPED, "--profile", "core", "--group", "hub", "--assign", "nearest", "--n", "25");
        run(2, GROUPED, "--profile", "core", "--group", "hub", "--assign", "nearest", "--lims", "-3,4,-3,5");
    }
}
