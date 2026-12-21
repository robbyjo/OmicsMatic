/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QqmanCliTest {
    @TempDir Path tmp;
    private int sequence;
    private static final String PLINK = "CHR\tSNP\tBP\tP\n";
    private static final String R049 = "chromosome\tposition\teffect_allele\tnon-effect_allele\tsample_size\t"
            + "effect_allele_frequency\teffect_size\tstandard_error\tp_value\n";

    private Path input(String text) throws IOException {
        return Files.writeString(tmp.resolve("input-" + ++sequence + ".tsv"), text);
    }

    private Path run(int expected, String op, Path input, String... options) throws IOException {
        var dest = tmp.resolve("result-" + ++sequence);
        var args = new ArrayList<>(List.of(op, "--input", input.toString(), "--out", dest.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = QqmanCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, () -> args + " " + log.toString(StandardCharsets.UTF_8));
        }
        assertFalse(Files.exists(dest.resolve("work")));
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(dest)) {
                assertFalse(files.anyMatch(f -> f.toString().endsWith(".tsv") || f.toString().endsWith(".png")));
            }
        } else if (op.equals("plot")) {
            assertTrue(Files.isRegularFile(dest.resolve("summary.tsv")));
        }
        return dest;
    }

    private static List<String[]> table(Path dir, String name, String header, int count) throws IOException {
        var lines = Files.readAllLines(dir.resolve(name));
        assertEquals(count + 1, lines.size(), name);
        assertEquals(header, lines.get(0), name);
        var rows = new ArrayList<String[]>();
        for (int i = 1; i < lines.size(); i++) {
            String[] fields = lines.get(i).split("\t", -1);
            assertEquals(header.split("\t").length, fields.length, name + " line " + (i + 1));
            rows.add(fields);
        }
        return rows;
    }

    private static void png(Path dir, String name) throws IOException {
        var image = ImageIO.read(dir.resolve(name).toFile());
        assertNotNull(image, name);
        assertTrue(image.getWidth() >= 400 && image.getHeight() >= 300, name);
        assertTrue(java.util.Arrays.stream(image.getRGB(0, 0, image.getWidth(), image.getHeight(), null,
                0, image.getWidth())).anyMatch(rgb -> rgb != image.getRGB(0, 0)), name + " is blank");
    }

    private static void point(String[] row, int chr, int bp, String snp, double p, long position) {
        assertEquals(chr, Integer.parseInt(row[0]));
        assertEquals(bp, Integer.parseInt(row[1]));
        assertEquals(snp, row[2]);
        assertEquals(p, Double.parseDouble(row[3]));
        assertEquals(position, Double.parseDouble(row[4]), 0);
        assertEquals(-Math.log10(p), Double.parseDouble(row[5]), 1e-12);
    }

    private static void tick(String[] row, int chr, double position, int count) {
        assertEquals(chr, Integer.parseInt(row[0]));
        assertEquals(position, Double.parseDouble(row[1]), 0);
        assertEquals(count, Integer.parseInt(row[2]));
    }

    private static void quantile(String[] row, int rank, double p, double plottingProbability) {
        assertEquals(rank, Integer.parseInt(row[0]));
        assertEquals(p, Double.parseDouble(row[1]));
        assertEquals(-Math.log10(plottingProbability), Double.parseDouble(row[2]), 1e-12);
        assertEquals(-Math.log10(p), Double.parseDouble(row[3]), 1e-12);
    }

    @Test void plotUsesObservedChromosomesAndMedianTicksWithNoGapsBetweenChromosomes() throws IOException {
        var file = input(PLINK + "7\trs7\t3000\t0.5\n3\trsC\t203\t1\n1\trsB\t103\t1e-9\n"
                + "3\trsD\t290\t0.2\n1\trsA\t100\t0.001\n3\trsE\t200\t0.01\n");
        var dir = run(0, "plot", file, "--coordinates", "true");
        png(dir, "manhattan.png");
        png(dir, "qq.png");
        var rows = table(dir, "manhattan.tsv", "CHR\tBP\tSNP\tP\tPOSITION\tLOGP", 6);
        point(rows.get(0), 1, 100, "rsA", .001, 100);
        point(rows.get(1), 1, 103, "rsB", 1e-9, 103);
        point(rows.get(2), 3, 200, "rsE", .01, 104);
        point(rows.get(3), 3, 203, "rsC", 1, 107);
        point(rows.get(4), 3, 290, "rsD", .2, 194);
        point(rows.get(5), 7, 3000, "rs7", .5, 195);
        var ticks = table(dir, "ticks.tsv", "CHR\tPOSITION\tCOUNT", 3);
        tick(ticks.get(0), 1, 101.5, 2);
        tick(ticks.get(1), 3, 107, 3);
        tick(ticks.get(2), 7, 195, 1);
        var qq = table(dir, "qq.tsv", "RANK\tP\tEXPECTED\tOBSERVED", 5);
        double[] sorted = {1e-9, .001, .01, .2, .5};
        for (int i = 0; i < sorted.length; i++)
            quantile(qq.get(i), i + 1, sorted[i], (i + .625) / 5.25);
    }

    @Test void oneChromosomeKeepsRawPositionsAndTiedMarkers() throws IOException {
        var file = input(PLINK + "22\trs9\t5009\t.1\n22\trs2\t5000\t.02\n22\trs1\t5000\t.001\n");
        var dir = run(0, "manhattan", file, "--coordinates", "true");
        png(dir, "manhattan.png");
        assertFalse(Files.exists(dir.resolve("qq.png")));
        assertFalse(Files.exists(dir.resolve("qq.tsv")));
        var rows = table(dir, "manhattan.tsv", "CHR\tBP\tSNP\tP\tPOSITION\tLOGP", 3);
        point(rows.get(0), 22, 5000, "rs2", .02, 5000);
        point(rows.get(1), 22, 5000, "rs1", .001, 5000);
        point(rows.get(2), 22, 5009, "rs9", .1, 5009);
        tick(table(dir, "ticks.tsv", "CHR\tPOSITION\tCOUNT", 1).get(0), 22, 5000, 3);
    }

    @Test void qqFiltersBeforeRankingAndRetainsTies() throws IOException {
        var file = input("P\n.75\nNA\n0\n1\nInf\n0.125\nNaN\n-0.1\n2\n0.125\n");
        var dir = run(0, "qq", file, "--coordinates", "true");
        png(dir, "qq.png");
        assertFalse(Files.exists(dir.resolve("manhattan.png")));
        assertFalse(Files.exists(dir.resolve("manhattan.tsv")));
        assertFalse(Files.readString(dir.resolve("WARNINGS.md")).isBlank());
        var rows = table(dir, "qq.tsv", "RANK\tP\tEXPECTED\tOBSERVED", 3);
        quantile(rows.get(0), 1, .125, .625 / 3.25);
        quantile(rows.get(1), 2, .125, .5);
        quantile(rows.get(2), 3, .75, 2.625 / 3.25);
    }

    @Test void plottingPositionChangesAboveTenRetainedValues() throws IOException {
        for (int n : new int[]{10, 11}) {
            var data = new StringBuilder("P\n1\n");
            for (int i = n; i > 0; i--) data.append(i / 20.0).append('\n');
            var dir = run(0, "qq", input(data.toString()), "--coordinates", "true");
            var rows = table(dir, "qq.tsv", "RANK\tP\tEXPECTED\tOBSERVED", n);
            for (int i = 1; i <= n; i++) {
                double expected = n == 10 ? (i - .375) / 10.25 : (i - .5) / 11;
                quantile(rows.get(i - 1), i, i / 20.0, expected);
            }
        }
    }

    @Test void publishedFormatMapsXAndUsesBothAllelesInTheIdentifier() throws IOException {
        var file = input(R049 + "X\t4000\tG\tC\t2500\t.32\t-.2\t.05\t0.005\n"
                + "2\t105\tA\tT\t2501\t.2\t.1\t.02\t1e-7\n");
        var dir = run(0, "plot", file, "--format", "r049", "--coordinates", "true");
        var rows = table(dir, "manhattan.tsv", "CHR\tBP\tSNP\tP\tPOSITION\tLOGP", 2);
        point(rows.get(0), 2, 105, "2:105:A:T", 1e-7, 105);
        point(rows.get(1), 23, 4000, "23:4000:G:C", .005, 106);
        var qq = table(dir, "qq.tsv", "RANK\tP\tEXPECTED\tOBSERVED", 2);
        quantile(qq.get(0), 1, 1e-7, .625 / 2.25);
        quantile(qq.get(1), 2, .005, 1.625 / 2.25);
    }

    @Test void labelsAndTitleWorkWithCoordinateExportsOffByDefault() throws IOException {
        var file = input(PLINK + "1\trs1\t101\t.55\n2\trs2\t202\t1e-10\n");
        var labels = input("CHR\tBP\tLABEL\n2\t202\tLead variant\n");
        var dir = run(0, "plot", file, "--title", "Discovery GWAS", "--labels", labels.toString());
        png(dir, "manhattan.png");
        png(dir, "qq.png");
        assertTrue(Files.exists(dir.resolve("ticks.tsv")));
        assertFalse(Files.exists(dir.resolve("manhattan.tsv")));
        assertFalse(Files.exists(dir.resolve("qq.tsv")));
    }

    @Test void missingInputSkipsTheRequestedAnalysis() throws IOException {
        run(3, "plot", tmp.resolve("absent.tsv"), "--coordinates", "true");
    }

    @Test void noUsableQqRanksSkipWithoutPublishingPartialPlots() throws IOException {
        run(3, "qq", input("P\n0\n1\nNA\nNaN\nInf\n-1\n1.01\n"), "--coordinates", "true");
        run(3, "plot", input(PLINK + "1\trs1\t1\t1\n2\trs2\t2\t1\n"), "--coordinates", "true");
    }

    @Test void manhattanRejectsZeroAndOutOfRangeProbabilities() throws IOException {
        for (String bad : List.of("0", "1.1", "-0.01")) {
            var file = input(PLINK + "1\trs1\t1\t0.01\n2\trs2\t20\t" + bad + "\n");
            run(2, "manhattan", file, "--coordinates", "true");
            run(2, "plot", file, "--coordinates", "true");
        }
    }

    @Test void plinkChromosomesAndPositionsRequirePositiveNumericValues() throws IOException {
        for (String bad : List.of("X\trs1\t1", "0\trs1\t1", "1\trs1\t0", "1\trs1\t-5", "1\trs1\tbad")) {
            var file = input(PLINK + "1\trs0\t2\t0.03\n" + bad + "\t0.1\n");
            run(2, "manhattan", file);
        }
    }

    @Test void malformedTablesFailWithoutPublishingResults() throws IOException {
        run(2, "plot", input("CHR\tSNP\tBP\n1\trs1\t1\n"));
        run(2, "plot", input(PLINK + "1\trs1\t2\t.5\n1\trs2\t42\n"));
        run(2, "qq", input("P\n.02\nnot-a-number\n"));
    }
}
