/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.DriverManager;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PredixcanVcfTest {
    @TempDir Path dir;
    private Path model;
    private int counter;
    private static final List<String> SAMPLES = List.of("Z_3", "A_1", "M_2");
    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "##contig=<ID=1>\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
            + "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Alternate allele dosage\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + String.join("\t", SAMPLES) + "\n";
    private static final String FIRST = "1\t101\trsA\tA\tG\t.\tPASS\t.\tGT\t0/0\t0|1\t1/1\n";
    private static final String SWAP = "1\t102\trsB\tT\tC\t.\tPASS\t.\tGT\t0/0\t1|0\t1/1\n";
    private static final String PAL = "1\t103\trsC\tA\tT\t.\tPASS\t.\tGT\t1|0\t0/0\t1/1\n";

    @BeforeEach void syntheticWeights() throws Exception {
        model = dir.resolve("predict.db");
        Class.forName("org.sqlite.JDBC");
        try (var db = DriverManager.getConnection("jdbc:sqlite:" + model);
             var sql = db.createStatement()) {
            sql.execute("""
                    CREATE TABLE weights(rsid TEXT, gene TEXT, weight REAL, ref_allele TEXT,
                                         eff_allele TEXT, varID TEXT)
                    """);
            sql.execute("""
                    INSERT INTO weights VALUES
                    ('rsA','GA', 1.5,'A','G','chr1_101_A_G_b38'),
                    ('rsB','GA',-0.5,'C','T','chr1_102_C_T_b38'),
                    ('rsC','GB',0.25,'A','T','chr1_103_A_T_b38'),
                    ('rsD','GB',   2,'G','T','chr1_104_G_T_b38'),
                    ('rsE','GC',   1,'G','T','chr2_105_G_T_b38')
                    """);
            sql.execute("""
                    CREATE TABLE extra(gene TEXT, genename TEXT, "n.snps.in.model" INTEGER,
                        "pred.perf.R2" REAL, "pred.perf.pval" REAL, "pred.perf.qval" REAL)
                    """);
            sql.execute("""
                    INSERT INTO extra VALUES ('GA','Alpha',2,0.2,0.01,0.02),
                        ('GB','Beta',2,0.1,0.03,0.04), ('GC','Absent',1,0.2,0.01,0.02)
                    """);
        }
    }

    private Path run(int expected, String mode, boolean compressed, String variants, String... options)
            throws Exception {
        String name = "case" + (++counter);
        Path vcf = dir.resolve(name + (compressed ? ".vcf.gz" : ".vcf"));
        if (compressed) {
            try (var gzip = new GZIPOutputStream(Files.newOutputStream(vcf))) {
                gzip.write((HEADER + variants).getBytes(UTF_8));
            }
        } else Files.writeString(vcf, HEADER + variants);
        Path output = dir.resolve(name);
        var args = new ArrayList<>(List.of("--model", model.toString(), "--vcf", vcf.toString(),
                "--mode", mode, "--out", output.toString()));
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int code = PredixcanCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, log.toString(UTF_8));
        }
        assertFalse(Files.exists(output.resolve("work")));
        if (expected != 0) {
            String tag = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(tag), log.toString(UTF_8));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(tag));
            assertFalse(Files.exists(output.resolve("predictions.tsv")));
            assertFalse(Files.exists(output.resolve("coverage.tsv")));
        }
        return output;
    }

    private static void predictions(Path output, Map<String, double[]> expected) throws Exception {
        var lines = Files.readAllLines(output.resolve("predictions.tsv"));
        assertEquals(SAMPLES.size() + 1, lines.size());
        var header = List.of(lines.get(0).split("\t", -1));
        assertEquals(List.of("FID", "IID"), header.subList(0, 2));
        assertEquals(2 + expected.size(), header.size());
        assertEquals(expected.keySet(), Set.copyOf(header.subList(2, header.size())));
        for (int i = 0; i < SAMPLES.size(); i++) {
            String[] cells = lines.get(i + 1).split("\t", -1);
            assertEquals(header.size(), cells.length);
            assertEquals(SAMPLES.get(i), cells[0]);
            assertEquals(SAMPLES.get(i), cells[1]);
            for (var gene : expected.entrySet()) {
                String value = cells[header.indexOf(gene.getKey())];
                double target = gene.getValue()[i];
                if (Double.isNaN(target)) assertEquals("NA", value);
                else assertEquals(target, Double.parseDouble(value), 1e-12);
            }
        }
    }

    private static void coverage(Path output, String first, String second) throws Exception {
        var lines = Files.readAllLines(output.resolve("coverage.tsv"));
        var header = List.of(lines.get(0).split("\t", -1));
        var actual = new HashMap<String, String>();
        for (var line : lines.subList(1, lines.size())) {
            String[] row = line.split("\t", -1);
            assertNull(actual.put(row[header.indexOf("gene")], row[header.indexOf("status")]));
        }
        assertEquals(Map.of("GA", first, "GB", second, "GC", "NO_OVERLAP"), actual);
    }

    @Test void diploidHardCallsRespectFlipsPhasingAndHeaderOrder() throws Exception {
        Path out = run(0, "gt", false, FIRST + SWAP + PAL);
        // GA = 1.5 * ALT(101) - 0.5 * (2 - ALT(102)).
        predictions(out, Map.of("GA", new double[]{-1, 1, 3}, "GB", new double[]{0.25, 0, 0.5}));
        coverage(out, "FULL", "PARTIAL");
    }

    @Test void absentAndPartialGtCountOnlyObservedAlternateCopiesWithWarning() throws Exception {
        String row = "1\t101\trsA\tA\tG\t.\tPASS\t.\tGT:DP\t./.:0\t0/.:3\t.|1:8\n";
        Path out = run(0, "gt", false, row);
        predictions(out, Map.of("GA", new double[]{0, 0, 1.5}));
        coverage(out, "PARTIAL", "NO_OVERLAP");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("GT"));
    }

    @Test void dsUsesNamedFieldAndPreservesMissingAfterAlleleSwap() throws Exception {
        String rows = "1\t101\trsA\tA\tG\t.\tPASS\t.\tGT:DP:DS\t0/0:4:0.125\t0/0:4:1.5\t0/0:5:1.75\n"
                + "1\t102\trsB\tT\tC\t.\tPASS\t.\tGT:DS\t0/0:0\t1/1:.\t0/1:1.125\n"
                + "1\t103\trsC\tA\tT\t.\tPASS\t.\tGT:DS\t0/0:0.75\t0/0:0.25\t0/0:1.5\n";
        Path out = run(0, "ds", true, rows);
        predictions(out, Map.of("GA", new double[]{-0.8125, Double.NaN, 2.1875},
                "GB", new double[]{0.1875, 0.0625, 0.375}));
        coverage(out, "FULL", "PARTIAL");
    }

    @Test void coordinateMatchingUsesBuildAndAllelesEvenWithUnrelatedVcfIds() throws Exception {
        String rows = "1\t101\tother1\tT\tC\t.\tPASS\t.\tGT\t0/0\t0|1\t1/1\n"
                + "1\t102\tother2\tA\tG\t.\tPASS\t.\tGT\t0/0\t1|0\t1/1\n"
                + "1\t104\tother3\tT\tG\t.\tPASS\t.\tGT\t1/1\t0/1\t0/0\n";
        run(3, "gt", false, rows, "--key", "varID");
        Path out = run(0, "gt", false, rows, "--key", "varID", "--match", "b38");
        // Complement at 101, complemented swap at 102, swap at 104.
        predictions(out, Map.of("GA", new double[]{-1, 1, 3}, "GB", new double[]{0, 2, 4}));
        coverage(out, "FULL", "PARTIAL");
    }

    @Test void literalVarIdAndOptionalPalindromicFilter() throws Exception {
        String rows = FIRST.replace("rsA", "chr1_101_A_G_b38") + PAL.replace("rsC", "chr1_103_A_T_b38");
        run(3, "gt", true, rows);
        Path out = run(0, "gt", true, rows, "--key", "varID", "--skip-palindromic", "true");
        predictions(out, Map.of("GA", new double[]{0, 1.5, 3}));
        coverage(out, "PARTIAL", "NO_OVERLAP");
        run(3, "gt", false, PAL, "--skip-palindromic", "true");
        run(3, "gt", false, FIRST.replace("\tA\tG\t", "\tA\tC\t"));
    }

    @Test void rejectSelectedSecondAlternateAtBuild38EvenWithMissingId() throws Exception {
        String multi = "1\t101\t.\tA\tC,G\t.\tPASS\t.\tGT\t1/2\t0/1\t0/2\n";
        run(2, "gt", false, SWAP + multi, "--key", "varID", "--match", "b38");
    }

    @Test void missingLiteralIdCannotMatchADotInTheModel() throws Exception {
        try (var db = DriverManager.getConnection("jdbc:sqlite:" + model);
             var sql = db.createStatement()) {
            sql.execute("UPDATE weights SET rsid='.' WHERE rsid='rsA'");
        }
        var out = run(0, "gt", false, FIRST.replace("rsA", ".") + SWAP);
        predictions(out, Map.of("GA", new double[]{-1, -0.5, 0}));
        coverage(out, "PARTIAL", "NO_OVERLAP");
    }

    @Test void malformedMatchedCallsAndMultiallelicRowsLeaveNoPredictions() throws Exception {
        for (String bad : List.of("0/2", "A|1", "0/1/1"))
            run(2, "gt", false, SWAP + FIRST.replace("0|1", bad));
        run(2, "gt", false, SWAP + FIRST.replace("\tA\tG\t", "\tA\tG,T\t"));
    }
}
