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

final class PredixcanCliTest {
    @TempDir Path dir;
    private Path model, dosage, samples;
    private static final String PAIRS = "F2\tI1\nF1\tI1\nF1\tI2\n";
    private static final String DIRECT = "1 rs1 101 A G 0.5 0.25 1 2\n";
    private static final String PALINDROME = "1 rs5 105 A T 0.5 2 0.25 1\n";
    private static final String INCOMPATIBLE = "1 rs6 106 A G 0.5 1 1 1\n";
    private static final String DATA = DIRECT + """
            1 rs2 102 G A 0.5 0.75 0 2
            1 rs3 103 T C 0.5 1.5 0 1
            1 rs4 104 C T 0.5 0 1 0.5
            """ + PALINDROME + INCOMPATIBLE;

    @BeforeEach void inputs() throws Exception {
        samples = Files.writeString(dir.resolve("pairs.tsv"), PAIRS);
        dosage = Files.writeString(dir.resolve("dosage.txt"), DATA);
        model = dir.resolve("model.db");
        Class.forName("org.sqlite.JDBC");
        try (var connection = DriverManager.getConnection("jdbc:sqlite:" + model);
             var sql = connection.createStatement()) {
            sql.execute("CREATE TABLE weights(rsid TEXT, gene TEXT, weight REAL, ref_allele TEXT, eff_allele TEXT, varID TEXT)");
            sql.execute("""
                    INSERT INTO weights VALUES
                    ('rs1','G1',1,'A','G','v101'),
                    ('rs2','G1',2,'A','G','v102'),
                    ('rs3','G1',-0.5,'A','G','v103'),
                    ('rs4','G1',0.25,'A','G','v104'),
                    ('rs3','G2',2,'A','G','v103'),
                    ('rs5','G2',-1,'A','T','v105'),
                    ('rs6','G2',100,'A','C','v106'),
                    ('rs7','G3',1,'C','T','v107')
                    """);
            sql.execute("""
                    CREATE TABLE extra(gene TEXT, genename TEXT, "n.snps.in.model" INTEGER,
                        "pred.perf.R2" REAL, "pred.perf.pval" REAL, "pred.perf.qval" REAL)
                    """);
            sql.execute("""
                    INSERT INTO extra VALUES ('G1','First',4,0.2,0.01,0.02),
                        ('G2','Second',3,0.2,0.01,0.02), ('G3','Absent',1,0.2,0.01,0.02)
                    """);
        }
    }

    private Path run(String name, int expected, String... options) throws Exception {
        Path output = dir.resolve(name);
        var args = new ArrayList<>(List.of("--model", model.toString(), "--dosage", dosage.toString(),
                "--samples", samples.toString(), "--out", output.toString()));
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = PredixcanCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, name + "\n" + log.toString(UTF_8));
        }
        assertFalse(Files.exists(output.resolve("work")));
        if (expected != 0) {
            String tag = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(tag), log.toString(UTF_8));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(tag), name);
            assertFalse(Files.exists(output.resolve("predictions.tsv")));
            assertFalse(Files.exists(output.resolve("coverage.tsv")));
        }
        return output;
    }

    private static void predictions(Path output, double[] first, double[] second) throws Exception {
        var lines = Files.readAllLines(output.resolve("predictions.tsv"));
        assertEquals(4, lines.size());
        var header = List.of(lines.get(0).split("\t", -1));
        assertEquals(List.of("FID", "IID"), header.subList(0, 2));
        assertEquals(4, header.size());
        assertEquals(Set.of("G1", "G2"), Set.copyOf(header.subList(2, 4)));
        var pairs = PAIRS.lines().toList();
        for (int i = 0; i < pairs.size(); i++) {
            String[] row = lines.get(i + 1).split("\t", -1);
            assertEquals(header.size(), row.length);
            assertEquals(pairs.get(i), row[0] + "\t" + row[1]);
            String g1 = row[header.indexOf("G1")];
            if (Double.isNaN(first[i])) assertEquals("NA", g1);
            else assertEquals(first[i], Double.parseDouble(g1), 1e-12);
            assertEquals(second[i], Double.parseDouble(row[header.indexOf("G2")]), 1e-12);
        }
    }

    private static void coverage(Path output, int usedByG2) throws Exception {
        var lines = Files.readAllLines(output.resolve("coverage.tsv"));
        var header = List.of(lines.get(0).split("\t", -1));
        assertTrue(header.containsAll(List.of("gene", "model_variants", "used_variants", "status")));
        var actual = new HashMap<String, List<String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] row = line.split("\t", -1);
            assertEquals(header.size(), row.length);
            assertNull(actual.put(row[header.indexOf("gene")], List.of(row[header.indexOf("model_variants")],
                    row[header.indexOf("used_variants")], row[header.indexOf("status")])));
        }
        assertEquals(Map.of("G1", List.of("4", "4", "FULL"),
                "G2", List.of("3", Integer.toString(usedByG2), "PARTIAL"),
                "G3", List.of("1", "0", "NO_OVERLAP")), actual);
    }

    @Test void allFourOrientationsAndSharedVariantPreserveSampleOrder() throws Exception {
        byte[] before = Files.readAllBytes(model);
        Path out = run("direct", 0);
        // For the first sample G1 = 0.25 + 2(2 - 0.75) - 0.5(1.5) + 0.25(2 - 0).
        predictions(out, new double[]{2.5, 5.25, 1.875}, new double[]{1, -0.25, 1});
        coverage(out, 2);
        assertArrayEquals(before, Files.readAllBytes(model));
    }

    @Test void explicitKeyAndGzipRespectPalindromicExclusion() throws Exception {
        dosage = dir.resolve("dosage.txt.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(dosage))) {
            gzip.write(DATA.replace(" rs", " v10").getBytes(UTF_8));
        }
        run("default-key", 3);
        Path out = run("alternate-key", 0, "--key", "varID", "--skip-palindromic", "true");
        predictions(out, new double[]{2.5, 5.25, 1.875}, new double[]{3, 0, 2});
        coverage(out, 1);
    }

    @Test void missingSwappedDosageAffectsOnlyItsSampleAndGene() throws Exception {
        Files.writeString(dosage, DATA.replace("0.75", "NaN"));
        Path out = run("nan", 0);
        predictions(out, new double[]{Double.NaN, 5.25, 1.875}, new double[]{1, -0.25, 1});
        coverage(out, 2);
    }

    @Test void missingInputsAndNoUsableOverlapAreSkips() throws Exception {
        Files.writeString(dosage, PALINDROME + INCOMPATIBLE);
        run("none", 3, "--skip-palindromic", "true");
        dosage = dir.resolve("missing.txt");
        run("missing", 3);
        assertFalse(Files.exists(dosage));
    }

    @Test void duplicateMatchedVariantAndInvalidDosagesFailWithoutPartialProducts() throws Exception {
        Files.writeString(dosage, DATA + DIRECT);
        run("duplicate", 2);
        for (String bad : List.of("-0.01", "2.01")) {
            Files.writeString(dosage, DIRECT.replace("0.25", bad));
            run("range" + bad, 2);
        }
        Files.writeString(dosage, DIRECT.replace(" 1 2\n", " 1\n"));
        run("short-dosage", 2);
    }

    @Test void invalidKeyAndMalformedOrRepeatedSamplePairsFail() throws Exception {
        run("bad-key", 2, "--key", "missing_column");
        Files.writeString(samples, "F2\tI1\nF1\tI1\nF2\tI1\n");
        run("repeated-pair", 2);
        Files.writeString(samples, "F2\tI1\nF1\tI1\textra\nF1\tI2\n");
        run("sample-width", 2);
    }
}
