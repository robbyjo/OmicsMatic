/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkModelFisherTest {
    @TempDir Path dir;
    private int attempt;
    private static final String TABLE = "id\tmodel\tcase_a1\tcase_a2\tcontrol_a1\tcontrol_a2\n";
    private static final String P097 = "P097.1\tDOM\t25\t384\t838\t13\n";
    private static final String[] RESULTS = ("trait chr snp bp a1 a2 case_11 case_12 case_22 "
            + "control_11 control_12 control_22 dom_p rec_p model p log_p").split(" ");

    private Path run(int expected, String... options) {
        Path out = dir.resolve("result-" + ++attempt);
        var args = new ArrayList<>(List.of("--task", "model-fisher", "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int status = PlinkToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, status, () -> args + "\n" + bytes.toString(UTF_8));
        }
        if (expected != 0) {
            String log = bytes.toString(UTF_8);
            assertTrue(log.contains(expected == 3 ? "SKIP3" : "FAIL2"), log);
            assertFalse(Files.exists(out.resolve("results.tsv")));
            assertFalse(Files.exists(out.resolve("tables.tsv")));
        }
        return out;
    }

    private static Map<String, Map<String, String>> rows(Path path, String key, String... columns)
            throws IOException {
        var result = new LinkedHashMap<String, Map<String, String>>();
        try (var table = PhmTables.open(path, columns)) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                assertNull(result.put(row.get(key), row.toMap()), row.get(key));
            }
        }
        return result;
    }

    private static void probability(Map<String, String> row, String model, double expected) {
        assertEquals(model, row.get("model"));
        // Relative tolerance is essential for the published P097 tail probability.
        assertEquals(expected, Double.parseDouble(row.get("p")), expected * 1e-10);
        assertEquals(Math.log(expected), Double.parseDouble(row.get("log_p")), 1e-10);
    }

    private static void counts(Map<String, String> row, int... expected) {
        int[] actual = List.of("case_11", "case_12", "case_22", "control_11", "control_12", "control_22")
                .stream().mapToInt(k -> Integer.parseInt(row.get(k))).toArray();
        assertArrayEquals(expected, actual, row.toString());
    }

    @Test void publishedP097TailAndTwoSidedAsymmetricTable() throws IOException {
        Path input = Files.writeString(dir.resolve("published.tsv"),
                TABLE + P097 + "asymmetric\tREC\t1\t9\t11\t3\n");
        Path out = run(0, "--tables", input.toString());
        var data = rows(out.resolve("tables.tsv"), "id", "id", "model", "p", "log_p");
        assertEquals(Set.of("P097.1", "asymmetric"), data.keySet());
        probability(data.get("P097.1"), "DOM", 4.777874969864532e-272);
        probability(data.get("asymmetric"), "REC", 0.0027594561852200836);
    }

    /** Writes SNP-major BED using A1 copy counts, with -1 for a genotype no-call. */
    private String dataset(String fam, String bim, int[]... variants) throws IOException {
        String prefix = dir.resolve("synthetic").toString();
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(Path.of(prefix + ".bim"), bim);
        var bed = new ByteArrayOutputStream();
        bed.write(0x6c);
        bed.write(0x1b);
        bed.write(1);
        for (int[] variant : variants) {
            assertEquals(fam.lines().count(), variant.length);
            for (int i = 0; i < variant.length; i += 4) {
                int packed = 0;
                for (int j = 0; j < 4 && i + j < variant.length; j++) {
                    int code = switch (variant[i + j]) {
                        case 2 -> 0;
                        case -1 -> 1;
                        case 1 -> 2;
                        case 0 -> 3;
                        default -> throw new AssertionError();
                    };
                    packed |= code << (2 * j);
                }
                bed.write(packed);
            }
        }
        Files.write(Path.of(prefix + ".bed"), bed.toByteArray());
        return prefix;
    }

    private String family() throws IOException {
        StringBuilder fam = new StringBuilder();
        for (int i = 1; i <= 12; i++)
            fam.append("F I").append(i).append(" 0 0 ").append(i == 7 ? 2 : 1)
                    .append(i <= 6 ? " 2\n" : " 1\n");
        // The two children would put A below 50% and C above 50% if included in frequency estimates.
        fam.append("F child1 I5 I7 1 0\nF child2 I5 I7 2 -9\n")
                .append("F unknownSex 0 0 0 1\nF noCall 0 0 1 2\n");
        return dataset(fam.toString(), "1 rsFlip 0 101 A G\n22 rsHalf 0 202 C T\n",
                new int[]{2,2,2,2,1,1, 1,1,1,0,0,0, 0,0,1,-1},
                new int[]{2,2,2,2,2,0, 2,0,0,0,0,0, 2,2,1,-1});
    }

    @Test void founderMinorAlleleOrderFlipsOnlyAboveHalfAndSwapsTheModels() throws IOException {
        String prefix = family();
        var data = rows(run(0, "--bfile", prefix).resolve("results.tsv"), "snp", RESULTS);
        assertEquals(Set.of("rsFlip", "rsHalf"), data.keySet());
        var flipped = data.get("rsFlip");
        assertEquals("1", flipped.get("chr"));
        assertEquals("101", flipped.get("bp"));
        assertEquals("G", flipped.get("a1"));
        assertEquals("A", flipped.get("a2"));
        counts(flipped, 0, 2, 4, 3, 3, 0);
        assertEquals(2.0 / 33, Double.parseDouble(flipped.get("dom_p")), 1e-12);
        assertEquals(2.0 / 11, Double.parseDouble(flipped.get("rec_p")), 1e-12);
        probability(flipped, "DOM", 2.0 / 33);

        var half = data.get("rsHalf");
        assertEquals("C", half.get("a1"));
        assertEquals("T", half.get("a2"));
        counts(half, 5, 0, 1, 1, 0, 5);
        probability(half, "TIE", 37.0 / 462);

        var kept = rows(run(0, "--bfile", prefix, "--keep-allele-order", "true")
                .resolve("results.tsv"), "snp", RESULTS).get("rsFlip");
        assertEquals("A", kept.get("a1"));
        assertEquals("G", kept.get("a2"));
        counts(kept, 4, 2, 0, 0, 3, 3);
        assertEquals(2.0 / 11, Double.parseDouble(kept.get("dom_p")), 1e-12);
        assertEquals(2.0 / 33, Double.parseDouble(kept.get("rec_p")), 1e-12);
        probability(kept, "REC", 2.0 / 33);
    }

    private String cohort() throws IOException {
        StringBuilder fam = new StringBuilder();
        int[] copies = new int[20];
        for (int i = 0; i < 20; i++) {
            // Shared IIDs across families, with FAM status opposite to P001|run1.
            fam.append(i < 10 ? "A" : "B").append(" I").append(i % 10)
                    .append(i < 10 ? " 0 0 1 1\n" : " 0 0 2 2\n");
            copies[i] = i < 5 ? 2 : i < 15 ? 1 : 0;
        }
        return dataset(fam.toString(), "2 rsMissing 0 100 A C\n", copies);
    }

    private static String missingness() {
        StringBuilder text = new StringBuilder("FID\tIID\tP001|run1\tP001|run2\tP090|run1"
                + "\tP095|run1\tP000|run1\tP100|run1\n");
        for (int i = 19; i >= 0; i--)
            text.append(i < 10 ? "A" : "B").append("\tI").append(i % 10)
                    .append(i < 10 ? "\t1\t0" : "\t0\t1")
                    .append(i < 18 ? "\t1" : "\t0").append(i < 19 ? "\t1" : "\t0")
                    .append("\t0\t1\n");
        return text.toString();
    }

    @Test void missingnessUsesBothSampleIdsOverridesFamAndExcludesConstantsAndAtLeast95Percent()
            throws IOException {
        String prefix = cohort();
        Path input = Files.writeString(dir.resolve("traits.tsv"), missingness());
        Path out = run(0, "--bfile", prefix, "--missingness", input.toString());
        var traits = rows(out.resolve("results.tsv"), "trait", RESULTS);
        assertEquals(Set.of("P001|run1", "P001|run2", "P090|run1"), traits.keySet());
        counts(traits.get("P001|run1"), 5, 5, 0, 0, 5, 5);
        counts(traits.get("P001|run2"), 0, 5, 5, 5, 5, 0);
        counts(traits.get("P090|run1"), 5, 10, 3, 0, 0, 2);
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void missingnessRejectsMissingForeignOrRepeatedSamplesAndInvalidValues() throws IOException {
        String prefix = cohort();
        String good = missingness();
        String last = good.substring(good.lastIndexOf('\n', good.length() - 2) + 1);
        for (String bad : List.of(good.substring(0, good.length() - last.length()),
                good + last, good + last.replace("A\tI0", "Z\tI0"),
                good.replace("A\tI0", "Z\tI0"),
                good.replace("A\tI0\t1", "A\tI0\t2"),
                good.replace("A\tI0\t1", "A\tI0\tNA"))) {
            Path input = Files.writeString(dir.resolve("bad-traits.tsv"), bad);
            run(2, "--bfile", prefix, "--missingness", input.toString());
        }
    }

    @Test void invalidTablesAndIncompatibleInputsFailWithoutPublishing() throws IOException {
        Path input = dir.resolve("counts.tsv");
        for (String bad : List.of(TABLE.replace("case_a1", "ca") + P097,
                TABLE + P097.replace("DOM", "ADD"),
                TABLE + P097.replace("25", "-1"),
                TABLE + P097.replace("384", "0.5"),
                TABLE + P097 + "bad\tREC\t1\t2\t3\n")) {
            Files.writeString(input, bad);
            run(2, "--tables", input.toString());
        }
        Files.writeString(input, TABLE + P097);
        run(2, "--bfile", family(), "--tables", input.toString());
        run(2, "--tables", input.toString(), "--missingness", input.toString());
        run(2, "--tables", input.toString(), "--unsupported", "true");
    }

    @Test void missingFilesAreSkippedWithoutResults() throws IOException {
        String absent = dir.resolve("absent").toString();
        run(3, "--tables", absent);
        run(3, "--bfile", absent);
        run(3, "--bfile", cohort(), "--missingness", absent);
    }
}
