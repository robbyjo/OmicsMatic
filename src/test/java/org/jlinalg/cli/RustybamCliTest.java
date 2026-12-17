/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

/** Coordinate-only fixtures. Query coordinates increase on the original forward axis. */
class RustybamCliTest {
    @TempDir Path root;
    private static final String MAPPINGS = "bed_row\tid\tpaf_row\tquery\tquery_length\tquery_start\tquery_end\tstrand"
            + "\ttarget\ttarget_length\ttarget_start\ttarget_end\taligned_pairs\tblock_length\tmapq\tcigar";
    private static final String REQUESTS = "bed_row\tid\ttarget\tstart\tend\toverlaps\tmappings\tstatus";
    private static final String BED = "chr7\t102\t108\tsite\n";
    private static final String SIMPLE = "hap1\t500\t20\t30\t+\tchr7\t1000\t100\t110\t10\t10\t60\tcg:Z:10M\n";
    // Target [100,103) matches, insertion at 103, two mismatches, deletion [105,108), four matches.
    private static final String GAPPED = "hap1\t500\t20\t31\t+\tchr7\t1000\t100\t112\t7\t14\t60\tcg:Z:3=2I2X3D4M\n";

    private void write(Path file, String text) throws IOException {
        if (text == null) return;
        if (file.toString().endsWith(".gz")) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(file))) {
                stream.write(text.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(file, text);
    }

    private Path scan(int expected, String bed, String paf, boolean compressed) throws IOException {
        String suffix = compressed ? ".gz" : "";
        Path intervals = root.resolve("target sites.bed" + suffix);
        Path alignments = root.resolve("panel.paf" + suffix);
        Path result = root.resolve("lift result");
        write(intervals, bed);
        write(alignments, paf);
        byte[] originalBed = bed == null ? null : Files.readAllBytes(intervals);
        byte[] originalPaf = paf == null ? null : Files.readAllBytes(alignments);
        String[] args = {"liftover", "--bed", intervals.toString(), "--paf", alignments.toString(),
                         "--out", result.toString()};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, RustybamCli.run(args, stream, stream), () -> log.toString(StandardCharsets.UTF_8));
        }
        if (originalBed != null) assertArrayEquals(originalBed, Files.readAllBytes(intervals));
        if (originalPaf != null) assertArrayEquals(originalPaf, Files.readAllBytes(alignments));
        String warnings = Files.readString(result.resolve("WARNINGS.md"));
        String status = Files.readString(result.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        if (expected == 0) {
            assertEquals(MAPPINGS, Files.readAllLines(result.resolve("mappings.tsv")).get(0));
            assertEquals(REQUESTS, Files.readAllLines(result.resolve("requests.tsv")).get(0));
            assertTrue(Files.isRegularFile(result.resolve("manifest.yaml")));
        } else {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(warnings.contains(code), warnings);
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(code));
            assertFalse(Files.exists(result.resolve("mappings.tsv")));
            assertFalse(Files.exists(result.resolve("requests.tsv")));
        }
        return result;
    }

    private Path scan(int expected, String bed, String paf) throws IOException {
        return scan(expected, bed, paf, false);
    }

    private static List<String> data(Path result, String name) throws IOException {
        return Files.readAllLines(result.resolve(name + ".tsv")).stream().skip(1).toList();
    }

    private static String strand(String paf, String value) {
        return paf.replace("\t+\t", "\t" + value + "\t");
    }

    @Test void routedHelpIdentifiesTheOperationAndRequiredInputs() {
        var output = new ByteArrayOutputStream();
        try (var stream = new PrintStream(output, true, StandardCharsets.UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"rustybam", "--help"}, stream, stream));
        }
        String help = output.toString(StandardCharsets.UTF_8);
        for (String item : List.of("liftover", "--bed", "--paf", "--out"))
            assertTrue(help.contains(item), help);
    }

    @Test void completeAlignmentInsideLargerRequestPreservesTheSuppliedLabel() throws IOException {
        Path out = scan(0, "chr7\t95\t115\tmy_locus\n", SIMPLE);
        assertEquals(List.of("1\tmy_locus\t1\thap1\t500\t20\t30\t+\tchr7\t1000\t100\t110\t10\t10\t60\t10M"),
                data(out, "mappings"));
        assertEquals(List.of("1\tmy_locus\tchr7\t95\t115\t1\t1\tPARTIAL"), data(out, "requests"));
    }

    @Test void halfOpenLimitsAndUnplacedTargetsRetainRequestRows() throws IOException {
        Path out = scan(0, "chr7\t90\t100\nchr7\t110\t119\nchr8\t100\t110\n", SIMPLE);
        assertTrue(data(out, "mappings").isEmpty());
        assertEquals(List.of("1\tchr7:91-100\tchr7\t90\t100\t0\t0\tUNMAPPED",
                             "2\tchr7:111-119\tchr7\t110\t119\t0\t0\tUNMAPPED",
                             "3\tchr8:101-110\tchr8\t100\t110\t0\t0\tUNMAPPED"), data(out, "requests"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @ParameterizedTest
    @CsvSource({"+,21,28", "-,23,30"})
    void reverseStrandAndInternalGapsPreserveTargetTraversal(String sign, int start, int end) throws IOException {
        Path out = scan(0, "chr7\t101\t109\n", strand(GAPPED, sign), true);
        assertEquals(List.of("1\tchr7:102-109\t1\thap1\t500\t" + start + "\t" + end + "\t" + sign
                + "\tchr7\t1000\t101\t109\t5\t10\t60\t2=2I2X3D1M"), data(out, "mappings"));
    }

    @ParameterizedTest
    @CsvSource({"+,101,103,21,23,2=", "+,103,105,25,27,2X", "-,101,103,28,30,2=", "-,103,105,24,26,2X"})
    void insertionAtEitherBoundaryIsExcluded(String sign, int a, int b, int qs, int qe, String cg) throws IOException {
        Path out = scan(0, "chr7\t" + a + "\t" + b + "\tx\n", strand(GAPPED, sign));
        assertEquals(List.of("1\tx\t1\thap1\t500\t" + qs + "\t" + qe + "\t" + sign
                + "\tchr7\t1000\t" + a + "\t" + b + "\t2\t2\t60\t" + cg), data(out, "mappings"));
    }

    @Test void deletionExcludesUnalignedEndpointsAndDoesNotCreateEmptyMappings() throws IOException {
        Path out = scan(0, "chr7\t106\t110\tleft\nchr7\t104\t107\tright\nchr7\t105\t108\tgap\n", GAPPED);
        assertEquals(List.of("1\tleft\t1\thap1\t500\t27\t29\t+\tchr7\t1000\t108\t110\t2\t2\t60\t2M",
                             "2\tright\t1\thap1\t500\t26\t27\t+\tchr7\t1000\t104\t105\t1\t1\t60\t1X"),
                     data(out, "mappings"));
        assertEquals(List.of("1\tleft\tchr7\t106\t110\t1\t1\tPARTIAL",
                             "2\tright\tchr7\t104\t107\t1\t1\tPARTIAL",
                             "3\tgap\tchr7\t105\t108\t1\t0\tGAP_ONLY"), data(out, "requests"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("clipped"));
    }

    @Test void outputOrderUsesBothDataRowNumbersEvenForDuplicateLabels() throws IOException {
        // The first request starts later than the second. The second PAF record is unrelated.
        String bed = "# requests\nchr7\t109\t110\tx\n\nchr7\t100\t101\tx\n";
        String paf = "# alignments\n" + SIMPLE + "\n" + SIMPLE.replace("chr7", "chr8") + strand(SIMPLE, "-").replace("hap1", "hap2");
        Path out = scan(0, bed, paf);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("multiple"));
        assertEquals(List.of("1\tx\t1\thap1\t500\t29\t30\t+\tchr7\t1000\t109\t110\t1\t1\t60\t1M",
                             "2\tx\t1\thap1\t500\t20\t21\t+\tchr7\t1000\t100\t101\t1\t1\t60\t1M",
                             "1\tx\t3\thap2\t500\t20\t21\t-\tchr7\t1000\t109\t110\t1\t1\t60\t1M",
                             "2\tx\t3\thap2\t500\t29\t30\t-\tchr7\t1000\t100\t101\t1\t1\t60\t1M"),
                     data(out, "mappings"));
        assertEquals(List.of("1\tx\tchr7\t109\t110\t2\t2\tMULTIPLE",
                             "2\tx\tchr7\t100\t101\t2\t2\tMULTIPLE"), data(out, "requests"));
    }

    @ParameterizedTest
    @CsvSource({"99,103,100,103,20,23,PARTIAL", "108,112,108,110,28,30,PARTIAL",
                "100,110,100,110,20,30,MAPPED", "101,109,101,109,21,29,MAPPED"})
    void clipsToTheActualOverlap(int a, int b, int ts, int te, int qs, int qe, String status) throws IOException {
        Path out = scan(0, "chr7\t" + a + "\t" + b + "\tx\n", SIMPLE);
        int n = te - ts;
        assertEquals(List.of("1\tx\t1\thap1\t500\t" + qs + "\t" + qe + "\t+\tchr7\t1000\t"
                + ts + "\t" + te + "\t" + n + "\t" + n + "\t60\t" + n + "M"), data(out, "mappings"));
        assertEquals(List.of("1\tx\tchr7\t" + a + "\t" + b + "\t1\t1\t" + status), data(out, "requests"));
    }

    @Test void repeatedCoordinateAtStartTracksTheReleaseBinary() throws IOException {
        String paf = "q\t80\t10\t16\t+\tt\t99\t3\t8\t3\t7\t45\tcg:Z:1=1I1=1I1=1D1X\n";
        Path out = scan(0, "t\t3\t4\tone\nt\t3\t5\ttwo\nt\t2\t9\tall\n", paf);
        assertEquals(List.of("1\tone\tt\t3\t4\t1\t0\tBOUNDARY_SKIPPED",
                             "2\ttwo\tt\t3\t5\t1\t1\tPARTIAL",
                             "3\tall\tt\t2\t9\t1\t1\tPARTIAL"), data(out, "requests"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("insertion"));
        assertEquals("2\ttwo\t1\tq\t80\t12\t13\t+\tt\t99\t4\t5\t1\t1\t45\t1=", data(out,"mappings").get(0));
    }

    @Test void hugeRunKeepsLongCoordinatesWithoutExpandingPositions() throws IOException {
        String paf = "q\t9000000000\t5000000000\t6000000000\t-\tt\t6000000000\t4000000000\t5000000000"
                + "\t1000000000\t1000000000\t60\tcg:Z:1000000000=\n";
        Path out = scan(0, "t\t4999999998\t5000000000\tlast\n", paf);
        assertEquals(List.of("1\tlast\t1\tq\t9000000000\t5000000000\t5000000002\t-\tt\t6000000000"
                + "\t4999999998\t5000000000\t2\t2\t60\t2="), data(out,"mappings"));
    }

    @Test void zeroAndTheLastBaseAreBothRepresentable() throws IOException {
        String paf = "q\t20\t10\t20\t-\tt\t10\t0\t10\t10\t10\t42\tcg:Z:10=\n";
        Path out = scan(0, "t\t0\t1\nt\t9\t10\n", paf);
        assertEquals(List.of("1\tt:1-1\t1\tq\t20\t19\t20\t-\tt\t10\t0\t1\t1\t1\t42\t1=",
                             "2\tt:10-10\t1\tq\t20\t10\t11\t-\tt\t10\t9\t10\t1\t1\t42\t1="),
                     data(out, "mappings"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"bed", "paf"})
    void missingFileSkipsWithoutPublishingTables(String which) throws IOException {
        scan(3, which.equals("bed") ? null : BED, which.equals("paf") ? null : SIMPLE);
    }

    @ParameterizedTest
    @ValueSource(strings = {"chr7\t3", "chr7\t-1\t5", "chr7\t0\t0", "chr7\t10\t9", "chr7\t1\t1.5",
                            "chr7\t999\t1001", "chr7\t1002\t1003", "chr7\t1\t9223372036854775808"})
    void invalidBedOrKnownTargetOverflowFailsEvenAfterValidRows(String badRow) throws IOException {
        scan(2, BED + badRow + "\n", SIMPLE);
    }

    @ParameterizedTest
    @ValueSource(strings = {"missing", "duplicate", "type", "short", "invalidOperator", "querySpan", "targetSpan",
                            "queryLength", "targetLength", "strand", "queryBounds", "targetBounds", "blockLength", "mapq", "referenceSkip"})
    void malformedLaterPafCannotLeaveEarlierResults(String issue) throws IOException {
        String bad = switch (issue) {
            case "missing" -> SIMPLE.replace("\tcg:Z:10M", "");
            case "duplicate" -> SIMPLE.replace("cg:Z:10M", "cg:Z:10M\tcg:Z:10M");
            case "type" -> SIMPLE.replace("cg:Z:", "cg:i:");
            case "short" -> "hap1\t500\t20\n";
            case "invalidOperator" -> SIMPLE.replace("10M", "10Q");
            case "querySpan" -> SIMPLE.replace("\t30\t", "\t31\t");
            case "targetSpan" -> SIMPLE.replace("\t110\t", "\t111\t");
            case "queryLength" -> SIMPLE.replace("\t500\t", "\t510\t");
            case "targetLength" -> SIMPLE.replace("\t1000\t", "\t1100\t");
            case "strand" -> strand(SIMPLE, "?");
            case "blockLength" -> SIMPLE.replace("\t10\t10\t", "\t10\t11\t");
            case "mapq" -> SIMPLE.replace("\t60\t", "\t256\t");
            case "referenceSkip" -> SIMPLE.replace("\t110\t", "\t111\t").replace("10M", "5M1N5M");
            case "queryBounds" -> SIMPLE.replace("\t20\t30\t", "\t495\t505\t");
            case "targetBounds" -> SIMPLE.replace("\t100\t110\t", "\t995\t1005\t");
            default -> throw new AssertionError(issue);
        };
        scan(2, BED, SIMPLE + bad);
    }

    @ParameterizedTest
    @ValueSource(strings = {"1I9M", "9M1I", "1D9M", "9M1D"})
    void unsupportedOuterGapsHaveOtherwiseConsistentSpans(String cigar) throws IOException {
        int qe = cigar.contains("I") ? 30 : 29;
        int te = cigar.contains("D") ? 110 : 109;
        String paf = "hap1\t500\t20\t" + qe + "\t+\tchr7\t1000\t100\t" + te + "\t9\t10\t60\tcg:Z:" + cigar + "\n";
        scan(2, BED, paf);
    }
}
