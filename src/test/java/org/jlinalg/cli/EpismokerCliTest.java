/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class EpismokerCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final String REFERENCE =
            "\t\"cpgs\"\t\"reference_never_median_beta_all\"\t\"all_effect\"\t\"weights\"\n"
            + "\"1\"\t\"positive\"\t0.25\t8\t2\n"
            + "\"2\"\t\"negative\"\t0.75\t-4\t3\n"
            + "\"3\"\t\"zero\"\t0.5\t0\t1\n";
    private static final String HEADER = "CpG\tsecond\tfirst\n";
    private final Map<String,Object> meta = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private void score(String matrix) throws IOException {
        Path beta = dir.resolve("beta.tsv.gz");
        try (var output = new GZIPOutputStream(Files.newOutputStream(beta))) {
            output.write(matrix.getBytes(UTF_8));
        }
        var probes = EpismokerCli.parseReference(new StringReader(REFERENCE));
        EpismokerCli.score(beta, probes, dir, meta, warnings);
    }

    private List<Map<String,String>> rows(String name) throws IOException {
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        var result = new ArrayList<Map<String,String>>();
        try (var input = Files.newBufferedReader(dir.resolve(name + ".tsv"));
             var table = format.parse(input)) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                result.add(row.toMap());
            }
        }
        return result;
    }

    @Test void weightedDeviationsFollowReferenceSignsAndPreserveSampleOrder() throws Exception {
        score(HEADER + "zero\t1\t.5\nunlisted\tNA\t1e-1\nnegative\t0.5\t1\npositive\t.75\t0\n");
        var output = rows("scores");
        assertEquals(List.of("second", "first"), output.stream().map(x -> x.get("sample")).toList());
        assertEquals(2.25, Double.parseDouble(output.get(0).get("smokingScore")));
        assertEquals(-1.25, Double.parseDouble(output.get(1).get("smokingScore")));
        assertEquals("3", output.get(0).get("matched_probes"));
        assertEquals("0", output.get(0).get("missing_values"));
        assertEquals(4, meta.get("input_probes"));
        assertEquals(false, meta.get("single_dimension_extension"));
        assertEquals(List.of("positive", "negative", "zero"),
                rows("coverage").stream().map(x -> x.get("CpG")).toList());
    }

    @Test void missingRowsAreOmittedButMissingMeasurementsPropagatePerSample() throws Exception {
        score(HEADER + "positive\t0.5\tNA\nnegative\t0.25\tNA\n");
        var output = rows("scores");
        assertEquals(2.0, Double.parseDouble(output.get(0).get("smokingScore")));
        assertEquals("2", output.get(0).get("matched_probes"));
        assertEquals("NA", output.get(1).get("smokingScore"));
        assertEquals("2", output.get(1).get("missing_values"));
        assertEquals(List.of("PRESENT", "PRESENT", "ABSENT"),
                rows("coverage").stream().map(x -> x.get("status")).toList());
        assertEquals(1, meta.get("samples_with_missing_scores"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("PARTIAL COVERAGE")));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("MISSING SCORES")));
    }

    @Test void preservesSingletonDimensionsAndLabelsExtension() throws Exception {
        score("CpG\tA\nnegative\t.25\n");
        assertEquals(1.5, Double.parseDouble(rows("scores").get(0).get("smokingScore")));
        assertEquals(true, meta.get("single_dimension_extension"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("JAVA EXTENSION")));
    }

    @Test void noSharedRowSkipsInsteadOfWritingZeroScores() {
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> score(HEADER + "other\t0\t0\n"));
        assertFalse(Files.exists(dir.resolve("scores.tsv")));
    }

    @Test void malformedValuesFailEvenOnUnmatchedProbes() {
        for (String value : List.of("-0.01", "1.001", "NaN", "Infinity", "1e400", "0x1p0", "1d", "", " "))
            assertThrows(IOException.class, () -> score(HEADER + "zero\t0\t1\nother\t" + value + "\t0\n"), value);
    }

    @Test void rejectsRaggedRowsRepeatedProbesOrSampleNames() {
        for (String matrix : List.of(HEADER, HEADER + "zero\t0\n", HEADER + "zero\t0\t0\nzero\t0\t0\n",
                HEADER + "other\t0\t1\nother\t0\t1\nzero\t0\t0\n", "CpG\tA\tA\nzero\t0\t0\n",
                "CpG\nnegative\n", "first\tCpG\n0\tpositive\n", HEADER + " zero\t0\t1\n"))
            assertThrows(IOException.class, () -> score(matrix), matrix);
    }

    @Test void referenceRequiresUnnamedIndexAndDistinctProbes() {
        assertThrows(IOException.class, () -> EpismokerCli.parseReference(new StringReader(REFERENCE.stripLeading())));
        assertThrows(IOException.class, () -> EpismokerCli.parseReference(
                new StringReader(REFERENCE.replace("negative", "positive"))));
    }

    private String command(int exit, String... flags) throws Exception {
        var output = dir.resolve("out" + (++attempt));
        var args = new ArrayList<>(List.of("--out", output.toString()));
        Collections.addAll(args, flags);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = EpismokerCli.run(args.toArray(String[]::new), stream, stream);
            String message = bytes.toString(UTF_8);
            assertEquals(exit, code, message);
            if (exit != 0) {
                String tag = exit == 3 ? "SKIP3" : "FAIL2";
                assertTrue(message.contains(tag));
                assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(tag));
                assertFalse(Files.exists(output.resolve("scores.tsv")));
                assertFalse(Files.exists(output.resolve("coverage.tsv")));
            }
            return message;
        }
    }

    @Test void missingInputsSkipAndReportTheReferenceGuide() throws Exception {
        var beta = Files.writeString(dir.resolve("input.tsv"), HEADER + "zero\t0\t1\n");
        assertTrue(command(3, "--beta", dir.resolve("missing").toString()).contains("ewas.md"));
        assertTrue(command(3, "--beta", beta.toString()).contains("--reference"));
        assertTrue(command(3, "--beta", beta.toString(), "--reference", dir.resolve("missing").toString())
                .contains("ewas.md"));
        assertTrue(command(0, "--help").contains("Illig_data.tsv"));
    }

    @Test void referencePinRejectsAnOtherwiseReadableSubstitute() throws Exception {
        var beta = Files.writeString(dir.resolve("input.tsv"), HEADER + "zero\t0\t1\n");
        var ref = Files.writeString(dir.resolve("ref.tsv"), REFERENCE);
        String err = command(2, "--beta", beta.toString(), "--reference", ref.toString());
        assertTrue(err.contains("checksum mismatch") && err.contains("ewas.md"));
    }
}
