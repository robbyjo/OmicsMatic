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
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SinglemCliTest {
    private static final String PANEL = "marker\tdomain\na\td__Archaea\nb\td__Bacteria\n";
    private static final String COUNTS = "sample\tmarker\ttaxonomy\tcoverage\tstatus\n";
    private static final String APPRAISAL = "sample\tdomain\tnum_binned\tnum_not_found\tpercent_binned";
    private static final String RECOVERY = "sample\ttotal_num_binned\ttotal_num_not_found\ttotal\tprokaryotic_cov";

    @TempDir Path dir;
    private Path markers, counts;

    @BeforeEach void setup() throws IOException {
        markers = Files.writeString(dir.resolve("markers.tsv"), PANEL);
        counts = Files.writeString(dir.resolve("counts.tsv"), COUNTS
                + "X\ta\tRoot; d__Archaea\t9\tbinned\n"
                + "X\ta\tRoot; d__Archaea\t1\tnot_found\n"
                + "X\tb\tRoot; d__Bacteria\t3\tbinned\n"
                + "X\tb\tRoot; d__Bacteria\t27\tnot_found\n"
                + "Y\tb\tRoot; d__Bacteria\t7\tbinned\n"
                + "Y\tb\tRoot; d__Bacteria\t1\tnot_found\n");
    }

    private String run(int expected, String... args) {
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, UTF_8)) {
            int code = SinglemCli.run(args, stream, stream);
            assertEquals(expected, code, messages.toString(UTF_8));
        }
        String text = messages.toString(UTF_8);
        if (expected != 0) assertTrue(text.contains(expected == 3 ? "SKIP3" : "FAIL2"), text);
        return text;
    }

    private static List<String> names(Path folder) throws IOException {
        try (var paths = Files.list(folder)) {
            return paths.map(p -> p.getFileName().toString()).sorted().toList();
        }
    }

    private static void status(Path folder, String state, int code) throws IOException {
        String json = Files.readString(folder.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(json.contains("\"status\":\"" + state + "\""), json);
        assertTrue(json.matches(".*\"exit_code\":" + code + "[,}].*"), json);
        assertFalse(Files.readString(folder.resolve("manifest.yaml")).isBlank());
        assertTrue(Files.isRegularFile(folder.resolve("WARNINGS.md")));
    }

    private void rejected(int expected, String... args) throws IOException {
        Path folder = dir.resolve("rejected");
        var command = new ArrayList<>(List.of(args));
        command.addAll(List.of("--out", folder.toString()));
        run(expected, command.toArray(String[]::new));
        assertEquals(List.of("WARNINGS.md", "analysis-status.json", "manifest.yaml"), names(folder));
        status(folder, expected == 3 ? "skipped" : "failed", expected);
        String warnings = Files.readString(folder.resolve("WARNINGS.md"));
        assertTrue(warnings.contains(expected == 3 ? "SKIP3" : "FAIL2"), warnings);
    }

    private Path appraise(String state) throws IOException {
        Path folder = dir.resolve("appraised");
        run(0, "appraise", "--markers", markers.toString(), "--counts", counts.toString(),
                "--out", folder.toString());
        status(folder, state, 0);
        return folder.resolve("appraisal.tsv");
    }

    private List<String> recover(Path appraisal, String state) throws IOException {
        Path folder = dir.resolve("recovered");
        run(0, "recovery", "--appraisal", appraisal.toString(), "--out", folder.toString());
        status(folder, state, 0);
        List<String> rows = Files.readAllLines(folder.resolve("recovery.tsv"));
        assertEquals(RECOVERY, rows.get(0));
        return rows.subList(1, rows.size());
    }

    private static void checkSample(List<String> rows, String sample, double binned, double missing, double percent) {
        var matches = rows.stream().filter(row -> row.startsWith(sample + "\t")).toList();
        assertEquals(1, matches.size(), sample);
        String[] fields = matches.get(0).split("\t", -1);
        assertEquals(5, fields.length);
        assertEquals(binned, Double.parseDouble(fields[1]));
        assertEquals(missing, Double.parseDouble(fields[2]));
        assertEquals(binned + missing, Double.parseDouble(fields[3]));
        if (Double.isNaN(percent)) assertEquals("NaN", fields[4]);
        else assertEquals(percent, Double.parseDouble(fields[4]));
    }

    @Test void helpListsCommandsAndInputs() {
        String help = run(0, "--help");
        for (String token : List.of("appraise", "known", "recovery", "--markers", "--counts",
                "--profiles", "--samples", "--appraisal", "--out"))
            assertTrue(help.contains(token), help);
    }

    @Test void recoveryPoolsCountsAndOmitsDomainSummaryRows() throws IOException {
        Path file = appraise("completed");
        List<String> rows = Files.readAllLines(file);
        assertEquals(APPRAISAL, rows.get(0));
        assertEquals(9, rows.size());
        assertTrue(rows.containsAll(List.of(
                "X\td__Archaea\t9\t1\t90.0", "X\td__Bacteria\t3\t27\t10.0",
                "Y\td__Archaea\t0\t0\t0.0", "Y\td__Bacteria\t7\t1\t87.5",
                "total\td__Archaea\t9\t1\t90.0", "average\td__Archaea\t4.5\t0.5\t90.0",
                "total\td__Bacteria\t10\t28\t26.3", "average\td__Bacteria\t5.0\t14.0\t48.8")), rows::toString);

        List<String> recovered = recover(file, "completed");
        assertEquals(2, recovered.size());
        // X has unequal domain denominators. The pooled percentage is 12/40 * 100.
        checkSample(recovered, "X", 12, 28, 30);
        checkSample(recovered, "Y", 7, 1, 87.5);
        assertEquals(rows, Files.readAllLines(file));
    }

    @Test void zeroDenominatorIsExplicitWhenNoSampleHasCoverage() throws IOException {
        Files.writeString(counts, COUNTS + "Z\ta\tRoot; d__Archaea\t0\tnot_found\n");
        List<String> recovered = recover(appraise("NO_RESULT"), "NO_RESULT");
        assertEquals(1, recovered.size());
        checkSample(recovered, "Z", 0, 0, Double.NaN);
        assertTrue(Files.readString(dir.resolve("recovered/WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void zeroDenominatorDoesNotDiscardCoveredSamples() throws IOException {
        Files.writeString(counts, Files.readString(counts) + "Z\tb\tRoot; d__Bacteria\t0\tbinned\n");
        List<String> recovered = recover(appraise("completed"), "completed");
        assertEquals(3, recovered.size());
        checkSample(recovered, "X", 12, 28, 30);
        checkSample(recovered, "Y", 7, 1, 87.5);
        checkSample(recovered, "Z", 0, 0, Double.NaN);
    }

    @Test void missingCountsSkipAppraisal() throws IOException {
        rejected(3, "appraise", "--markers", markers.toString(), "--counts", dir.resolve("absent.tsv").toString());
    }

    @Test void missingAppraisalSkipsRecovery() throws IOException {
        rejected(3, "recovery", "--appraisal", dir.resolve("absent.tsv").toString());
    }

    @Test void missingKnownInputsSkipAnalysis() throws IOException {
        rejected(3, "known", "--profiles", dir.resolve("profiles.tsv").toString(),
                "--samples", dir.resolve("samples.tsv").toString());
    }

    @Test void malformedKnownInputsFail() throws IOException {
        rejected(2, "known", "--profiles", counts.toString(), "--samples", markers.toString());
    }

    @Test void rejectsCountsWhereAppraisalIsRequired() throws IOException {
        rejected(2, "recovery", "--appraisal", counts.toString());
    }

    @Test void duplicateMarkerDomainPairFails() throws IOException {
        Files.writeString(markers, PANEL + "a\td__Archaea\n");
        rejected(2, "appraise", "--markers", markers.toString(), "--counts", counts.toString());
    }

    @ParameterizedTest
    @ValueSource(strings = {"-1\tbinned", "NaN\tbinned", "1\tother"})
    void malformedFinalCountDoesNotPublishPartialResults(String invalid) throws IOException {
        Files.writeString(counts, Files.readString(counts) + "Z\ta\tRoot; d__Archaea\t" + invalid + "\n");
        rejected(2, "appraise", "--markers", markers.toString(), "--counts", counts.toString());
    }

    @Test void rejectsOptionsFromAnotherCommand() {
        run(2, "appraise", "--counts", counts.toString(), "--markers", markers.toString(),
                "--samples", counts.toString(), "--out", dir.resolve("invalid").toString());
    }

    @Test void existingOutputIsPreserved() throws IOException {
        Path folder = Files.createDirectory(dir.resolve("stored"));
        Path prior = Files.writeString(folder.resolve("appraisal.tsv"), "preserve\n");
        run(2, "appraise", "--markers", markers.toString(), "--counts", counts.toString(),
                "--out", folder.toString());
        assertEquals(List.of("appraisal.tsv"), names(folder));
        assertEquals("preserve\n", Files.readString(prior));
    }
}
