/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class ReduxReplicatesTest {
    private static final String HEADER = "comparison\tr2redux_p\tLRT_p_PRS1\tLRT_p_PRS2\n";
    @TempDir Path tmp;
    private final List<String> warnings = new ArrayList<>();
    private final Map<String,Object> manifest = new HashMap<>();

    private List<String> run(String text) throws Exception {
        Path source = Files.writeString(tmp.resolve("paired.tsv"), text);
        ReduxReplicates.run(Map.of("input", source.toString()), tmp, manifest, warnings);
        assertEquals(FollowupSupport.hash(source), manifest.get("input_sha256"));
        var lines = Files.readAllLines(tmp.resolve("medians.tsv"));
        assertEquals("comparison\treplicates\timputed\tneglog10_median_p\tlrt_difference", lines.get(0));
        return lines.subList(1, lines.size());
    }

    private static void check(String line, String label, int n, int imputed, double statistic, double lrt) {
        String[] fields = line.split("\t", -1);
        assertEquals(5, fields.length);
        assertEquals(label, fields[0]);
        assertEquals(n, Integer.parseInt(fields[1]));
        assertEquals(imputed, Integer.parseInt(fields[2]));
        assertEquals(statistic, Double.parseDouble(fields[3]), 1e-13);
        assertEquals(lrt, Double.parseDouble(fields[4]), 1e-13);
    }

    @Test void firstSeenOrderAndColumnWiseMeanImputationBeforeTakingMedians() throws Exception {
        var lines = run(HEADER
                + "z\t.1\t.8\tNA\n"
                + "a\t.01\t.001\t.1\n"
                + "z\t.2\tNA\t.01\n"
                + "z\t.9\t.4\t.02\n"
                + "z\tNA\t.6\t.03\n");
        // Mean .4 for the first column produces a median of .3, versus .2 for complete observations.
        assertEquals(2, lines.size());
        check(lines.get(0), "z", 4, 3, -Math.log10(.3), Math.log10(.6/.02));
        check(lines.get(1), "a", 1, 0, 2, -2);
        assertEquals(2, manifest.get("comparisons"));
        assertEquals(5L, manifest.get("replicates"));
        assertEquals(3L, manifest.get("imputed"));
        assertEquals(3, warnings.size());
        assertTrue(warnings.stream().allMatch(s -> s.contains("z") && s.contains("imputed")));
    }

    @Test void namedColumnsOddMediansAndNoImplicitTransformationOfIndividualPValues() throws Exception {
        var lines = run("LRT_p_PRS2\tcomparison\tid\tLRT_p_PRS1\tr2redux_p\n"
                + ".3\tmethod\t1\t.6\t1e-5\n"
                + ".1\tmethod\t2\t.9\t.2\n"
                + ".8\tmethod\t3\t.5\t.9\n");
        check(lines.get(0), "method", 3, 0, -Math.log10(.2), Math.log10(2));
        assertTrue(warnings.isEmpty());
    }

    @Test void zeroMediansPreserveInfinityAndUndefinedDifference() throws Exception {
        var lines = run(HEADER + "a\t0\t.4\t0\nb\t1\t0\t.4\nc\t.01\t0\t0\n");
        assertEquals(List.of("a\t1\t0\tInf\tInf", "b\t1\t0\t0.0\t-Inf", "c\t1\t0\t2.0\tNaN"), lines);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("undefined")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("zero median r2redux_p")));
    }

    @Test void noObservedMeanLeavesOnlyTheAffectedStatisticMissing() throws Exception {
        var lines = run(HEADER + "a\tNA\t.1\t.01\nb\t.01\tNA\t.8\nc\tNA\tNA\tNA\n");
        assertEquals(List.of("a\t1\t0\tNA\t1.0", "b\t1\t0\t2.0\tNA", "c\t1\t0\tNA\tNA"), lines);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("no observed LRT_p_PRS1")));
        assertEquals(0L, manifest.get("imputed"));
    }

    @ParameterizedTest @ValueSource(strings = {"-0.01", "1.01", "NaN", "Inf", "Infinity", "?", ""})
    void rejectsMalformedPValuesBeforeWritingMedians(String value) {
        assertThrows(IOException.class, () -> run(HEADER + "ok\t.1\t.1\t.1\nbad\t.1\t" + value + "\t.9\n"));
        assertFalse(Files.exists(tmp.resolve("medians.tsv")));
    }

    @Test void missingLabelsAndEmptyDataCannotCreateAResult() {
        assertThrows(IOException.class, () -> run(HEADER + "\t.2\t.3\t.4\n"));
        assertThrows(IOException.class, () -> run(HEADER));
        assertThrows(IOException.class, () -> run(HEADER.replace("LRT_p_PRS1", "LRT_p_PRS2") + "x\t.1\t.2\t.3\n"));
        assertFalse(Files.exists(tmp.resolve("medians.tsv")));
    }

    @Test void unavailableInputIsSkippable() {
        var opts = Map.of("input", tmp.resolve("absent.tsv").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> ReduxReplicates.run(opts, tmp, manifest, warnings));
        assertFalse(Files.exists(tmp.resolve("medians.tsv")));
    }
}
