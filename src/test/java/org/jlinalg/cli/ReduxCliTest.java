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
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.yaml.snakeyaml.Yaml;

class ReduxCliTest {
    @TempDir Path tmp;

    // Y = 6 - 2*A + B +/- 1 with orthogonal centered scores.
    private static final String DATA = """
            IID\tY\tA\tB
            a\t6\t-1\t-1
            b\t8\t-1\t-1
            c\t8\t-1\t1
            d\t10\t-1\t1
            e\t2\t1\t-1
            f\t4\t1\t-1
            g\t4\t1\t1
            h\t6\t1\t1
            """;

    private static String run(int code, String... options) {
        var args = new ArrayList<>(List.of("r2redux"));
        args.addAll(List.of(options));
        args.addAll(List.of("--no-config", "--no-log"));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer, true, StandardCharsets.UTF_8)) {
            assertEquals(code, JLinAlgCli.run(args.toArray(String[]::new), log, log), buffer::toString);
        }
        return buffer.toString(StandardCharsets.UTF_8);
    }

    private Path analyze(String name, int code, String op, String data, String... options) throws IOException {
        Path input = tmp.resolve(name + ".tsv"), out = tmp.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of(op, "--input", input.toString(), "--outcome", "Y",
                "--out", out.toString()));
        if (op.equals("compare") || op.equals("combine"))
            args.addAll(List.of("--id", "IID", "--first", "A", "--second", "B"));
        args.addAll(List.of(options));
        String log = run(code, args.toArray(String[]::new));
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + code), status);
        if (code != 0) {
            String marker = code == 2 ? "FAIL2." : "SKIP3.";
            assertTrue(log.contains(marker), log);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(f -> f.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private static Map<String, Double> result(Path dir, String filename) throws IOException {
        var lines = Files.readAllLines(dir.resolve(filename));
        assertEquals(2, lines.size());
        String[] names = lines.get(0).split("\t"), values = lines.get(1).split("\t");
        assertEquals(names.length, values.length);
        var row = new HashMap<String, Double>();
        for (int i = 0; i < names.length; i++)
            assertNull(row.put(names[i], Double.parseDouble(values[i])));
        return row;
    }

    private static Map<String, Object> manifest(Path out) throws IOException {
        return new Yaml().load(Files.readString(out.resolve("manifest.yaml")));
    }

    @Test void helpAndOptionErrorsReachDispatcher() {
        assertTrue(run(0, "--help").contains("r2redux combine"));
        assertTrue(run(2, "unknown").contains("Unknown r2redux operation"));
        assertTrue(run(2, "var", "--first", "A").contains("Unknown option"));
    }

    @Test void variancesUseSignedSingleCorrelationAndExplicitValidationCount() throws IOException {
        Path single = analyze("single", 0, "var", DATA, "--scores", "A");
        var corr = result(single, "correlation.tsv");
        assertEquals(-2 / Math.sqrt(6), corr.get("correlation"), 1e-12);
        assertEquals(2.0 / 3, corr.get("correlation_squared"), 1e-12);
        assertEquals(8.0, result(single, "r2_var.tsv").get("nv"), 0);

        Path multiple = analyze("multiple", 0, "var", DATA, "--scores", "A,B", "--nv", "17");
        assertFalse(Files.exists(multiple.resolve("correlation.tsv")));
        var model = result(multiple, "r2_var.tsv");
        assertEquals(5.0 / 6, model.get("rsq"), 1e-12);
        assertEquals(2, model.get("predictors"), 0);
        assertEquals(8, model.get("n"), 0);
        assertEquals(17, model.get("nv"), 0);

        Path summary = tmp.resolve("summary");
        String log = run(0, "summary", "--rsq", Double.toString(5.0 / 6), "--n", "8",
                "--predictors", "2", "--nv", "17", "--out", summary.toString());
        assertTrue(log.contains("Aggregate calculation only"), log);
        var aggregate = result(summary, "r2_var.tsv");
        assertEquals(model.keySet(), aggregate.keySet());
        model.forEach((key, value) -> assertEquals(value, aggregate.get(key), 1e-12, key));
    }

    @Test void pairedAndNestedDifferencesRetainDirectionAndReferenceScore() throws IOException {
        Path paired = analyze("paired", 0, "diff", DATA, "--first", "A", "--second", "B");
        var squared = result(paired, "r2_diff.tsv");
        var signed = result(paired, "r_diff.tsv");
        assertEquals(.5, squared.get("mean_diff"), 1e-12);
        assertEquals(-3 / Math.sqrt(6), signed.get("mean_diff"), 1e-12);
        assertEquals(signed.get("r_based_p") / 2, signed.get("r_based_p_one_tail"), 1e-15);
        assertTrue(Files.readString(paired.resolve("WARNINGS.md")).contains("irrespective of sign"));
        for (String order : List.of("A,B", "B,A")) {
            Path nested = analyze("nested-" + order, 0, "diff", DATA, "--first", order, "--second", "B");
            var diff = result(nested, "r2_diff.tsv");
            assertEquals(5.0 / 6, diff.get("rsq1"), 1e-12);
            assertEquals(1.0 / 6, diff.get("rsq2"), 1e-12);
            assertEquals(2.0 / 3, diff.get("mean_diff"), 1e-12);
            assertFalse(Files.exists(nested.resolve("r_diff.tsv")));
        }
    }

    @Test void quantitativeComparisonOmitsEitherMissingScoreAndMissingOutcome() throws IOException {
        Path out = analyze("compare", 0, "compare", DATA
                + "i\t-9\t3\t8\nj\t0\tNA\t3\nk\t100\t5\tNA\n");
        var meta = manifest(out);
        assertEquals(8, meta.get("observations"));
        assertEquals(3, meta.get("omitted"));
        assertEquals("completed-with-warnings", meta.get("analysis_status"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Omitted 3"));
        var comparison = result(out, "comparison.tsv");
        assertEquals(result(out, "r_diff.tsv").get("r_based_p"), comparison.get("r2redux_p"));
        assertNotEquals(result(out, "r2_diff.tsv").get("r2_based_p"), comparison.get("r2redux_p"));
        // Reduced RSS values are 16 and 40 versus full RSS of 8.
        assertEquals(.01853167775119957, comparison.get("LRT_p_PRS1"), 1e-12);
        assertEquals(.000332911182537865, comparison.get("LRT_p_PRS2"), 1e-12);
    }

    @Test void binaryComparisonUsesOneTwoEncodingAndLogisticLikelihood() throws IOException {
        var data = new StringBuilder("IID\tY\tA\tB\nmissing\t-9\t0\t1\n");
        int[] cases = {1, 3, 7, 9};
        for (int i = 0; i < 40; i++) {
            int cell = i / 10;
            data.append(i).append('\t').append(i % 10 < cases[cell] ? 2 : 1)
                    .append('\t').append(cell / 2).append('\t').append(cell % 2).append('\n');
        }
        Path out = analyze("binary", 0, "compare", data.toString(), "--family", "binary12");
        var comparison = result(out, "comparison.tsv");
        assertEquals(40, manifest(out).get("observations"));
        assertEquals(.10724862037385208, comparison.get("LRT_p_PRS1"), 1e-10);
        assertEquals(.000051202980544063, comparison.get("LRT_p_PRS2"), 1e-12);
    }

    private static final String SPLIT = """
            IID\tY\tA\tB\tgroup
            x\t-1\t-1\t-1\ttest
            u\t1\t-1\t-1\tvalidation
            omitted\t-9\t9\t0\ttest
            v\t3\t-1\t1\tvalidation
            q\t0\t-1\t1\ttest
            w\t-2\t1\t-1\tvalidation
            a\t-2\t1\t-1\ttest
            s\t-2\t1\t1\tvalidation
            b\t3\t1\t1\ttest
            """;

    @Test void combineScalesBeforeSplittingAndPredictsOnlyUsableTestIdsInInputOrder() throws IOException {
        Path out = analyze("combine", 0, "combine", SPLIT, "--split", "group");
        var meta = manifest(out);
        assertEquals(4, meta.get("validation_rows"));
        assertEquals(4, meta.get("test_rows"));
        assertEquals(8, meta.get("observations"));
        assertEquals(1, meta.get("omitted"));
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("Omitted 1"));
        assertTrue(warning.contains("uses test data during preprocessing"));
        // All nine rows give A mean 1 and SD sqrt(10), B mean 0 and SD 1.
        // Eight observed outcomes give mean 0 and SS 32. Regression through
        // the origin on validation rows yields (1 - A + B/2) / SD(Y).
        double sd = Math.sqrt(32.0 / 7);
        var coefficients = result(out, "coefficients.tsv");
        assertEquals(-Math.sqrt(10) / sd, coefficients.get("first"), 1e-12);
        assertEquals(.5 / sd, coefficients.get("second"), 1e-12);
        var lines = Files.readAllLines(out.resolve("predictions.tsv"));
        assertEquals("id\tprediction\tstandardized_outcome", lines.get(0));
        assertEquals(5, lines.size());
        String[] ids = {"x", "q", "a", "b"};
        double[] expected = {1.5, 2.5, -.5, .5}, observed = {-1, 0, -2, 3};
        for (int i = 0; i < ids.length; i++) {
            String[] fields = lines.get(i + 1).split("\t");
            assertEquals(ids[i], fields[0]);
            assertEquals(expected[i] / sd, Double.parseDouble(fields[1]), 1e-12);
            assertEquals(observed[i] / sd, Double.parseDouble(fields[2]), 1e-12);
        }
        var model = result(out, "r2_var.tsv");
        assertEquals(4, model.get("n"), 0);
        assertEquals(1.0 / 70, model.get("rsq"), 1e-12);
    }

    @Test void invalidInputsFailWithoutPartialTablesAndUnavailableInputsSkip() throws IOException {
        Path missing = analyze("missing", 3, "var", null, "--scores", "A");
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("Restore"));
        analyze("incomplete", 2, "var", DATA + "i\t3\tNA\t1\n", "--scores", "A");
        analyze("duplicate", 2, "compare", DATA + "a\t-9\t0\t0\n");
        analyze("labels", 2, "compare", DATA, "--family", "binary12");
        analyze("same", 2, "diff", DATA, "--first", "A", "--second", "A");
        analyze("subset", 2, "diff", DATA, "--first", "A,B", "--second", "C");
        analyze("split", 2, "combine", SPLIT.replace("validation", "train"), "--split", "group");
        analyze("empty", 2, "combine", SPLIT.replace("test", "validation"), "--split", "group");
        Path perfect = tmp.resolve("perfect");
        assertTrue(run(2, "summary", "--rsq", "1", "--n", "8", "--out", perfect.toString())
                .contains("perfect fit"));
        assertFalse(Files.exists(perfect.resolve("r2_var.tsv")));
    }
    @Test void dispatchesOriginalWithVersionAndLoggingOptions() throws IOException {
        Path input=Files.writeString(tmp.resolve("table.tsv"),DATA);
        Path out=tmp.resolve("skip");
        String err=run(3,"original","--function","r2_var","--version","1.0.18","--input",input.toString(),
                "--outcome","Y","--first","A","--library",tmp.resolve("absent").toString(),"--out",out.toString());
        assertTrue(err.contains("SKIP3") && err.contains("--library"));
        assertFalse(Files.exists(tmp.resolve("skip.log")));
    }
}
