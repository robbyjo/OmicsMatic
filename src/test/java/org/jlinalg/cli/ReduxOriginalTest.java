/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ReduxOriginalTest {
    @TempDir Path root;
    private final Map<String,String> options = new HashMap<>();
    private Path input;

    @BeforeEach void prepare() throws IOException {
        input = Files.writeString(root.resolve("scores.tsv"),
                "y\ta\tb\tc\n1\t2\t1\t4\n4\t1\t3\t2\n3\t4\t2\t1\n2\t3\t4\t3\n5\t6\t3\t1\n");
        options.put("input", input.toString());
        options.put("out", root.resolve("results").toString());
        options.put("outcome", "y");
        options.put("first", "a");
        options.put("second", "b");
        options.put("version", "1.0.18");
        options.put("function", "r2_diff");
        options.put("rscript", root.resolve("missing runtime/Rscript").toString());
    }

    private void run() throws Exception {
        ReduxOriginal.run(options, root, new HashMap<>(), new ArrayList<>());
    }

    @Test void missingRuntimeProducesActionableSkipAndNoTable() throws Exception {
        var err = new ByteArrayOutputStream();
        try (var stream = new PrintStream(err)) {
            assertEquals(3, VariantScoreAnalysis.execute("r2redux", "original", options, stream, stream,
                    (dir, manifest, warnings) -> ReduxOriginal.run(options, dir, manifest, warnings)));
        }
        assertTrue(err.toString().contains("SKIP3"));
        Path out = Path.of(options.get("out"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Cannot start"));
        assertFalse(Files.exists(out.resolve("original.tsv")));
        assertFalse(Files.exists(out.resolve("work")));
    }

    @Test void validatesAllSupportedRequestsBeforeLookingUpLibrary() throws Exception {
        options.put("library", root.resolve("missing library").toString());
        for (String version : new String[]{"1.0.15", "1.0.17", "1.0.18"}) {
            options.put("version", version);
            for (String fn : new String[]{"r2_diff", "r_diff", "r2_beta_var", "r2_enrich_beta", "r2_var"}) {
                options.put("function", fn);
                options.put("first", switch (fn) {
                    case "r2_diff", "r_diff" -> "a,b";
                    case "r2_var" -> "a,b,c";
                    default -> "a";
                });
                if (fn.equals("r2_var")) options.remove("second");
                else options.put("second", "b");
                if (fn.equals("r2_enrich_beta")) options.put("expected", "0.3");
                else options.remove("expected");
                var ex = assertThrows(VariantScoreAnalysis.Unavailable.class, this::run);
                assertTrue(ex.getMessage().contains("--library"));
                assertTrue(ex.getMessage().contains(version));
            }
        }
        try (var files = Files.list(root)) {
            assertEquals(1, files.count(), "Only the original input should remain");
        }
    }

    @Test void rejectsIncompatibleOptionsBeforeStartingR() {
        var base = Map.copyOf(options);
        for (var invalid : Map.ofEntries(Map.entry("version", "1.0.16"), Map.entry("nv", "0"),
                Map.entry("timeout", "-1"), Map.entry("function", "print"), Map.entry("expected", ".25"),
                Map.entry("first", "a,a"), Map.entry("second", "b,"), Map.entry("outcome", "b"),
                Map.entry("bad-option", "x")).entrySet()) {
            options.put(invalid.getKey(), invalid.getValue());
            assertThrows(IllegalArgumentException.class, this::run, invalid.getKey());
            options.clear();
            options.putAll(base);
        }
        options.put("second", "b,c");
        assertThrows(IllegalArgumentException.class, this::run);
        options.put("first", "c,b");
        assertThrows(IllegalArgumentException.class, this::run);
        options.put("function", "r2_var");
        assertThrows(IllegalArgumentException.class, this::run);
        options.put("function", "r2_beta_var");
        assertThrows(IllegalArgumentException.class, this::run);
        options.remove("second");
        options.put("function", "r_diff");
        assertThrows(IllegalArgumentException.class, this::run);
    }

    @Test void enrichmentRequiresFiniteExpectedFraction() {
        options.put("function", "r2_enrich_beta");
        assertThrows(IllegalArgumentException.class, this::run);
        for (String invalid : new String[]{"NaN", "Infinity", "-0.01", "1.01"}) {
            options.put("expected", invalid);
            assertThrows(IllegalArgumentException.class, this::run);
        }
    }

    @Test void rejectsInvalidDataBeforeRuntimeLookup() throws Exception {
        for (String data : new String[]{"y\ta\tc\n1\t2\t3\n", "y\ta\tb\n", "y\ta\tb\n1\t2\n",
                "y\ta\tb\n1\tNaN\t3\n", "y\ta\tb\n1\t2\tInfinity\n",
                "y\ta\tb\n1\t2\t3\n2\t2\t4\n3\t2\t6\n"}) {
            Files.writeString(input, data);
            IOException ex = assertThrows(IOException.class, this::run);
            assertFalse(ex instanceof VariantScoreAnalysis.Unavailable, data);
            assertFalse(Files.exists(root.resolve("original.tsv")));
        }
    }

    @Test void preservesNestedNamesAndRejectsMissingAmbiguousOrNonfiniteResults() throws Exception {
        Path table = root.resolve("mock.tsv");
        assertThrows(IOException.class, () -> ReduxOriginal.validateResults(table));
        String header = "statistic\tvalue\n";
        Files.writeString(table, header + "p.nested\t0.035\np.nonnested\t0.6\np.LRT\t1e-50\n");
        assertEquals(3, ReduxOriginal.validateResults(table));
        for (String invalid : new String[]{"", "var\tNA\n", "var\tNaN\n", "var\tInf\n", "x\t1\nx\t2\n", "\t42\n"}) {
            Files.writeString(table, header + invalid);
            assertThrows(IOException.class, () -> ReduxOriginal.validateResults(table));
        }
    }
}
