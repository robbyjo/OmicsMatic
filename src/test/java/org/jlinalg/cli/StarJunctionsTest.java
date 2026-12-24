/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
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
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class StarJunctionsTest {
    @TempDir Path dir;
    private Path samples, dictionary;
    private static final String GOOD = "chr2\t401\t600\t1\t1\t0\t3\t0\t21\n";

    @BeforeEach void prepare() throws IOException {
        Path input = Files.createDirectory(dir.resolve("first pass"));
        samples = input.resolve("samples.tsv");
        dictionary = Files.writeString(input.resolve("chrNameLength.txt"), "chr2\t1000\nchr10\t2000\n");
    }

    private void inputs(String first, String second) throws IOException {
        Files.writeString(samples, "sample_id\tpath\nA\talpha SJ.out.tab\nB\tbeta.SJ.out.tab.gz\n");
        Files.writeString(samples.resolveSibling("alpha SJ.out.tab"), first);
        try (var gz = new GZIPOutputStream(Files.newOutputStream(samples.resolveSibling("beta.SJ.out.tab.gz")))) {
            gz.write(second.getBytes(UTF_8));
        }
    }

    private Path run(int code, String name, String profile, String... options) throws Exception {
        Path destination = dir.resolve(name);
        var args = new ArrayList<>(List.of("star-tools", "--method", "junctions",
                "--samples", samples.toString(), "--dictionary", dictionary.toString(),
                "--profile", profile, "--out", destination.toString(), "--no-config"));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        int actual;
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            actual = JLinAlgCli.run(args.toArray(String[]::new), stream, stream);
        }
        assertEquals(code, actual, bytes.toString(UTF_8));
        if (code != 0) {
            for (String file : List.of("results.tsv", "junctions.tab", "SJ.filtered.tab"))
                assertFalse(Files.exists(destination.resolve(file)), name + " released " + file);
        }
        return destination;
    }

    private void rejected(int code, String name) throws Exception {
        Path out = run(code, name, "interval");
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    private List<String> custom(String name, String support, String scope, int minimum, String... options)
            throws Exception {
        var flags = new ArrayList<>(List.of("--support", support, "--scope", scope,
                "--min-reads", Integer.toString(minimum)));
        flags.addAll(List.of(options));
        return Files.readAllLines(run(0, name, "custom", flags.toArray(String[]::new)).resolve("junctions.tab"));
    }

    @Test void intervalFiltersEachSampleBeforeUnionAndPreservesBothSortOrders() throws Exception {
        // Two weak observations cannot be pooled to pass the three-unique-read cutoff.
        String weak = "chr2\t100\t240\t1\t1\t0\t2\t99\t35\n";
        inputs(GOOD + weak
                        + "chr2\t70\t100\t2\t2\t0\t3\t0\t15\n"
                        + "chr2\t301\t350\t0\t0\t0\t8\t0\t20\n"
                        + "chr2\t601\t990\t1\t1\t1\t8\t0\t20\n",
                "chr10\t800\t2000\t2\t6\t0\t3\t0\t10\n" + weak
                        + "chr2\t401\t600\t1\t1\t0\t7\t1\t12\n"
                        + "chr2\t70\t190\t1\t3\t0\t4\t0\t23\n");
        Path out = run(0, "filtered", "interval");
        assertEquals(List.of(
                "chr10\t800\t2000\t2\t6\t0",
                "chr2\t401\t600\t1\t1\t0",
                "chr2\t70\t100\t2\t2\t0",
                "chr2\t70\t190\t1\t3\t0"), Files.readAllLines(out.resolve("SJ.filtered.tab")));
        assertEquals(List.of("chr2\t70\t100\t2", "chr2\t70\t190\t1", "chr2\t401\t600\t1",
                "chr10\t800\t2000\t2"), Files.readAllLines(out.resolve("junctions.tab")));
        // All seven distinct keys remain auditable, including the three rejected ones.
        assertEquals(8, Files.readAllLines(out.resolve("results.tsv")).size());
        assertEquals(3, Files.readAllLines(out.resolve("inputs.tsv")).size());
    }

    @Test void customDistinguishesFragmentSupportFromSamplePrevalence() throws Exception {
        inputs("chr2\t100\t200\t1\t1\t0\t1\t1\t20\n" + GOOD,
                "chr2\t100\t200\t1\t1\t0\t1\t0\t22\n"
                        + "chr2\t401\t600\t1\t1\t0\t1\t0\t22\n");
        String weak = "chr2\t100\t200\t1", strong = "chr2\t401\t600\t1";
        assertEquals(List.of(weak, strong), custom("pooled", "unique", "pooled", 2));
        assertEquals(List.of(strong), custom("per-sample", "unique", "per-sample", 2));
        assertEquals(List.of(weak, strong), custom("with-multimappers", "total", "per-sample", 2));
        assertEquals(List.of(strong), custom("pooled-unique", "unique", "pooled", 3));
        assertEquals(List.of(weak, strong), custom("pooled-total", "total", "pooled", 3));
        assertEquals(List.of(), custom("two-qualifying", "total", "per-sample", 2, "--min-samples", "2"));
        assertEquals(List.of(weak, strong),
                custom("two-observed", "unique", "per-sample", 1, "--min-samples", "2"));
    }

    @Test void annotationMotifAndOverhangFiltersAreIndependent() throws Exception {
        inputs(GOOD + "chr2\t1\t301\t0\t0\t1\t5\t0\t12\n",
                "chr10\t50\t250\t2\t2\t1\t5\t0\t11\n");
        assertEquals(List.of("chr2\t1\t301\t0"), custom("known", "unique", "pooled", 1,
                "--annotation", "annotated", "--motif", "any", "--min-overhang", "12"));
        assertEquals(List.of("chr2\t1\t301\t0"), custom("noncanonical", "unique", "pooled", 1,
                "--annotation", "any", "--motif", "noncanonical"));
        assertEquals(List.of("chr2\t401\t600\t1"), custom("novel", "unique", "pooled", 1,
                "--annotation", "novel", "--motif", "canonical", "--min-overhang", "21"));
    }

    @Test void emptySelectionWarnsAndRetainsTheAudit() throws Exception {
        inputs("chr2\t50\t205\t1\t1\t0\t1\t20\t5\n", "chr2\t401\t600\t1\t1\t1\t3\t0\t14\n");
        Path out = run(0, "empty", "interval");
        assertEquals(0, Files.size(out.resolve("junctions.tab")));
        assertEquals(0, Files.size(out.resolve("SJ.filtered.tab")));
        assertEquals(3, Files.readAllLines(out.resolve("results.tsv")).size());
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void repeatedFileAndRepeatedJunctionCannotInflateSupport() throws Exception {
        inputs(GOOD + GOOD, GOOD);
        rejected(2, "duplicate-row");
        inputs(GOOD, GOOD);
        Files.writeString(samples, "sample_id\tpath\nA\talpha SJ.out.tab\nB\t./alpha SJ.out.tab\n");
        rejected(2, "duplicate-file");
    }

    @Test void conflictsAreRejectedEvenIfOneObservationWouldBeFiltered() throws Exception {
        inputs(GOOD, "chr2\t401\t600\t1\t1\t1\t1\t0\t15\n");
        rejected(2, "annotation-conflict");
        inputs(GOOD, "chr2\t401\t600\t1\t3\t0\t1\t0\t15\n");
        rejected(2, "motif-conflict");
    }

    @Test void lateInvalidObservationsWithholdAllJunctionProducts() throws Exception {
        int i = 0;
        for (String invalid : List.of(
                "chr10\t70\t120\t1",
                "chrUn\t70\t120\t1\t1\t0\t3\t0\t10",
                "chr2\t0\t120\t1\t1\t0\t3\t0\t10",
                "chr2\t120\t70\t1\t1\t0\t3\t0\t10",
                "chr2\t70\t1001\t1\t1\t0\t3\t0\t10",
                "chr2\t70\t120\t3\t1\t0\t3\t0\t10",
                "chr2\t70\t120\t1\t7\t0\t3\t0\t10",
                "chr2\t70\t120\t1\t1\t2\t3\t0\t10",
                "chr2\t70\t120\t1\t1\t0\t-1\t0\t10",
                "chr2\t70\t120\t1\t1\t0\t3\tbad\t10")) {
            inputs(GOOD, invalid + "\n");
            rejected(2, "bad-" + i++);
        }
    }

    @Test void absentSampleSkipsWithoutPublishingPartialData() throws Exception {
        inputs(GOOD, GOOD);
        Files.writeString(samples, "sample_id\tpath\nA\talpha SJ.out.tab\nB\tmissing.SJ.out.tab\n");
        rejected(3, "absent");
    }

    @Test void customSelectionRequiresAnExplicitSupportPolicy() throws Exception {
        inputs(GOOD, GOOD);
        run(2, "no-support", "custom", "--scope", "pooled", "--min-reads", "2");
        run(2, "no-scope", "custom", "--support", "unique", "--min-reads", "2");
        run(2, "no-threshold", "custom", "--support", "total", "--scope", "per-sample");
    }
}
