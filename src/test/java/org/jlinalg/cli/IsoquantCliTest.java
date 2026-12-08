/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IsoquantCliTest {
    @TempDir Path tmp;
    private String input(String name, String data) throws IOException {
        Path path = tmp.resolve(name);
        if (name.endsWith(".gz")) {
            try (var gzip = new GZIPOutputStream(Files.newOutputStream(path))) {
                gzip.write(data.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, data);
        return path.toString();
    }
    private int run(String operation, String output, String... options) {
        var args = new ArrayList<>(List.of(operation, "--out", tmp.resolve(output).toString()));
        args.addAll(List.of(options));
        return IsoquantCli.run(args.toArray(String[]::new), System.out, System.err);
    }
    private String read(String path) throws IOException { return Files.readString(tmp.resolve(path)); }

    @Test void countsUniqueAndFractionalModelEdgesIncludingRepeatedCandidates() throws IOException {
        String mapping = input("map.gz", "#read_id\ttranscript_id\nu\tA\na\tA\na\tB\na\tB\nn\t*\n");
        assertEquals(0, run("model-counts", "unique", "--mapping", mapping));
        assertEquals("#feature_id\tcount\nA\t1.00\nB\t0.00\n", read("unique/counts.tsv"));
        assertEquals("__ambiguous\t1\n__no_feature\t1\n__not_aligned\t0\n__usable\t3\n", read("unique/counts.tsv.stats"));
        assertEquals(0, run("model-counts", "all", "--mapping", mapping, "--strategy", "with_ambiguous",
                "--normalization-method", "usable_reads"));
        assertEquals("#feature_id\tcount\nA\t1.33\nB\t0.67\n", read("all/counts.tsv"));
        assertEquals("#feature_id\tTPM\nA\t443333.333333\nB\t223333.333333\n__unassigned\t333333.333333\n", read("all/tpm.tsv"));
    }
    @Test void blockIdentityAndAmbiguityConflicts() throws IOException {
        String mapping = input("scoped", "#read_id\ttranscript_id\tscope\nr\tA\tone\nr\t*\ttwo\nr\tB\tthree\n");
        assertEquals(0, run("model-counts", "blocks", "--mapping", mapping));
        assertEquals("#feature_id\tcount\nA\t1.00\nB\t1.00\n", read("blocks/counts.tsv"));
        String mixed = input("mixed", "#read_id\ttranscript_id\nr\tA\nr\tB\n");
        String check = input("original", "#feature_id\tcount\nA\t1\nB\t1\n");
        assertEquals(2, run("model-counts", "bad", "--mapping", mixed, "--check-counts", check));
        assertTrue(read("bad/WARNINGS.md").contains("scope"));
        assertFalse(Files.exists(tmp.resolve("bad/counts.tsv")));
    }
    @Test void originalUnassignedTailsSeparateRepeatedReadNamesAcrossBlocks() throws IOException {
        String mapping = input("blocks.gz", "#read_id\ttranscript_id\nr\tA\nn\t*\nr\tB\nn\t*\n");
        String original = input("original-counts", "#feature_id\tcount\nA\t1.00\nB\t1.00\n"
                + "__ambiguous\t0\n__no_feature\t2\n__not_aligned\t11\n");
        assertEquals(0, run("model-counts", "ok", "--mapping", mapping, "--check-counts", original));
        assertEquals("#feature_id\tcount\nA\t1.00\nB\t1.00\n", read("ok/counts.tsv"));
        assertTrue(read("ok/counts.tsv.stats").endsWith("__not_aligned\t0\n__usable\t4\n"));
    }
    @Test void groupedColumnsStopAtSentinelAndKeepUpstreamHeaders() throws IOException {
        String counts = input("groups.gz", "#feature_id\tA\tcountB\nx\t1\t0\ny\t3\t0\n__stats\t0\t0\nz\t2\t1\n");
        assertEquals(0, run("tpm", "group", "--counts", counts, "--normalization-method", "usable_reads"));
        assertEquals("#feature_id\tA\tTPMB\nx\t250000.000000\t0.000000\ny\t750000.000000\t0.000000\n", read("group/tpm.tsv"));
        String one = input("one", "#feature_id\tcount\nx\t0\n");
        assertEquals(0, run("tpm", "group1", "--counts", one, "--grouped", "true"));
        assertEquals("#feature_id\tTPM\nx\t0.000000\n", read("group1/tpm.tsv"));
    }
    @Test void statsAndRoundingFollowCountFile() throws IOException {
        String counts = input("counts", "#feature_id\tcount\nA\t10.01\n");
        String stats = input("stats", "__ambiguous\t0\n__usable\t10\n");
        assertEquals(0, run("tpm", "res", "--counts", counts, "--normalization-method", "usable_reads", "--stats", stats));
        assertTrue(read("res/tpm.tsv").endsWith("__unassigned\t-1000.000000\n"));
        assertEquals("0.12", IsoquantTpm.fixed(0.125, 2));
        assertEquals("-0.000000", IsoquantTpm.fixed(-0.0, 6));
        assertEquals(2, run("tpm", "den", "--counts", counts, "--normalization-method", "usable_reads"));
        assertFalse(Files.exists(tmp.resolve("den/tpm.tsv")));
    }
    @Test void missingAndInvalidInputsHaveActionableStatus() throws IOException {
        assertEquals(3, run("tpm", "missing", "--counts", tmp.resolve("absent").toString()));
        assertTrue(read("missing/WARNINGS.md").contains("SKIP3"));
        String bad = input("nan", "#feature_id\tcount\nA\tNaN\n");
        assertEquals(2, run("tpm", "invalid", "--counts", bad));
        assertFalse(Files.exists(tmp.resolve("invalid/tpm.tsv")));
        String empty = input("empty", "#feature_id\tcount\n");
        assertEquals(0, run("tpm", "pass", "--counts", empty));
        assertEquals("#feature_id\tTPM\n__unassigned\t0.000000\n", read("pass/tpm.tsv"));
        assertEquals(2, run("tpm", "pass", "--counts", bad));
        assertEquals("#feature_id\tTPM\n__unassigned\t0.000000\n", read("pass/tpm.tsv"));
    }
}
