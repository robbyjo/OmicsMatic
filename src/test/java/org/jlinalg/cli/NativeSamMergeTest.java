/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import htsjdk.samtools.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.HexFormat;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NativeSamMergeTest {
    @TempDir Path dir;

    private static final String HD = "@HD\tVN:1.6\tSO:coordinate\n";
    private static final String SQ = "@SQ\tSN:chr1\tLN:1000\n";
    private static final String HEADER = HD + SQ;

    private Path write(String name, String data) throws IOException {
        return Files.writeString(dir.resolve(name), data);
    }

    private Path list(String... names) throws IOException {
        return write("lanes.txt", String.join("\n", names) + "\n");
    }

    private static String read(String id, int flags, int pos, int mapq) {
        return id + "\t" + flags + "\tchr1\t" + pos + "\t" + mapq + "\t4M\t*\t0\t0\tACGT\tIIII\n";
    }

    private Path run(String method, Path input, String name, int expected, String... flags) throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", method, "--engine", "native",
                "--input", input.toString(), "--out", out.toString()));
        args.addAll(List.of(flags));
        var diagnostics = new ByteArrayOutputStream();
        try (var stream = new PrintStream(diagnostics, true, StandardCharsets.UTF_8)) {
            int code = HtsToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, () -> diagnostics.toString(StandardCharsets.UTF_8));
        }
        return out;
    }

    private void reject(String name, Path input, int expected, String... flags) throws IOException {
        var out = run("sam-merge", input, name, expected, flags);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        assertFalse(Files.readString(out.resolve("analysis-status.json")).isBlank());
        for (String f : List.of("alignment.bam", "alignment.bai", "results.tsv"))
            assertFalse(Files.exists(out.resolve(f)), f);
    }

    private static List<SAMRecord> records(Path out) throws IOException {
        try (var reader = SamReaderFactory.makeDefault().open(out.resolve("alignment.bam"))) {
            return reader.iterator().stream().toList();
        }
    }

    private static List<String> names(Path out) throws IOException {
        return records(out).stream().map(SAMRecord::getReadName).toList();
    }

    private static void metric(Path out, String key, int value) throws IOException {
        assertTrue(Files.readAllLines(out.resolve("results.tsv")).contains(key + "\t" + value), key);
    }

    private static String hash(Path path) throws Exception {
        return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(path)));
    }

    private static String lane(String sample) {
        return HEADER + "@RG\tID:lane\tSM:" + sample + "\tPG:child\n"
                + "@PG\tID:root\tPN:map-" + sample + "\n@PG\tID:child\tPN:polish\tPP:root\n"
                + "read\t0\tchr1\t12\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:lane\tPG:Z:child\tNM:i:0\n";
    }

    @Test void repeatedLanesRetainDistinctProgramsAndOrderedProvenance() throws Exception {
        var a = write("lane A.sam", lane("A"));
        var b = write("B.sam", lane("B"));
        var inputs = list("lane A.sam", b.toString(), "lane A.sam");
        var out = run("sam-merge", inputs, "pooled", 0, "--seed", "1");
        metric(out, "input_files", 3);
        metric(out, "input_records", 3);
        metric(out, "output_records", 3);
        var manifest = Files.readString(out.resolve("manifest.yaml"));
        for (var input : List.of(inputs, a, b)) assertTrue(manifest.contains(hash(input)), input.toString());
        var provenance = Files.readAllLines(out.resolve("inputs.tsv"));
        assertEquals(4, provenance.size());
        assertTrue(provenance.get(1).contains(hash(a)));
        assertTrue(provenance.get(2).contains(hash(b)));
        assertTrue(provenance.get(3).contains(hash(a)));
        var rows = records(out);
        assertEquals(List.of("A", "B", "A"), rows.stream().map(r -> r.getReadGroup().getSample()).toList());
        var groupIds = new HashSet<String>();
        var programs = new HashSet<String>();
        for (var r : rows) {
            var rg = r.getReadGroup();
            assertTrue(groupIds.add(rg.getId()));
            var pg = r.getHeader().getProgramRecord(r.getStringAttribute("PG"));
            assertEquals(rg.getProgramGroup(), pg.getId());
            assertTrue(programs.add(pg.getId()));
            var parent = r.getHeader().getProgramRecord(pg.getPreviousProgramGroupId());
            assertTrue(programs.add(parent.getId()));
            assertEquals("map-" + rg.getSample(), parent.getProgramName());
            assertEquals(Integer.valueOf(0), r.getIntegerAttribute("NM"));
        }
    }

    @Test void dictionaryUnionRemapsBothMateAndReadAndProducesQueryableIndex() throws IOException {
        String second = "@SQ\tSN:chr2\tLN:1000\n";
        write("one.sam", HEADER + second + read("first", 0, 100, 60));
        write("two.sam", HD + second + "@SQ\tSN:chr3\tLN:1000\n"
                + "pair\t65\tchr2\t7\t60\t4M\tchr3\t9\t0\tACGT\tIIII\n"
                + "pair\t129\tchr3\t9\t60\t4M\tchr2\t7\t0\tACGT\tIIII\n");
        var out = run("sam-merge", list("one.sam", "two.sam"), "indexed", 0, "--create-index", "true");
        var rows = records(out);
        assertEquals(List.of("chr1", "chr2", "chr3"), rows.stream().map(SAMRecord::getReferenceName).toList());
        assertEquals("chr3", rows.get(1).getMateReferenceName());
        assertEquals("chr2", rows.get(2).getMateReferenceName());
        var input = SamInputResource.of(out.resolve("alignment.bam")).index(out.resolve("alignment.bai"));
        try (var reader = SamReaderFactory.makeDefault().open(input);
             var it = reader.queryOverlapping("chr3", 12, 12)) {
            assertEquals(List.of("pair"), it.stream().map(SAMRecord::getReadName).toList());
        }
    }

    @Test void tiesUseStrandThenLaneWithoutReorderingWithinLane() throws IOException {
        write("a.sam", HEADER + read("z", 0, 7, 20) + read("a", 0, 7, 60) + read("revA", 16, 7, 33)
                + "last\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n");
        write("b.sam", HEADER + read("fwdB", 0, 7, 54) + read("revB", 16, 7, 24) + read("next", 0, 8, 60));
        var out = run("sam-merge", list("a.sam", "b.sam"), "ties", 0);
        assertEquals(List.of("z", "a", "fwdB", "revA", "revB", "next", "last"), names(out));
    }

    @Test void danglingTagsAreReportedEvenWhenOtherLanesDeclareTheSameIds() throws IOException {
        write("a.sam", HEADER + "orphan\t0\tchr1\t3\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:lane\tPG:Z:child\tZZ:Z:keep\n");
        write("b.sam", lane("B"));
        var out = run("sam-merge", list("a.sam", "b.sam"), "orphan", 0);
        metric(out, "unresolved_input_rg_pg_tags", 2);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        var orphan = records(out).get(0);
        assertNull(orphan.getAttribute("RG"));
        assertNull(orphan.getAttribute("PG"));
        assertEquals("keep", orphan.getStringAttribute("ZZ"));
    }

    @Test void exactMapqAndQueryLengthWorkInViewAndDuringMerge() throws IOException {
        // Nine query bases including hard clips. A deletion contributes only to reference span.
        Path a = write("a.sam", HEADER
                + "long\t0\tchr1\t97\t60\t3H2S1M1I1M1D1M\t*\t0\t0\tACGTAC\tIIIIII\n"
                + "short\t0\tchr1\t99\t60\t2H2S1M1I1M3D1M\t*\t0\t0\tACGTAC\tIIIIII\n"
                + "star\t0\tchr1\t101\t255\t9M\t*\t0\t0\tACGTACGTA\tIIIIIIIII\n");
        write("b.sam", HEADER + "edge\t0\tchr1\t110\t60\t9M\t*\t0\t0\tACGTACGTA\tIIIIIIIII\n"
                + "outside\t0\tchr1\t111\t60\t9M\t*\t0\t0\tACGTACGTA\tIIIIIIIII\n");
        String[] flags = {"--region", "chr1:100-110", "--exact-mapq", "60", "--min-query-length", "9"};
        assertEquals(List.of("long"), names(run("sam-view", a, "view", 0, flags)));
        var out = run("sam-merge", list("a.sam", "b.sam"), "selected", 0, flags);
        assertEquals(List.of("long", "edge"), names(out));
        metric(out, "input_records", 5);
        metric(out, "output_records", 2);
        assertEquals(List.of("star"), names(run("sam-view", a, "star", 0, "--exact-mapq", "255")));
    }

    @Test void flagMasksDistinguishAnyFromAllAndAnEmptySelectionIsValid() throws IOException {
        var a = write("mask.sam", HEADER + read("normal", 0, 1, 60) + read("qc", 512, 2, 60)
                + read("dup", 1024, 3, 60) + read("both", 1536, 4, 60));
        var input = list("mask.sam");
        assertEquals(List.of("qc", "dup"), names(run("sam-merge", input, "xor", 0,
                "--require-any-flags", "1536", "--exclude-all-flags", "1536")));
        assertEquals(List.of("qc"), names(run("sam-view", a, "qc", 0,
                "--require-flags", "512", "--exclude-flags", "1024")));
        var empty = run("sam-merge", input, "empty", 0, "--min-mapq", "61");
        assertTrue(names(empty).isEmpty());
        metric(empty, "output_records", 0);
        assertFalse(Files.readString(empty.resolve("WARNINGS.md")).isBlank());
    }

    @Test void inputOrderIsCheckedEvenWhenTheOffendingRecordIsFilteredOut() throws IOException {
        write("a.sam", HEADER + read("a", 0, 1, 60) + read("b", 0, 20, 60) + read("c", 0, 3, 0));
        write("b.sam", HEADER + read("other", 0, 2, 60));
        reject("late", list("a.sam", "b.sam"), 2, "--min-mapq", "20", "--create-index", "true");
    }

    @Test void missingFilesAndInvalidDictionariesNeverPublishAnAlignment() throws IOException {
        write("a.sam", HEADER + read("a", 0, 1, 60));
        write("conflict.sam", HEADER.replace("LN:1000", "LN:2000"));
        reject("absent", list("a.sam", "missing.sam"), 3);
        reject("length", list("a.sam", "conflict.sam"), 2);
        reject("empty-list", write("empty.txt", ""), 2);
        run("sam-merge", list("a.sam"), "conflicting-quality", 2, "--exact-mapq", "60", "--min-mapq", "10");
    }
}
