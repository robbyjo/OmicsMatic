/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class JellyfishCliTest {
    @TempDir Path dir;
    private static final String HEADER = "id\tstart0\tcanonical_kmer\traw_count";

    private static String invoke(int code, String... args) {
        var stdout = new ByteArrayOutputStream();
        var stderr = new ByteArrayOutputStream();
        try (var out = new PrintStream(stdout, true, StandardCharsets.UTF_8);
             var err = new PrintStream(stderr, true, StandardCharsets.UTF_8)) {
            int actual = JellyfishCli.run(args, out, err);
            String messages = stderr.toString(StandardCharsets.UTF_8);
            assertEquals(code, actual, messages);
            if (code != 0) assertTrue(messages.contains(code == 3 ? "SKIP3" : "FAIL2"), messages);
        }
        return stdout.toString(StandardCharsets.UTF_8);
    }

    private static String status(Path output, String state, int code) throws IOException {
        String json = Files.readString(output.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(json.contains("\"status\":\"" + state + "\""), json);
        assertTrue(json.contains("\"exit_code\":" + code), json);
        String warning = Files.readString(output.resolve("WARNINGS.md"));
        if (code != 0) {
            assertTrue(warning.contains(code == 3 ? "SKIP3" : "FAIL2"), warning);
            assertFalse(Files.exists(output.resolve("counts.jf")));
            assertFalse(Files.exists(output.resolve("query.tsv")));
        }
        return warning;
    }

    private Path count(Path ref, String name, String state, String... options) throws IOException {
        Path output = dir.resolve(name);
        var args = new ArrayList<>(List.of("count", "--reference", ref.toString(), "--out", output.toString(),
                "--memory-mib", "1"));
        args.addAll(List.of(options));
        invoke(0, args.toArray(String[]::new));
        status(output, state, 0);
        List<String> stats = Files.readAllLines(output.resolve("stats.tsv"));
        assertEquals(2, stats.size());
        assertEquals(stats.get(0).split("\t", -1).length, stats.get(1).split("\t", -1).length);
        Path db = output.resolve("counts.jf");
        assertEquals(state.equals("completed"), Files.isRegularFile(db));
        return db;
    }

    private Path query(Path db, Path input, String name) throws IOException {
        Path output = dir.resolve(name);
        invoke(0, "query", "--database", db.toString(), "--input", input.toString(), "--out", output.toString());
        status(output, "completed", 0);
        return output.resolve("query.tsv");
    }

    private Path gzip(String name, String text) throws IOException {
        Path file = dir.resolve(name);
        try (var stream = new GZIPOutputStream(Files.newOutputStream(file))) {
            stream.write(text.getBytes(StandardCharsets.US_ASCII));
        }
        return file;
    }

    @Test void helpDocumentsMethodsAndInputPolicy() {
        String help = invoke(0, "--help");
        for (String part : List.of("count", "query", "verify", "--reference", "--database", "--input",
                "--lower-count", "--out-counter-len", "--out")) assertTrue(help.contains(part), part);
    }

    @Test void defaultWordLengthJoinsReverseComplementsAndVerifyChecksDatabase() throws IOException {
        String a = "A".repeat(25), c = "C".repeat(25);
        Path ref = gzip("human reference.fa.gz", ">one first\n" + a + "\n>two\n" + "t".repeat(25)
                + "\n>three\n" + c);
        Path db = count(ref, "default counts", "completed");
        try (var table = JellyfishDatabase.open(db)) {
            assertEquals(25, table.k());
            assertEquals(4, table.counterBytes());
            assertEquals(2, table.records());
        }
        Path input = gzip("query.fa.gz", ">alpha description\n" + a + "\n>beta\tcomment\n" + "g".repeat(25));
        assertEquals(List.of(HEADER, "alpha\t0\t" + a + "\t2", "beta\t0\t" + c + "\t1"),
                Files.readAllLines(query(db, input, "answers")));
        Path verified = dir.resolve("verified");
        invoke(0, "verify", "--database", db.toString(), "--out", verified.toString());
        status(verified, "completed", 0);
    }

    @Test void crlfBreaksWindowsButDoesNotConsumeBaseOffsets() throws IOException {
        String sequence = ">alpha description\naa\nAA\nTTT\n>beta\nCGT\n";
        Path lf = Files.writeString(dir.resolve("lf.fa"), sequence);
        Path crlf = gzip("crlf.fa.gz", sequence.replace("\n", "\r\n"));
        Path joined = count(lf, "joined", "completed", "--k", "3");
        Path broken = count(crlf, "broken", "completed", "--k", "3");
        assertTrue(Files.readString(broken.resolveSibling("WARNINGS.md")).contains("CRLF"));
        Path result = query(joined, crlf, "crlf-query");
        assertTrue(Files.readString(result.resolveSibling("WARNINGS.md")).contains("CRLF"));
        assertEquals(List.of(HEADER, "alpha\t4\tAAA\t3", "beta\t0\tACG\t1"), Files.readAllLines(result));
        assertEquals(List.of(HEADER, "alpha\t0\tAAA\t1", "alpha\t1\tAAA\t1", "alpha\t2\tAAT\t0",
                "alpha\t3\tAAT\t0", "alpha\t4\tAAA\t1", "beta\t0\tACG\t1"),
                Files.readAllLines(query(broken, lf, "lf-query")));
    }

    @Test void rawQueryIncludesZeroCountsAndDoesNotApplyAPanelFloor() throws IOException {
        Path ref = Files.writeString(dir.resolve("input.fa"), ">repeat\n" + "A".repeat(258)
                + "\n>single\nAAC\n>twice\nCCCNGGG\n");
        Path db = count(ref, "filtered", "completed", "--k", "3", "--lower-count", "2", "--out-counter-len", "1");
        try (var table = JellyfishDatabase.open(db)) {
            table.verify();
            assertEquals(1, table.counterBytes());
            assertEquals(2, table.records());
        }
        Path lookup = Files.writeString(dir.resolve("lookup.fa"), ">q\nTTTNAACNGGGNACG");
        assertEquals(List.of(HEADER, "q\t0\tAAA\t255", "q\t4\tAAC\t0", "q\t8\tCCC\t2", "q\t12\tACG\t0"),
                Files.readAllLines(query(db, lookup, "raw")));
    }

    // Independent string oracle. Do not reuse the production rolling encoder or database reader here.
    private static String canonical(String sequence, int start, int length) {
        String forward = sequence.substring(start, start + length).toUpperCase(Locale.ROOT);
        var reverse = new StringBuilder(length);
        for (int i = length - 1; i >= 0; i--) {
            int base = "ACGT".indexOf(forward.charAt(i));
            if (base < 0) return null;
            reverse.append("TGCA".charAt(base));
        }
        return forward.compareTo(reverse.toString()) <= 0 ? forward : reverse.toString();
    }

    @Test void longWrappedAndUnwrappedFastaMatchesIndependentPerWindowOracle() throws IOException {
        int k = 31;
        Random random = new Random(247);
        var motif = new StringBuilder();
        for (int i = 0; i < 1021; i++) motif.append("AcGt".charAt(random.nextInt(4)));
        String raw = motif.toString().repeat(137);
        String sequence = raw.substring(0, 66000) + "NrYsWkMbDhV" + raw.substring(66000);
        Path reference = gzip("ref.fa.gz", ">ref\n" + sequence);
        Path input = Files.writeString(dir.resolve("wrapped.fa"),
                ">chr22\n" + sequence.substring(0, 65523) + "\n" + sequence.substring(65523));
        Map<String,Long> expected = new HashMap<>();
        for (int i = 0; i <= sequence.length() - k; i++) {
            String key = canonical(sequence, i, k);
            if (key != null) expected.merge(key, 1L, Long::sum);
        }
        Path db = count(reference, "k31", "completed", "--k", Integer.toString(k));
        try (var in = Files.newBufferedReader(query(db, input, "long-query"))) {
            assertEquals(HEADER, in.readLine());
            for (int i = 0; i <= sequence.length() - k; i++) {
                String key = canonical(sequence, i, k);
                if (key != null) assertEquals("chr22\t" + i + "\t" + key + "\t" + expected.get(key), in.readLine());
            }
            assertNull(in.readLine());
        }
    }

    @Test void noWordAndNoQualifyingWordAreBothNoResult() throws IOException {
        Path shortRef = Files.writeString(dir.resolve("short.fa"), ">a\nAA\n>b\nT\n>c\nNRYN\n");
        Path one = count(shortRef, "empty", "no_result", "--k", "3");
        assertTrue(Files.readString(one.resolveSibling("WARNINGS.md")).contains("NO_RESULT"));
        Path single = Files.writeString(dir.resolve("single.fa"), ">chr1\nACG\n");
        count(single, "below", "no_result", "--k", "3", "--lower-count", "2");
    }

    @Test void missingFilesAreSkipped() throws IOException {
        Path missing = dir.resolve("missing file");
        Path count = dir.resolve("count");
        invoke(3, "count", "--reference", missing.toString(), "--out", count.toString());
        status(count, "skipped", 3);
        Path verify = dir.resolve("verify");
        invoke(3, "verify", "--database", missing.toString(), "--out", verify.toString());
        status(verify, "skipped", 3);
    }

    @ParameterizedTest
    @ValueSource(strings = {"ACGT\n", ">first\nAA GT\n", ">a\nAA\tT\n", ">a\nAa*G\n",
            ">same one\nAAA\n>same two\nTTT\n", ">a\n>empty\nAAA\n", ">a\nAA\rTT\n", ">\nAAA\n"})
    void rejectedFastaProducesNoPartialDatabase(String data) throws IOException {
        Path ref = Files.writeString(dir.resolve("bad.fa"), data);
        Path output = dir.resolve("invalid");
        invoke(2, "count", "--reference", ref.toString(), "--k", "2", "--memory-mib", "1", "--out", output.toString());
        status(output, "failed", 2);
        assertEquals(data, Files.readString(ref));
    }

    @Test void failedQueryDoesNotPublishAPartialTable() throws IOException {
        Path valid = Files.writeString(dir.resolve("ref.fa"), ">ref\nACGT\n");
        Path db = count(valid, "index", "completed", "--k", "2");
        Path input = Files.writeString(dir.resolve("bad-query.fa"), ">valid\nACGT\n>bad\nAA TT\n");
        Path output = dir.resolve("failed-query");
        invoke(2, "query", "--database", db.toString(), "--input", input.toString(), "--out", output.toString());
        status(output, "failed", 2);
    }

    @Test void verifyRejectsTruncatedPayload() throws IOException {
        Path ref = Files.writeString(dir.resolve("ref.fa"), ">ref\nACGTACGT\n");
        byte[] data = Files.readAllBytes(count(ref, "good", "completed", "--k", "3"));
        Path damaged = Files.write(dir.resolve("truncated.jf"), Arrays.copyOf(data, data.length - 1));
        Path output = dir.resolve("verify");
        invoke(2, "verify", "--database", damaged.toString(), "--out", output.toString());
        status(output, "failed", 2);
    }

    @ParameterizedTest
    @ValueSource(strings = {"--k 0", "--k 32", "--k 2.5", "--k 3 --k 3", "--out-counter-len 0",
            "--out-counter-len 5", "--lower-count 0", "--lower-count -1", "--memory-mib 0",
            "--memory-mib 1025", "--unknown value", "--k"})
    void invalidOptionsFail(String bad) throws IOException {
        Path input = Files.writeString(dir.resolve("ref.fa"), ">ref\nACGT\n");
        Path output = dir.resolve("invalid");
        var options = new ArrayList<>(List.of("count", "--reference", input.toString(), "--out", output.toString()));
        options.addAll(List.of(bad.split(" ")));
        invoke(2, options.toArray(String[]::new));
        assertFalse(Files.exists(output.resolve("counts.jf")));
    }

    @Test void existingResultsAreProtected() throws IOException {
        Path reference = Files.writeString(dir.resolve("ref.fa"), ">ref\nACGTA\n");
        Path output = Files.createDirectory(dir.resolve("existing"));
        Path previous = Files.writeString(output.resolve("counts.jf"), "keep me");
        invoke(2, "count", "--reference", reference.toString(), "--k", "3", "--out", output.toString());
        assertEquals("keep me", Files.readString(previous));
        try (var files = Files.list(output)) {
            assertEquals(List.of(previous), files.toList());
        }
    }

    @Test void panelComparisonRejectsDifferentHaplotypeCounts(@org.junit.jupiter.api.io.TempDir java.nio.file.Path tmp) throws Exception {
        Path source = Files.writeString(tmp.resolve("target.fa"), ">reference\nACGTTGCAA\n");
        Path alt = Files.writeString(tmp.resolve("alleles.fa"), ">a\nACGTTGCAA\n>b\nACGCCCCAA\n");
        Path dbFile = tmp.resolve("panel.jf");
        try (var w = new JellyfishDatabase.Writer(dbFile,3,2)) { w.append(0,200); }
        Path first = tmp.resolve("first"), second = tmp.resolve("second"), wrong = tmp.resolve("wrong");
        java.util.List<String> opts = java.util.List.of("locus","--database",dbFile.toString(),"--locus",
                source.toString(),"--haplotypes",alt.toString(),"--out");
        java.io.ByteArrayOutputStream buffer = new java.io.ByteArrayOutputStream();
        try (var log = new java.io.PrintStream(buffer)) {
            var args = new java.util.ArrayList<>(opts);
            args.add(first.toString());
            assertEquals(0,JellyfishCli.run(args.toArray(String[]::new),log,log),buffer.toString());
            args.set(opts.size(),second.toString());
            args.addAll(java.util.List.of("--compare",first.resolve("kmers.bin.lz4").toString()));
            assertEquals(0,JellyfishCli.run(args.toArray(String[]::new),log,log),buffer.toString());
            Files.writeString(alt,">a\nTTTTTGCAA\n>b\nACGCCCCAA\n");
            args.set(opts.size(),wrong.toString());
            assertEquals(2,JellyfishCli.run(args.toArray(String[]::new),log,log),buffer.toString());
            assertTrue(Files.readString(wrong.resolve("WARNINGS.md")).contains("counts differ"));
            assertFalse(Files.exists(wrong.resolve("kmers.bin.lz4")));
            assertFalse(Files.exists(wrong.resolve("locus.tsv")));
        }
    }
}
