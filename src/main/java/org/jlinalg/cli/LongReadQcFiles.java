/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Base64;

/** FASTQ admission and an ordered, per-input audit of Porechop's single-file output. */
final class LongReadQcFiles {
    private LongReadQcFiles() {}

    private static final FastpFastq.Limits LIMITS = new FastpFastq.Limits(
            1_000_000_000_000L, 4_000_000_000_000L, 1_000_000_000L, 1_000_000_000_000L, 1_000_000, 16_384);

    static FastpFastq.Reader reader(Path file) throws IOException {
        return new FastpFastq.Reader(file, LIMITS, FastpFastq.Encoding.PHRED33, FastpFastq.Alphabet.UPPER_ACGTN,
                FastpFastq.Plus.MATCH_FIRST_TOKEN_OR_EMPTY, false, () -> {});
    }

    private static FastpFastq.Read next(FastpFastq.Reader reader) throws IOException {
        FastpFastq.Read read = reader.next();
        if (read == null) {
            if (reader.completeStats().unterminatedFinalLine())
                throw new IOException("Expected a newline after the final FASTQ quality line");
        } else if (read.header().contains("\t") || read.originalPlus().contains("\t")) {
            throw new IOException("Tabs in the FASTQ header or plus line at record " + read.ordinal());
        }
        return read;
    }

    /** Reconstruct plain LF records without changing any field, including the optional plus header. */
    static long prepare(Path input, Path plain) throws IOException {
        return writeChecked(plain, (out, ids) -> {
            try (var reads = reader(input)) {
                for (var r = next(reads); r != null; r = next(reads)) {
                    index(ids, r.token());
                    out.write(r.header()); out.write('\n');
                    out.write(r.sequence()); out.write('\n');
                    out.write(r.originalPlus()); out.write('\n');
                    out.write(r.quality()); out.write('\n');
                }
                return reads.completeStats().reads();
            }
        });
    }

    static long porechop(Path plain, Path trimmed, Path decisions) throws IOException {
        return porechop(plain, trimmed, decisions, false);
    }

    static long porechop(Path plain, Path trimmed, Path decisions, boolean expectUnchanged) throws IOException {
        return writeChecked(decisions, (out, ids) -> {
            out.write("input_row\tread_id\toriginal_length\tretained_length\toutput_records\tstatus\n");
            try (var originals = reader(plain); var results = reader(trimmed)) {
                var part = next(results);
                for (var source = next(originals); source != null; source = next(originals)) {
                    index(ids, source.token());
                    int pieces = 0, retained = 0, from = 0;
                    String status = "removed";
                    // Porechop strips terminal header spaces, preserving interior spaces and metadata.
                    String header = source.header().stripTrailing();
                    if (part != null && part.header().equals(header)) {
                        match(source, part, 0);
                        pieces = 1;
                        retained = part.sequence().length();
                        status = retained == source.sequence().length() ? "unchanged" : "trimmed";
                        part = next(results);
                    } else {
                        // A split may leave just one numbered part after short pieces are removed.
                        int space = header.indexOf(' ');
                        String prefix = (space < 0 ? header : header.substring(0, space)) + "_";
                        String metadata = space < 0 ? "" : header.substring(space);
                        while (part != null && part.header().equals(prefix + (pieces + 1) + metadata)) {
                            index(ids, part.token());
                            from = match(source, part, from) + 1; // A split consumes at least one intervening base.
                            retained += part.sequence().length();
                            pieces++;
                            status = "split";
                            part = next(results);
                        }
                    }
                    if (expectUnchanged && !"unchanged".equals(status))
                        throw new IOException("Porechop reported no adapters but changed or lost input record "
                                + source.ordinal() + ". Check conversion.log and output integrity");
                    out.write(source.ordinal() + "\t" + source.token() + "\t" + source.sequence().length()
                            + "\t" + retained + "\t" + pieces + "\t" + status + "\n");
                }
                if (part != null)
                    throw new IOException("Unknown, reordered or incorrectly numbered Porechop output at record "
                            + part.ordinal() + ". Check the original input and full headers");
                return results.completeStats().reads();
            }
        });
    }

    // Find the earliest matching interval of (base, quality) pairs. Repeated substrings are normal.
    // KMP keeps work linear even for long low-complexity reads. No inferred coordinates are reported.
    private static int match(FastpFastq.Read source, FastpFastq.Read part, int from) throws IOException {
        int size = part.sequence().length();
        if (from == 0 && source.sequence().equals(part.sequence()) && source.quality().equals(part.quality()))
            return size;
        int[] fallback = new int[size];
        for (int i = 1, j = 0; i < size; i++) {
            while (j > 0 && !same(part, i, part, j)) j = fallback[j - 1];
            if (same(part, i, part, j)) j++;
            fallback[i] = j;
        }
        for (int i = from, j = 0; i < source.sequence().length(); i++) {
            while (j > 0 && !same(source, i, part, j)) j = fallback[j - 1];
            if (same(source, i, part, j) && ++j == size) return i + 1;
        }
        throw new IOException("Output record " + part.ordinal()
                + " does not preserve an ordered sequence and quality interval from input row " + source.ordinal());
    }

    private static boolean same(FastpFastq.Read a, int i, FastpFastq.Read b, int j) {
        return a.sequence().charAt(i) == b.sequence().charAt(j)
                && a.quality().charAt(i) == b.quality().charAt(j);
    }

    @FunctionalInterface
    private interface Rows {
        long write(BufferedWriter out, BufferedWriter ids) throws IOException;
    }

    // ASCII keys are lossless for UTF-8 identifiers. Include emitted split IDs alongside originals
    // so a later original named like an earlier split is never silently counted as removed.
    private static void index(BufferedWriter ids, String token) throws IOException {
        ids.write(Base64.getEncoder().encodeToString(token.getBytes(StandardCharsets.UTF_8)));
        ids.write('\n');
    }

    private static long writeChecked(Path target, Rows task) throws IOException {
        Path dir = Files.createTempDirectory(target.toAbsolutePath().getParent().toRealPath(), ".read-qc-");
        try {
            Path result = dir.resolve("result"), index = dir.resolve("ids");
            long count;
            try (var out = Files.newBufferedWriter(result, StandardOpenOption.CREATE_NEW);
                 var keys = FastpSort.writer(index)) {
                count = task.write(out, keys);
            }
            long memory = Math.min(32L << 20, Runtime.getRuntime().maxMemory() / 4);
            var limits = new FastpSort.Limits(memory, 65_536, 2_000_000_000L, 100_000);
            var sorted = FastpSort.sort(index, dir.resolve("sort"), limits, () -> {}, () -> {});
            try (var keys = Files.newBufferedReader(sorted.path(), StandardCharsets.US_ASCII)) {
                String last = null;
                for (String key; (key = keys.readLine()) != null; last = key) {
                    if (key.equals(last))
                        throw new IOException("Duplicate FASTQ first token or ambiguous Porechop split identifier");
                }
            }
            Files.move(result, target);
            return count;
        } finally {
            FollowupSupport.removeTree(dir);
        }
    }
}
