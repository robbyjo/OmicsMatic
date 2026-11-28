/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Exact source PREDICT_ALL join with bounded external byte sorting and no precomputed-score shortcut. */
final class CaddPredictAllJoin {
    private CaddPredictAllJoin() { }
    record Limits(long sourceBytes, long outputBytes, long workspaceBytes, long records,
                  int lineCharacters, long sortMemoryBytes, int maximumParts) {
        Limits {
            if (sourceBytes < 1 || outputBytes < 1 || workspaceBytes < 1 || records < 1
                    || lineCharacters < 32 || lineCharacters > 1000000)
                throw new IllegalArgumentException("Positive whole-source/join capacities and supported line bound required");
            new FastpSort.Limits(sortMemoryBytes, Math.addExact(Math.multiplyExact(lineCharacters, 8), 64), records, maximumParts);
        }
    }
    record Result(Path plaintext, long rows, long sourceBytes, long outputBytes) { }

    static Result join(Path novel, Path prescored, String originalCopyrightHeader, Path newWork,
                       Limits limits, Runnable cancellation) throws IOException {
        Objects.requireNonNull(limits); Objects.requireNonNull(cancellation);
        if (!originalCopyrightHeader.startsWith("##CADD ") || originalCopyrightHeader.chars().anyMatch(c -> c < 32 || c > 255))
            throw new IOException("Bind the exact single-line original source CADD Header configuration");
        var novelBefore = pin(novel, limits.sourceBytes(), cancellation);
        var preBefore = pin(prescored, limits.sourceBytes(), cancellation);
        if (novelBefore.bytes() > limits.sourceBytes() - preBefore.bytes()) throw new IOException("Complete CADD join source-byte capacity exceeded");
        if (!Arrays.equals(bytes(prescored, 1048576), "## Prescored variant file\n".getBytes(StandardCharsets.US_ASCII)))
            throw new IOException("PREDICT_ALL requires the complete original header-only prescore output; no cached row may bypass prediction");
        Path root = newWork.toAbsolutePath().normalize(); directory(root.getParent()); Files.createDirectory(root);
        FastpProcess.Check budget = () -> {
            cancellation.run(); long total = 0;
            try (var paths = Files.walk(root)) {
                for (var iterator = paths.iterator(); iterator.hasNext();) {
                    Path p = iterator.next();
                    if (Files.isSymbolicLink(p) || !p.toRealPath().equals(p)) throw new IOException("Changed/linked owned CADD sort scratch");
                    if (Files.isRegularFile(p, LinkOption.NOFOLLOW_LINKS)) {
                        total = Math.addExact(total, Files.size(p));
                        if (total > limits.workspaceBytes()) throw new IOException("Complete CADD external-sort workspace capacity exceeded; no subset");
                    } else if (!Files.isDirectory(p, LinkOption.NOFOLLOW_LINKS)) throw new IOException("Nonregular owned CADD join scratch");
                }
            }
        };
        Path encoded = root.resolve("encoded.tsv"); long count = 0; String header;
        try (var reader = Files.newBufferedReader(novel, StandardCharsets.ISO_8859_1);
             var writer = Files.newBufferedWriter(encoded, StandardCharsets.US_ASCII, StandardOpenOption.CREATE_NEW)) {
            header = next(reader, limits.lineCharacters());
            if (header == null || !header.startsWith("#Chrom\tPos\tRef\tAlt\t") || !header.endsWith("\tRawScore\tPHRED"))
                throw new IOException("Complete original CADD novel-score header differs");
            int columns = header.split("\t", -1).length;
            for (String line; (line = next(reader, limits.lineCharacters())) != null;) {
                if (line.startsWith("#")) continue; // original grep -v '^#'
                if (++count > limits.records()) throw new IOException("Complete original CADD join-row capacity exceeded");
                writer.write(key(line, columns)); writer.write('\n');
                if ((count & 1023) == 0) { writer.flush(); budget.verify(); }
            }
        }
        budget.verify();
        var sorted = FastpSort.sort(encoded, root.resolve("sort"),
                new FastpSort.Limits(limits.sortMemoryBytes(), Math.addExact(Math.multiplyExact(limits.lineCharacters(), 8), 64), limits.records(), limits.maximumParts()), budget, cancellation);
        if (sorted.records() != count) throw new IOException("External CADD sort changed the complete row population");
        Path result = root.resolve("joined.tsv"); long outputBytes = 0, copied = 0;
        try (var reader = Files.newBufferedReader(sorted.path(), StandardCharsets.US_ASCII);
             var writer = Files.newBufferedWriter(result, StandardCharsets.ISO_8859_1, StandardOpenOption.CREATE_NEW)) {
            for (String line : List.of(originalCopyrightHeader, header)) {
                outputBytes = Math.addExact(outputBytes, line.length() + 1L);
                if (outputBytes > limits.outputBytes()) throw new IOException("Complete CADD joined-output byte capacity exceeded");
                writer.write(line); writer.write('\n');
            }
            for (String line; (line = next(reader, Math.addExact(Math.multiplyExact(limits.lineCharacters(), 8), 64))) != null;) {
                String[] fields = line.split("\t", -1); if (fields.length != 5) throw new IOException("Malformed owned CADD sort key");
                String decoded;
                try { decoded = new String(HexFormat.of().parseHex(fields[4]), StandardCharsets.ISO_8859_1); }
                catch (IllegalArgumentException failure) { throw new IOException("Changed owned CADD encoded score row", failure); }
                if (!key(decoded, header.split("\t", -1).length).equals(line)) throw new IOException("CADD original-byte sort key no longer matches its complete row");
                outputBytes = Math.addExact(outputBytes, decoded.length() + 1L);
                if (outputBytes > limits.outputBytes()) throw new IOException("Complete CADD joined-output byte capacity exceeded");
                writer.write(decoded); writer.write('\n'); copied++;
                if ((copied & 1023) == 0) { writer.flush(); budget.verify(); }
            }
        }
        budget.verify();
        if (copied != count || !pin(novel, limits.sourceBytes(), cancellation).equals(novelBefore)
                || !pin(prescored, limits.sourceBytes(), cancellation).equals(preBefore))
            throw new IOException("Complete CADD source rows/bytes changed during native join");
        return new Result(result, count, novelBefore.bytes() + preBefore.bytes(), outputBytes);
    }

    /** LF-only source lines: no CR stripping, transcoding or unterminated-tail repair. */
    private static String next(Reader input, int maximum) throws IOException {
        var line = new StringBuilder(); int c;
        while ((c = input.read()) != -1) {
            if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("Complete CADD join interrupted");
            if (c == '\n') return line.toString();
            if (line.length() >= maximum) throw new IOException("Complete CADD join line capacity exceeded");
            line.append((char)c);
        }
        if (!line.isEmpty()) throw new IOException("Unterminated original CADD score line; retain incomplete capture");
        return null;
    }
    private static String hex(String value) throws IOException {
        if (value.chars().anyMatch(c -> c > 255)) throw new IOException("CADD byte-sort input cannot be transcoded");
        return HexFormat.of().formatHex(value.getBytes(StandardCharsets.ISO_8859_1));
    }
    /** LC_ALL=C sort -k1,1 -k2,2n -k3,3 -k4,4, including whole-line last-resort ordering. */
    private static String key(String line, int columns) throws IOException {
        String[] f = line.split("\t", -1);
        if (f.length != columns || f[0].isEmpty() || f[2].isEmpty() || f[3].isEmpty() || !f[1].matches("[0-9]+"))
            throw new IOException("Original CADD joined row has inconsistent schema or noninteger coordinate");
        for (int i = 0; i < 4; i++) if (f[i].indexOf(' ') >= 0 || f[i].indexOf('\r') >= 0)
            throw new IOException("Whitespace in a source CADD genomic sort-key field");
        int start = 0; while (start < f[1].length() - 1 && f[1].charAt(start) == '0') start++;
        String digits = f[1].substring(start), length = Integer.toString(digits.length());
        String numeric = "0000000000".substring(length.length()) + length + digits;
        return hex(f[0]) + '\t' + numeric + '\t' + hex(f[2]) + '\t' + hex(f[3]) + '\t' + hex(line);
    }
}
