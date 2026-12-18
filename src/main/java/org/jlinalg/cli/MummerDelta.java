/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.Map;
import java.util.regex.Pattern;

/** Checks the NUCMER and delta-filter outputs without retaining alignments or gap lists. */
final class MummerDelta {
    record Summary(long alignments, long pairs) {}
    private record Pair(String reference, String query) {}

    private static final Pattern SPACE = Pattern.compile("[ \\t]+");
    private final BufferedReader reader;
    private long lineNumber;

    private MummerDelta(BufferedReader reader) {
        this.reader = reader;
    }

    static Summary validate(Path delta, Map<String, Long> refLengths, Map<String, Long> queryLengths)
            throws IOException {
        if (!Files.isRegularFile(delta, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Missing or invalid NUCMER delta file");
        // Both upstream writers terminate even a two-line, no-hit result with LF.
        try (var file = new RandomAccessFile(delta.toFile(), "r")) {
            if (file.length() == 0) throw new IOException("Empty NUCMER delta file");
            file.seek(file.length() - 1);
            if (file.read() != '\n') throw new IOException("Truncated NUCMER delta file. Missing final newline");
        }
        try (var reader = Files.newBufferedReader(delta)) {
            return new MummerDelta(reader).parse(refLengths, queryLengths);
        }
    }

    private Summary parse(Map<String, Long> refs, Map<String, Long> queries) throws IOException {
        String[] paths = fields(next(), 2);
        require(token(paths[0]) && token(paths[1]), "Expected reference and query paths");
        require("NUCMER".equals(next()), "Expected NUCMER file type");
        var pairs = new HashSet<Pair>();
        long alignments = 0;
        String line = next();
        while (line != null) {
            require(line.startsWith(">"), "Expected a sequence pair header");
            String[] f = fields(line.substring(1), 4);
            require(token(f[0]) && token(f[1]), "Invalid sequence identifier");
            long ref = number(f[2]), query = number(f[3]);
            require(ref > 0 && Long.valueOf(ref).equals(refs.get(f[0])), "Check reference ID and length");
            require(query > 0 && Long.valueOf(query).equals(queries.get(f[1])), "Check query ID and length");
            require(pairs.add(new Pair(f[0], f[1])), "Repeated sequence pair header");
            line = next();
            require(line != null && !line.startsWith(">"), "Missing alignment after sequence pair header");
            do {
                alignment(line, ref, query);
                alignments++;
                line = next();
            } while (line != null && !line.startsWith(">"));
        }
        return new Summary(alignments, pairs.size());
    }

    private void alignment(String line, long refLength, long queryLength) throws IOException {
        String[] f = fields(line, 7);
        long r1 = number(f[0]), r2 = number(f[1]), q1 = number(f[2]), q2 = number(f[3]);
        // NUCMER writes a forward reference and either orientation of the query, one-based inclusive.
        require(r1 >= 1 && r1 <= r2 && r2 <= refLength, "Invalid forward reference interval");
        require(q1 >= 1 && q1 <= queryLength && q2 >= 1 && q2 <= queryLength, "Invalid query interval");
        long errors = number(f[4]), similarityErrors = number(f[5]);
        require(number(f[6]) == 0, "Expected zero non-alphabetic residues for nucleotide inputs");
        long ref = r2 - r1 + 1, query = Math.abs(q2 - q1) + 1;
        long paired = ref;
        for (;;) {
            String gap = next();
            require(gap != null, "Missing zero terminator in alignment");
            if (gap.equals("0")) break;
            // MUMmer4 postnuc.cc parseDelta: abs(d)-1 paired columns precede one unpaired base.
            boolean positive = !gap.startsWith("-");
            long distance = number(positive ? gap : gap.substring(1));
            require(distance > 0, "Invalid gap distance");
            long dr = positive ? distance : distance - 1;
            long dq = positive ? distance - 1 : distance;
            require(dr <= ref && dq <= query, "Gap exceeds alignment bounds");
            ref -= dr;
            query -= dq;
            if (positive) paired--;
            require(errors > 0 && similarityErrors > 0, "More gaps than reported errors");
            errors--;
            similarityErrors--;
        }
        require(ref == query, "Gap distances do not reconcile the two intervals");
        // Similarity errors can differ from mismatches, especially at ambiguous bases.
        require(errors <= paired && similarityErrors <= paired, "Error counts exceed alignment length");
    }

    private String next() throws IOException {
        lineNumber++;
        return reader.readLine();
    }

    private String[] fields(String line, int count) throws IOException {
        require(line != null, "Incomplete header");
        String[] fields = SPACE.split(line, -1);
        require(fields.length == count, "Expected " + count + " fields");
        return fields;
    }

    private static boolean token(String s) {
        return !s.isEmpty() && s.chars().noneMatch(c -> Character.isISOControl(c) || Character.isWhitespace(c));
    }

    private long number(String s) throws IOException {
        require(!s.isEmpty(), "Missing integer");
        long n = 0;
        for (int i = 0; i < s.length(); i++) {
            int digit = s.charAt(i) - '0';
            require(digit >= 0 && digit <= 9 && n <= (Long.MAX_VALUE - digit) / 10, "Invalid unsigned integer");
            n = n * 10 + digit;
        }
        return n;
    }

    private void require(boolean valid, String message) throws IOException {
        if (!valid) throw new IOException("NUCMER delta line " + lineNumber + ". " + message);
    }
}
