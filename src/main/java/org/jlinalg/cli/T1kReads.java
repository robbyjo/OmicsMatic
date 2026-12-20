/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.Closeable;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

/** Streaming admission for T1K paired short reads. Never rewrite names, sequences or qualities. */
final class T1kReads {
    private T1kReads() {}

    private static final int MAX_LINE = 16_384;
    private static final int MAX_READ = 1_024;

    static long check(Path read1, Path read2) throws IOException {
        if (!Files.isRegularFile(read1) || !Files.isRegularFile(read2))
            throw new IOException("Supply two readable regular FASTQ files.");
        if (Files.isSameFile(read1, read2))
            throw new IOException("Supply distinct files for FASTQ mates 1 and 2.");
        try (var first = new Reader(read1, 1); var second = new Reader(read2, 2)) {
            long pairs = 0;
            while (true) {
                boolean a = first.next(pairs + 1);
                boolean b = second.next(pairs + 1);
                if (a != b)
                    throw new IOException("FASTQ record " + (pairs + 1) + " is missing mate " + (a ? 2 : 1) + ".");
                if (!a) return pairs;
                if (first.suffix != second.suffix || first.commentMate != second.commentMate)
                    throw new IOException("Inconsistent FASTQ mate markers at record " + (pairs + 1) + ".");
                if (!Arrays.equals(first.header, 1, first.idEnd, second.header, 1, second.idEnd))
                    throw new IOException("FASTQ identifiers differ at record " + (pairs + 1) + ". Check mate order.");
                pairs++;
            }
        }
    }

    private static InputStream open(Path path) throws IOException {
        var raw = new BufferedInputStream(Files.newInputStream(path));
        try {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            // RepeatGzip checks every member's CRC and size, including otherwise empty files.
            return gzip ? new RepeatGzip(raw, () -> {}) : raw;
        } catch (IOException | RuntimeException failure) {
            raw.close();
            throw failure;
        }
    }

    private static final class Reader implements Closeable {
        private final int mate;
        private final InputStream input;
        private final byte[] chunk = new byte[65_536];
        private final byte[] header = new byte[MAX_LINE];
        private final byte[] data = new byte[MAX_LINE];
        private int offset, available, idEnd;
        private boolean suffix, commentMate;
        private long record;

        Reader(Path path, int mate) throws IOException {
            this.mate = mate;
            this.input = open(path);
        }

        private IOException invalid(String message) {
            return new IOException("FASTQ mate " + mate + " at record " + record + ". " + message);
        }

        private int octet() throws IOException {
            if (offset == available) {
                try {
                    available = input.read(chunk);
                } catch (IOException failure) {
                    throw invalid("Read failed. Check file integrity, gzip members and checksums.");
                }
                offset = 0;
            }
            return available < 0 ? -1 : chunk[offset++] & 255;
        }

        /** LF or CRLF. A full final quality line can also end at physical EOF. */
        private int line(byte[] dest, int limit) throws IOException {
            int length = 0;
            while (true) {
                int c = octet();
                if (c == -1) return length == 0 ? -1 : length;
                if (c == '\n') return length;
                if (c == '\r') {
                    if (octet() != '\n') throw invalid("Use LF or CRLF line endings.");
                    return length;
                }
                if (length == limit) throw invalid("A line exceeds the " + limit + "-byte limit.");
                dest[length++] = (byte)c;
            }
        }

        private static boolean space(byte c) {
            return c == ' ' || c == '\t';
        }

        private int identifier(int length) throws IOException {
            if (length < 2 || header[0] != '@' || space(header[1]))
                throw invalid("Require @ followed by a nonempty identifier.");
            for (int i = 1; i < length; i++) {
                if (!space(header[i]) && (header[i] < 33 || header[i] > 126))
                    throw invalid("Use printable ASCII identifiers and comments.");
            }
            int end = 1;
            while (end < length && !space(header[end])) end++;
            suffix = end >= 3 && header[end - 2] == '/' && digit(header[end - 1]);
            if (suffix && header[end - 1] != '0' + mate)
                throw invalid("Check the /1 and /2 mate suffixes.");
            idEnd = suffix ? end - 2 : end;
            if (idEnd == 1) throw invalid("Missing identifier before the mate suffix.");

            int pos = end;
            while (pos < length && space(header[pos])) pos++;
            commentMate = pos < length && digit(header[pos])
                    && (pos + 1 == length || header[pos + 1] == ':' || space(header[pos + 1]));
            if (commentMate && header[pos] != '0' + mate)
                throw invalid("Check the mate number in the Illumina comment.");
            return end;
        }

        private static boolean digit(byte c) {
            return c >= '0' && c <= '9';
        }

        boolean next(long number) throws IOException {
            record = number;
            int length = line(header, MAX_LINE);
            if (length < 0) return false;
            int token = identifier(length);
            int bases = line(data, MAX_READ);
            if (bases < 1) throw invalid("Missing or empty sequence. Supply unwrapped four-line FASTQ.");
            for (int i = 0; i < bases; i++) {
                if ("ACGTN".indexOf(data[i]) < 0) throw invalid("Require uppercase A, C, G, T or N bases.");
            }
            int separator = line(data, MAX_LINE);
            if (separator < 1 || data[0] != '+') throw invalid("Missing + line. Supply unwrapped four-line FASTQ.");
            if (separator > 1 && ((separator != token && separator != length)
                    || !Arrays.equals(header, 1, separator, data, 1, separator)))
                throw invalid("Use + alone or repeat the exact read identifier or full header after +.");
            int qualities = line(data, MAX_READ);
            if (qualities != bases) throw invalid("Require one Phred+33 quality character per base.");
            for (int i = 0; i < qualities; i++) {
                if (data[i] < 33 || data[i] > 126) throw invalid("Require printable Phred+33 ASCII qualities.");
            }
            return true;
        }

        @Override public void close() throws IOException {
            input.close();
        }
    }
}
