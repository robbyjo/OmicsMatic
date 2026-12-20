/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.Closeable;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

/** Streaming validation of the two original, uncompressed P247 ART Illumina HS25 FASTQs. */
final class ArtIlluminaReads {
    private ArtIlluminaReads() {}

    private static final int LENGTH = 150;
    static record Stats(long pairs, long bases, long q30, long ambiguous) {}

    static Stats check(Path first, Path second) throws IOException {
        if (!Files.isRegularFile(first) || !Files.isRegularFile(second) || Files.isSameFile(first, second))
            throw new IOException("Require two distinct ART Illumina FASTQ files.");
        try (var left = new Mate(first, 1); var right = new Mate(second, 2)) {
            long pairs = 0;
            while (true) {
                boolean a = left.next(pairs + 1);
                boolean b = right.next(pairs + 1);
                if (a != b)
                    throw new IOException("Missing ART Illumina mate " + (a ? 2 : 1) + " at record " + (pairs + 1) + ".");
                if (!a) return new Stats(pairs, pairs * (2L * LENGTH), left.q30 + right.q30,
                        left.ambiguous + right.ambiguous);
                if (!Arrays.equals(left.header, 0, left.idLength, right.header, 0, right.idLength))
                    throw new IOException("ART Illumina identifiers differ at record " + (pairs + 1) + ". Check mate order.");
                // Identifiers can recur in independently simulated inputs. Retain every pair.
                pairs++;
            }
        }
    }

    private static final class Mate implements Closeable {
        private final InputStream input;
        private final int mate;
        private final byte[] buffer = new byte[65_536];
        private final byte[] header = new byte[65_536];
        private int pos, limit, idLength;
        private long record, q30, ambiguous;

        Mate(Path file, int mate) throws IOException {
            this.mate = mate;
            input = Files.newInputStream(file);
        }

        private IOException invalid(String reason) {
            return new IOException("ART Illumina FASTQ mate " + mate + " at record " + record + ". " + reason);
        }

        private int read() throws IOException {
            if (pos >= limit) {
                if (limit < 0) return -1;
                limit = input.read(buffer);
                pos = 0;
                if (limit < 0) return -1;
            }
            return buffer[pos++] & 255;
        }

        private void end(int c, String reason) throws IOException {
            if (c == '\r') c = read();
            if (c != '\n') throw invalid(reason);
        }

        boolean next(long number) throws IOException {
            record = number;
            int c = read();
            if (c < 0) return false;
            if (c != '@') throw invalid("Expected @ at the start of a plain four-line record.");
            int size = 0;
            while ((c = read()) != '\n' && c != '\r') {
                if (c < 33 || c > 126 || size == header.length)
                    throw invalid("Expected a printable ASCII read name of at most 65536 bytes.");
                header[size++] = (byte)c;
            }
            end(c, "Require LF or CRLF after the read name.");
            idLength = size - 2;
            if (idLength < 1 || header[idLength] != '/' || header[idLength + 1] != '0' + mate)
                throw invalid("Check the read identifier and /" + mate + " suffix.");
            for (int i = 0; i < LENGTH; i++) {
                switch (read()) {
                    case 'A', 'C', 'G', 'T' -> {}
                    case 'N' -> ambiguous++;
                    default -> throw invalid("Require 150 uppercase A, C, G, T or N bases.");
                }
            }
            end(read(), "Require exactly 150 bases followed by LF or CRLF.");
            if (read() != '+') throw invalid("Expected a bare + separator.");
            end(read(), "Expected a bare + separator followed by LF or CRLF.");
            for (int i = 0; i < LENGTH; i++) {
                int q = read();
                if (q < 33 || q > 126) throw invalid("Require 150 printable Phred+33 qualities.");
                if (q >= 33 + 30) q30++;
            }
            end(read(), "Require exactly 150 qualities followed by LF or CRLF.");
            return true;
        }

        @Override public void close() throws IOException {
            input.close();
        }
    }
}
