/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.Closeable;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Iterator;
import java.util.List;
import java.util.zip.GZIPInputStream;
import org.apache.commons.compress.compressors.bzip2.BZip2CompressorInputStream;

/** Stream the kseq record conventions used by the historical MEGAHIT tools. */
final class MegaHitSequences {
    @FunctionalInterface
    interface Visitor {
        void accept(String name, String comment, String sequence, boolean fastq) throws IOException;
    }

    record Scan(long records, boolean truncatedQuality, long missingComments) {}

    /** Files form a continuous decoded byte stream, as when piping ordered sequence inputs to the utilities. */
    private static final class Cursor implements Closeable {
        private final Iterator<Path> files;
        private final byte[] buffer = new byte[65536];
        private InputStream input;
        private int index, limit;

        Cursor(List<Path> paths) { files = paths.iterator(); }

        private static InputStream open(Path file) throws IOException {
            var raw = new BufferedInputStream(Files.newInputStream(file));
            try {
                raw.mark(4);
                int a = raw.read(), b = raw.read(), c = raw.read();
                raw.reset();
                if (a == 31 && b == 139) return new GZIPInputStream(raw, 65536);
                if (a == 'B' && b == 'Z' && c == 'h') return new BZip2CompressorInputStream(raw, true);
                return raw;
            } catch (IOException | RuntimeException failure) {
                raw.close();
                throw failure;
            }
        }

        private boolean refill() throws IOException {
            while (index >= limit) {
                if (input == null) {
                    if (!files.hasNext()) return false;
                    input = open(files.next());
                }
                index = 0;
                limit = input.read(buffer);
                if (limit < 0) {
                    input.close();
                    input = null;
                }
            }
            return true;
        }

        int get() throws IOException { return refill() ? buffer[index++] & 255 : -1; }

        /** Append through the next LF or EOF. kseq removes a final CR only when accumulated length exceeds one. */
        boolean line(StringBuilder value) throws IOException {
            boolean any = false;
            while (refill()) {
                any = true;
                int begin = index;
                while (index < limit && buffer[index] != '\n') index++;
                if (index > begin) value.append(new String(buffer, begin, index - begin, StandardCharsets.ISO_8859_1));
                if (index < limit) {
                    index++;
                    break;
                }
            }
            if (any && value.length() > 1 && value.charAt(value.length() - 1) == '\r')
                value.setLength(value.length() - 1);
            return any;
        }

        @Override public void close() throws IOException { if (input != null) input.close(); }
    }

    static Scan scan(List<Path> files, Visitor visitor) throws IOException {
        long records = 0, missingComments = 0;
        int marker = -1;
        String previousComment = null;
        var name = new StringBuilder();
        var text = new StringBuilder();
        var qual = new StringBuilder();
        try (var cursor = new Cursor(files)) {
            while (true) {
                if (marker < 0) {
                    do { marker = cursor.get(); } while (marker >= 0 && marker != '>' && marker != '@');
                }
                if (marker < 0) return new Scan(records, false, missingComments);
                name.setLength(0);
                int c = cursor.get();
                if (c < 0) return new Scan(records, false, missingComments);
                while (c >= 0 && c != ' ' && !(c >= 9 && c <= 13)) {
                    name.append((char)c);
                    c = cursor.get();
                }
                if (c != '\n' && c >= 0) {
                    text.setLength(0);
                    if (cursor.line(text)) previousComment = text.toString();
                } else {
                    // kseq resets the comment length; the C utility still prints the previous character buffer.
                    missingComments++;
                }
                text.setLength(0);
                while ((marker = cursor.get()) >= 0 && marker != '>' && marker != '@' && marker != '+') {
                    if (marker == '\n') continue;
                    text.append((char)marker);
                    cursor.line(text);
                }
                boolean fastq = marker == '+';
                if (fastq) {
                    while ((c = cursor.get()) >= 0 && c != '\n') { /* discard the plus-line identifier */ }
                    if (c < 0) return new Scan(records, true, missingComments);
                    qual.setLength(0);
                    while (cursor.line(qual) && qual.length() < text.length()) { /* wrapped qualities */ }
                    if (qual.length() != text.length()) return new Scan(records, true, missingComments);
                    marker = -1;
                }
                visitor.accept(name.toString(), previousComment, text.toString(), fastq);
                records++;
            }
        }
    }

    private MegaHitSequences() {}
}
