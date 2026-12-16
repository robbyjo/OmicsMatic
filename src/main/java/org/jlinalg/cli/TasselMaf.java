/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;

/** Streaming reader for aligned reference/query sequence pairs in UCSC MAF. */
final class TasselMaf {
    private TasselMaf() {}

    record Block(long number, long line, String header, Row reference, Row query) {}

    @FunctionalInterface
    interface Visitor {
        void accept(Block block) throws IOException;
    }

    record Row(String source, long start, long size, String strand, long sourceSize, String sequence) {
        static Row parse(String line, long lineNumber) throws IOException {
            String[] f = line.split("\\s+");
            if (f.length != 7) throw invalid(lineNumber, "an s row needs seven fields");
            try {
                long start = Long.parseLong(f[2]), length = Long.parseLong(f[3]), size = Long.parseLong(f[5]);
                if (start < 0 || length < 0 || size < 1 || start > size || length > size - start)
                    throw invalid(lineNumber, "sequence coordinates exceed the declared source length");
                if (!f[4].equals("+") && !f[4].equals("-")) throw invalid(lineNumber, "invalid strand");
                long ungapped = 0;
                String text = f[6];
                for (int i = 0; i < text.length(); i++)
                    if (text.charAt(i) > 127) throw invalid(lineNumber, "non-ASCII alignment character");
                String sequence = text.toUpperCase(java.util.Locale.ROOT);
                for (int i = 0; i < sequence.length(); i++) {
                    char base = sequence.charAt(i);
                    if ("ACGTRYSWKMBDHVN-".indexOf(base) < 0)
                        throw invalid(lineNumber, "unsupported alignment character " + base);
                    if (base != '-') ungapped++;
                }
                if (ungapped != length) throw invalid(lineNumber, "ungapped base count differs from declared length");
                return new Row(f[1], start, length, f[4], size, sequence);
            } catch (NumberFormatException ex) {
                throw invalid(lineNumber, "invalid integer sequence coordinate");
            }
        }
    }

    private static IOException invalid(long line, String reason) {
        return new IOException("Invalid pairwise MAF at line " + line + ": " + reason);
    }

    static void read(Path path, Visitor visitor) throws IOException {
        try (var input = FollowupSupport.textReader(path)) {
            int sequences = 0;
            long block = 0, blockLine = 0, lineNumber = 0;
            Row reference = null;
            String header = "", line;
            while ((line = input.readLine()) != null) {
                lineNumber++;
                line = line.strip();
                if (line.isEmpty() || line.startsWith("#")) continue;
                if (block == 0 && (line.startsWith("track ") || line.startsWith("browser "))) continue;
                if (line.length() > 1 && !Character.isWhitespace(line.charAt(1)))
                    throw invalid(lineNumber, "expected an MAF record type");
                switch (line.charAt(0)) {
                    case 'a' -> {
                        if (block != 0 && sequences != 2) throw invalid(blockLine, "block needs two s rows");
                        block++;
                        blockLine = lineNumber;
                        header = line;
                        sequences = 0;
                        reference = null;
                    }
                    case 's' -> {
                        if (block == 0) throw invalid(lineNumber, "sequence precedes an a block");
                        if (sequences == 2) throw invalid(lineNumber, "more than two sequences in a pairwise block");
                        Row row = Row.parse(line, lineNumber);
                        if (sequences == 0) {
                            reference = row;
                        } else {
                            if (reference.sequence().length() != row.sequence().length())
                                throw invalid(lineNumber, "aligned row widths differ");
                            for (int i = 0; i < row.sequence().length(); i++) {
                                if (reference.sequence().charAt(i) == '-' && row.sequence().charAt(i) == '-')
                                    throw invalid(lineNumber, "column has gaps in both sequences");
                            }
                            visitor.accept(new Block(block, blockLine, header, reference, row));
                            reference = null;
                        }
                        sequences++;
                    }
                    case 'i', 'q', 'e' -> {
                        if (block == 0) throw invalid(lineNumber, "ancillary record outside an alignment block");
                    }
                    default -> throw invalid(lineNumber, "unrecognized MAF record " + line.charAt(0));
                }
            }
            if (block == 0) throw new IOException("MAF contains no alignment blocks. Supply a nonempty pairwise alignment");
            if (sequences != 2) throw invalid(blockLine, "incomplete final pairwise alignment");
        }
    }
}
