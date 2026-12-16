/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;

/** Sorted BED records, including the trailing fields that participate in BEDOPS ordering. */
final class BedopsRecords {
    private BedopsRecords() {}

    record Row(String chrom, long start, long end, String text, int suffix) implements Comparable<Row> {
        @Override public int compareTo(Row other) {
            int order = chrom == other.chrom ? 0 : compareText(chrom, 0, other.chrom, 0);
            if (order == 0) order = Long.compare(start, other.start);
            if (order == 0) order = Long.compare(end, other.end);
            if (order == 0) order = compareText(text, suffix, other.text, other.suffix);
            return order;
        }
    }

    /** UTF-8 lexical order agrees with Unicode scalar order, including supplementary characters. */
    static int compareText(String a, int i, String b, int j) {
        while (i < a.length() && j < b.length()) {
            int left = a.codePointAt(i), right = b.codePointAt(j);
            if (left != right) return Integer.compare(left, right);
            i += Character.charCount(left);
            j += Character.charCount(right);
        }
        return Integer.compare(a.length() - i, b.length() - j);
    }

    static final class Reader implements AutoCloseable {
        private final Path path;
        private final BufferedReader input;
        private Row last;
        private long lineNumber;

        Reader(Path path) throws IOException {
            this.path = path;
            this.input = FollowupSupport.textReader(path);
        }

        Row next() throws IOException {
            String text = input.readLine();
            if (text == null) return null;
            lineNumber++;
            int first = text.indexOf('\t'), second = text.indexOf('\t', first + 1);
            if (first < 1 || second <= first + 1) throw invalid("Expected tab-delimited BED3 or later");
            int third = text.indexOf('\t', second + 1);
            int suffix = third < 0 ? text.length() : third;
            for (int i = first + 1; i < suffix; i++) {
                if (i != second && (text.charAt(i) < '0' || text.charAt(i) > '9'))
                    throw invalid("Expected unsigned decimal BED coordinates");
            }
            long start, end;
            try {
                start = Long.parseLong(text, first + 1, second, 10);
                end = Long.parseLong(text, second + 1, suffix, 10);
            } catch (NumberFormatException err) {
                throw invalid("Invalid BED interval coordinates");
            }
            if (start < 0 || start >= end) throw invalid("Expected 0 <= start < end");
            String chrom = text.substring(0, first);
            if (last != null && chrom.equals(last.chrom())) chrom = last.chrom();
            if ((text.charAt(first+1) == '0' && second-first > 2)
                    || (text.charAt(second+1) == '0' && suffix-second > 2)) {
                String printed = chrom + "\t" + start + "\t" + end;
                text = printed + text.substring(suffix);
                suffix = printed.length();
            }
            Row row = new Row(chrom, start, end, text, suffix);
            if (last != null && last.compareTo(row) > 0) throw invalid("Input is not in BEDOPS sort order; run sort-bed");
            last = row;
            return row;
        }

        private IOException invalid(String detail) {
            return new IOException(path + ":" + lineNumber + ": " + detail);
        }

        @Override public void close() throws IOException { input.close(); }
    }
}
