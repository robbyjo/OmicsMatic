/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Map;

final class OncoScoreCounts {
    static final String COLUMNS = "gene\tCitationsGene\tCitationsGeneInCancer";
    static final long MAX_EXACT = (1L << 53) - 1;
    final boolean dated;
    final Map<String,LinkedHashMap<String,Row>> groups = new LinkedHashMap<>();

    record Row(String gene, Long total, Long cancer) {}

    private OncoScoreCounts(boolean dated) { this.dated = dated; }

    static OncoScoreCounts read(Path path) throws IOException {
        if (!Files.isRegularFile(path)) throw new java.nio.file.NoSuchFileException(path.toString());
        try (var in = IbdSegments.reader(path)) {
            String header = in.readLine();
            boolean dated = ("timepoint\t" + COLUMNS).equals(header);
            if (!dated && !COLUMNS.equals(header))
                throw new IOException("Expected gene, CitationsGene and CitationsGeneInCancer TSV columns, optionally preceded by timepoint");
            var table = new OncoScoreCounts(dated);
            String line;
            int index = 1, offset = dated ? 1 : 0;
            while ((line = in.readLine()) != null) {
                index++;
                String[] fields = line.split("\t",-1);
                if (fields.length != offset + 3) throw new IOException("Wrong number of columns at count row " + index);
                String time = dated ? fields[0] : "";
                String gene = fields[offset];
                if (gene.isBlank() || dated && time.isBlank()) throw new IOException("Missing gene or timepoint at row " + index);
                var rows = table.groups.computeIfAbsent(time,k -> new LinkedHashMap<>());
                var row = new Row(gene, number(fields[offset+1],index), number(fields[offset+2],index));
                if (rows.putIfAbsent(gene,row) != null) throw new IOException("Repeated gene within count matrix: " + gene);
            }
            return table;
        }
    }

    private static Long number(String text,int row) throws IOException {
        if (text.isEmpty() || text.equals("NA")) return null;
        try {
            long value = Long.parseLong(text);
            if (value >= -MAX_EXACT && value <= MAX_EXACT) return value;
        } catch (NumberFormatException ignored) {
            // Use the same row-numbered diagnostic for malformed and out-of-range counts.
        }
        throw new IOException("Expected a whole citation count within exact double range or NA at row " + row);
    }

    static String field(Long count) { return count == null ? "NA" : count.toString(); }

    static Long sum(Long first,Long second) throws IOException {
        if (first == null || second == null) return null;
        long result = first + second;
        if (result < -MAX_EXACT || result > MAX_EXACT) throw new IOException("Combined counts exceed exact integer range");
        return result;
    }
}
