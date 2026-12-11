/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** The source breakpoint TSV, sparse library counts and the P011 authors' read-to-cell export. */
final class DestructReviewInputs {
    private DestructReviewInputs() {}
    static final List<String> EXTRA = List.of("n_samples", "single_population", "evidence_reads", "evidence_unique_reads",
            "evidence_cells", "chromosome_partition", "span_bp", "support_metric", "review_support", "review_status");
    static final String[] PAPER = {"T0", "2month_DMSO", "1month_sgFANCM", "2month_RP2119"};

    static final class Table implements AutoCloseable {
        final BufferedReader source;
        final CSVParser parser;
        final List<String> header;
        Table(Path file) throws IOException {
            source = FollowupSupport.textReader(file);
            try {
                source.mark(1 << 20);
                String first = source.readLine();
                if (first == null) throw new IOException("Empty table: " + file);
                source.reset();
                char delimiter = first.indexOf('\t') >= 0 ? '\t' : ',';
                parser = CSVFormat.DEFAULT.builder().setDelimiter(delimiter).setHeader().setSkipHeaderRecord(true).get().parse(source);
                header = parser.getHeaderNames();
                if (new HashSet<>(header).size() != header.size() || header.stream().anyMatch(String::isBlank))
                    throw new IOException("Duplicate or empty header in " + file);
            } catch (IOException | RuntimeException failure) { source.close(); throw failure; }
        }
        void require(String... fields) throws IOException {
            if (!header.containsAll(List.of(fields))) throw new IOException("Expected columns " + List.of(fields) + ", got " + header);
        }
        @Override public void close() throws IOException { parser.close(); }
    }

    static void check(CSVRecord row) throws IOException {
        if (!row.isConsistent()) throw new IOException("Inconsistent table width at row " + row.getRecordNumber());
    }
    static String text(CSVRecord row, String field) throws IOException {
        String s = row.get(field);
        if (s.isBlank() || s.indexOf('\t') >= 0 || s.indexOf('\n') >= 0 || s.indexOf('\r') >= 0)
            throw new IOException("Invalid " + field + " at row " + row.getRecordNumber());
        return s;
    }
    static long number(CSVRecord row, String field) throws IOException {
        long n = Long.parseLong(text(row, field));
        if (n < 0) throw new IOException("Expected nonnegative " + field + " at row " + row.getRecordNumber());
        return n;
    }
    static final class Counts {
        long reads, unique;
        Set<String> cells;
    }
    static final class Call {
        final List<String> row;
        final String a, b;
        final long posA, posB, reads, unique;
        final Map<String,Counts> perLibrary = new LinkedHashMap<>();
        Call(CSVRecord r) throws IOException {
            row = r.toList();
            a = text(r, "chromosome_1");
            b = text(r, "chromosome_2");
            posA = number(r, "position_1"); posB = number(r, "position_2");
            reads = number(r, "num_reads"); unique = number(r, "num_unique_reads");
            if (unique > reads || !Set.of("+", "-").contains(text(r, "strand_1")) || !Set.of("+", "-").contains(text(r, "strand_2")))
                throw new IOException("Invalid support or breakend strand at breakpoint row " + r.getRecordNumber());
            text(r, "type");
        }
    }
    record Calls(List<String> header, Map<Long,Call> byId) {}

    static Calls calls(Path file) throws IOException {
        try (var t = new Table(file)) {
            t.require("prediction_id", "chromosome_1", "strand_1", "position_1", "chromosome_2", "strand_2", "position_2",
                    "type", "num_reads", "num_unique_reads");
            if (t.header.stream().anyMatch(EXTRA::contains)) throw new IOException("Input already contains review output column names.");
            var calls = new LinkedHashMap<Long,Call>();
            for (var r : t.parser) {
                check(r);
                long id = number(r, "prediction_id");
                if (calls.putIfAbsent(id, new Call(r)) != null) throw new IOException("Duplicate breakpoint prediction_id " + id);
            }
            return new Calls(new ArrayList<>(t.header), calls);
        }
    }

    static Map<String,String> populations(Path file, boolean p011) throws IOException {
        Map<String,String> labels = new LinkedHashMap<>();
        if (file == null) {
            if (!p011) throw new IOException("Supply a library-to-population manifest with --populations.");
            for (String s : PAPER) labels.put("COLO320DM_" + s, s);
        } else try (var t = new Table(file)) {
            t.require("library","population");
            for (var r : t.parser) {
                check(r);
                String lib = text(r, "library"), pop = text(r, "population");
                if (labels.putIfAbsent(lib, pop) != null) throw new IOException("Duplicate library in population manifest: " + lib);
            }
        }
        Set<String> names = new HashSet<>(labels.values());
        if (names.isEmpty() || p011 && names.size() != 4) throw new IOException("Supply a nonempty population roster. The P011 profile requires four populations.");
        return labels;
    }

    static void librarySupport(Path file, Calls calls, Map<String,String> roster) throws IOException {
        try (var t = new Table(file)) {
            t.require("prediction_id", "num_reads", "num_unique_reads");
            if (t.header.contains("library") == t.header.contains("library_id"))
                throw new IOException("Supply exactly one library or library_id column in the upstream library table.");
            String field = t.header.contains("library") ? "library" : "library_id";
            for (var r : t.parser) {
                check(r);
                long id = number(r,"prediction_id");
                Call call = calls.byId().get(id);
                String lib = text(r, field);
                if (call == null || !roster.containsKey(lib)) throw new IOException("Unmapped prediction or library: " + id + ", " + lib);
                var c = new Counts();
                c.reads = number(r, "num_reads"); c.unique = number(r, "num_unique_reads");
                if (c.unique > c.reads || call.perLibrary.putIfAbsent(lib, c) != null)
                    throw new IOException("Invalid or duplicated library support at prediction " + id + ", library " + lib);
            }
        }
    }

    static Map<String,Long> readCells(Path file, Calls calls, Map<String,String> roster) throws IOException {
        Set<String> seen = new HashSet<>();
        long input = 0, discarded = 0, unmatched = 0;
        try (var t = new Table(file)) {
            t.require("prediction_id", "library", "cell_id", "comment");
            for (var r : t.parser) {
                check(r); input++;
                // P011 keeps the first comment globally, before restricting the reads to selected predictions.
                if (!seen.add(text(r,"comment"))) { discarded++; continue; }
                Call call = calls.byId().get(number(r,"prediction_id"));
                if (call == null) { unmatched++; continue; }
                String lib = text(r,"library");
                if (!roster.containsKey(lib)) throw new IOException("Unmapped library in read-cell evidence: " + lib);
                var count = call.perLibrary.computeIfAbsent(lib, ignored -> new Counts());
                count.reads++;
                if (count.cells == null) count.cells = new HashSet<>();
                String cell = r.get("cell_id");
                if (!cell.isBlank() && !cell.equals("NA")) count.cells.add(cell);
            }
        }
        return Map.of("input_read_rows", input, "global_duplicate_comments", discarded,
                "distinct_comments", (long)seen.size(), "unmatched_first_occurrences", unmatched);
    }
}
