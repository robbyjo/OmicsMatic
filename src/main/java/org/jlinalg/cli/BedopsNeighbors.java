/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.Set;
import org.jlinalg.cli.BedopsRecords.Reader;
import org.jlinalg.cli.BedopsRecords.Row;

/** Multiset merge and signed closest-feature searches on BEDOPS-sorted input. */
final class BedopsNeighbors {
    private BedopsNeighbors() {}

    private static final String HELP = """
            bedops everything --inputs FILE_LIST --out NEW
              FILE_LIST contains one BED path per line, relative to the list or absolute.
              Keep duplicates, overlaps and all extra fields in sorted everything.bed.
            bedops closest-features --reference BED --map BED --out NEW
              [--closest true|false] [--dist true|false] [--no-overlaps true|false]
              [--delimiter |]  Write closest.tsv. Abutting intervals have distance -1 or +1.
              Default output includes the reference and both directed neighbors; missing values are NA.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        boolean merge = args[0].equals("everything");
        try {
            Set<String> keys = merge ? Set.of("inputs","out")
                    : Set.of("reference","map","out","dist","closest","no-overlaps","delimiter");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), keys);
            return VariantScoreAnalysis.execute("BEDOPS", args[0], options, out, err,
                    (work, manifest, warnings) -> {
                        if (merge) merge(work, options, manifest);
                        else closest(work, options, manifest);
                    });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bedops " + args[0] + " --help.");
            return 2;
        }
    }

    private record Head(int number, Row row) implements Comparable<Head> {
        @Override public int compareTo(Head other) {
            int order = row.compareTo(other.row);
            return order != 0 ? order : Integer.compare(number, other.number);
        }
    }

    private static final class Inputs extends ArrayList<Reader> implements AutoCloseable {
        private static final long serialVersionUID = 1L;
        @Override public void close() throws IOException {
            IOException failure = null;
            for (Reader reader : this) {
                try { reader.close(); }
                catch (IOException e) {
                    if (failure == null) failure = e;
                    else failure.addSuppressed(e);
                }
            }
            if (failure != null) throw failure;
        }
    }

    private static void merge(Path work, Map<String,String> options, Map<String,Object> manifest) throws IOException {
        Path roster = Path.of(FollowupSupport.required(options,"inputs")).toAbsolutePath();
        List<String> names = Files.readAllLines(roster);
        if (names.isEmpty()) throw new IOException("Provide at least one sorted BED path in --inputs");
        long written = 0;
        try (Inputs files = new Inputs(); BufferedWriter writer = Files.newBufferedWriter(work.resolve("everything.bed"))) {
            var queue = new PriorityQueue<Head>();
            for (String name : names) {
                if (name.isEmpty()) throw new IOException("Empty path in " + roster);
                Reader input = new Reader(roster.resolveSibling(name));
                files.add(input);
                Row row = input.next();
                if (row != null) queue.add(new Head(files.size()-1, row));
            }
            while (!queue.isEmpty()) {
                Head head = queue.remove();
                writer.write(head.row.text());
                writer.write('\n');
                written++;
                Row next = files.get(head.number).next();
                if (next != null) queue.add(new Head(head.number, next));
            }
        }
        manifest.put("input_files", names.size());
        manifest.put("records_written", written);
    }

    private static long distance(Row map, Row ref) {
        if (map.end() <= ref.start()) return map.end() - ref.start() - 1;
        if (map.start() >= ref.end()) return map.start() - ref.end() + 1;
        return 0;
    }

    private record Pair(Row left, Row right) {
        Row nearest(Row ref) {
            if (left == null) return right;
            if (right == null) return left;
            return Math.abs(distance(left,ref)) <= Math.abs(distance(right,ref)) ? left : right;
        }
    }
    /** One reference interval and the map records the release reconsiders at the next reference. */
    private static final class Search {
        final Row ref;
        final List<Row> retained = new ArrayList<>();
        Row left, right;
        boolean leftSaved;

        Search(Row ref) { this.ref = ref; }

        void saveLeft() {
            if (left != null && !leftSaved) retained.add(left);
            leftSaved = left != null;
        }

        void saveRight() {
            if (right != null) retained.add(right);
        }

        void replaceLeft(Row row) {
            left = row;
            leftSaved = false;
        }

        void nonoverlappingLeft(Row row) {
            if (left == null || distance(row, ref) >= distance(left, ref)) {
                // Stock prunes its earlier candidates when a left hit is replaced.
                // With nested reference intervals this can differ from a new search per reference.
                retained.clear();
                replaceLeft(row);
            } else {
                saveLeft();
            }
        }

        void overlap(Row row, boolean ignore) {
            if (ignore) {
                saveLeft();
                retained.add(row);
                return;
            }
            if (row.start() <= ref.start()) {
                if (left != null && left.end() > row.end()) saveLeft();
                replaceLeft(row);
                return;
            }
            double center = (ref.end() - 1.0 + ref.start()) / 2.0;
            boolean rightSide = row.end() >= ref.end() || center < row.start() ||
                    (center + 1 - row.start()) / (row.end() - row.start()) < 0.5;
            if (rightSide) {
                saveLeft();
                saveRight();
                right = row;
            } else if (left != null && distance(left,ref) == 0) {
                saveLeft();
                retained.add(row);
            } else {
                retained.clear();
                replaceLeft(row);
            }
        }
    }

    private static final class Sweep {
        private final Reader source;
        private final java.util.ArrayDeque<Row> pending = new java.util.ArrayDeque<>();

        Sweep(Reader source) { this.source = source; }

        Pair neighbors(Row ref, boolean ignoreOverlap) throws IOException {
            Search search = new Search(ref);
            while (true) {
                Row row = pending.isEmpty() ? source.next() : pending.removeFirst();
                int chrom = row == null ? 1 : BedopsRecords.compareText(row.chrom(),0,ref.chrom(),0);
                if (chrom < 0) continue;
                if (chrom > 0 || row.start() >= ref.end()) {
                    search.saveLeft();
                    search.saveRight();
                    if (row != null) {
                        search.retained.add(row);
                        if (chrom == 0 && search.right == null) search.right = row;
                    }
                    break;
                }
                if (row.end() <= ref.start()) search.nonoverlappingLeft(row);
                else search.overlap(row, ignoreOverlap);
            }
            // Replay retained records in encounter order before any unread map records.
            for (int i=search.retained.size()-1; i>=0; i--) pending.addFirst(search.retained.get(i));
            return new Pair(search.left, search.right);
        }
    }

    private static void writeNeighbor(BufferedWriter writer, Row ref, Row neighbor, String delimiter,
                                      boolean distances) throws IOException {
        writer.write(delimiter);
        writer.write(neighbor == null ? "NA" : neighbor.text());
        if (distances) {
            writer.write(delimiter);
            writer.write(neighbor == null ? "NA" : Long.toString(distance(neighbor, ref)));
        }
    }

    private static void closest(Path work, Map<String,String> options, Map<String,Object> manifest) throws IOException {
        Path reference = Path.of(FollowupSupport.required(options,"reference"));
        Path mapped = Path.of(FollowupSupport.required(options,"map"));
        String delimiter = options.getOrDefault("delimiter","|");
        if (delimiter.equals("tab") || delimiter.equals("\\t")) delimiter = "\t";
        if (delimiter.contains("\n") || delimiter.contains("\r")) throw new IOException("Use a single-line delimiter");
        boolean ignoreOverlap = FollowupSupport.bool(options,"no-overlaps",false);
        boolean distances = FollowupSupport.bool(options,"dist",false);
        boolean single = FollowupSupport.bool(options,"closest",false);
        long rows = 0;
        try (Reader refs = new Reader(reference); Reader map = new Reader(mapped);
             BufferedWriter writer = Files.newBufferedWriter(work.resolve("closest.tsv"))) {
            Sweep sweep = new Sweep(map);
            for (Row ref; (ref = refs.next()) != null;) {
                Pair neighbors = sweep.neighbors(ref, ignoreOverlap);
                writer.write(ref.text());
                if (single) writeNeighbor(writer, ref, neighbors.nearest(ref), delimiter, distances);
                else {
                    writeNeighbor(writer, ref, neighbors.left, delimiter, distances);
                    writeNeighbor(writer, ref, neighbors.right, delimiter, distances);
                }
                writer.write('\n');
                rows++;
            }
            // Validate unread map rows even when the last reference precedes the end of the map.
            while (map.next() != null) { }
        }
        manifest.put("reference_rows", rows);
        manifest.put("ignore_overlaps", ignoreOverlap);
        manifest.put("single_closest", single);
    }
}
