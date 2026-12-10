/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Merge significant FitHiChIP loop pixels using the pipeline's eight-connected components. */
final class FitHiChIPMerge {
    static final String HELP = """
            fit-hichip merge --interactions FILE --resolution BP --out NEW [--fdr 0.01]
              Input is a headered original scored table, or BEDPE plus count, P and Q.
              The last two fields are P and Q. Selects cis Q < FDR and writes loops.tsv.
              Uses the pipeline's eight-neighbor connectivity and two-bin exclusion radius.
            """;

    private record Cell(long x, long y) {
        Cell offset(int dx, int dy) { return new Cell(x + dx, y + dy); }
    }

    private record Pixel(Cell cell, long count, double p, double q) {}
    private record Bounds(long xMin, long xMax, long yMin, long yMax, long totalCount) {}

    private static final Comparator<Pixel> PRIORITY = Comparator.comparingDouble(Pixel::q)
            .thenComparing(Comparator.comparingLong(Pixel::count).reversed())
            .thenComparingLong(pixel -> pixel.cell.x)
            .thenComparingLong(pixel -> pixel.cell.y);

    private FitHiChIPMerge() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("-h", "--help", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("interactions", "resolution", "fdr", "out"));
            return VariantScoreAnalysis.execute("fit-hichip", "merge", options, out, err,
                    (products, manifest, warnings) -> {
                        Path input = Path.of(FollowupSupport.required(options, "interactions"));
                        String hash = FollowupSupport.hash(input);
                        int resolution = Integer.parseInt(FollowupSupport.required(options, "resolution"));
                        double fdr = Double.parseDouble(options.getOrDefault("fdr", "0.01"));
                        if (resolution < 1 || !Double.isFinite(fdr) || fdr <= 0 || fdr > 1)
                            throw new IOException("Use a positive bin resolution and an FDR in (0,1]");
                        merge(input, products.resolve("loops.tsv"), resolution, fdr, manifest, warnings);
                        if (!hash.equals(FollowupSupport.hash(input))) throw new IOException("Input table changed during merge");
                        manifest.put("input_sha256", hash);
                        manifest.put("bin_size", resolution);
                        manifest.put("strict_q_cutoff", fdr);
                        manifest.put("connectivity", 8);
                        manifest.put("neighborhood_bins", 2);
                    });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See fit-hichip merge --help.");
            return 2;
        }
    }

    private static void merge(Path input, Path output, int size, double threshold,
                              Map<String,Object> manifest, List<String> warnings) throws IOException {
        var chromosomes = new TreeMap<String,LinkedHashMap<Cell,Pixel>>();
        long rows = 0, trans = 0, excluded = 0, missing = 0, duplicates = 0, irregular = 0;
        String[] header;
        try (var reader = FollowupSupport.textReader(input)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Empty input; supply a headered FitHiChIP score table");
            header = first.strip().split("\\s+");
            validateHeader(header);
            String line;
            while ((line = reader.readLine()) != null) {
                rows++;
                String[] v = line.strip().split("\\s+");
                if (v.length != header.length) throw new IOException("Field count differs from header at row " + rows);
                if (!v[0].equals(v[3])) { trans++; continue; }
                if (v[v.length - 1].equals("NA")) { missing++; continue; }
                double q = probability(v[v.length - 1], rows, "Q");
                if (q >= threshold) { excluded++; continue; }
                double p = probability(v[v.length - 2], rows, "P");
                long count = Long.parseLong(v[6]);
                long start1 = Long.parseLong(v[1]), end1 = Long.parseLong(v[2]);
                long start2 = Long.parseLong(v[4]), end2 = Long.parseLong(v[5]);
                if (count < 0 || start1 < 0 || start2 < 0 || end1 <= start1 || end2 <= start2)
                    throw new IOException("Invalid count or interval at row " + rows);
                if (end1 % size != 0 || end2 % size != 0 || end1 - start1 != size || end2 - start2 != size)
                    irregular++;
                long a = end1 / size, b = end2 / size;
                Cell key = new Cell(Math.min(a, b), Math.max(a, b));
                var chromosome = chromosomes.computeIfAbsent(v[0], ignored -> new LinkedHashMap<>());
                if (chromosome.putIfAbsent(key, new Pixel(key, count, p, q)) != null) duplicates++;
            }
        }
        long components = 0, reported = 0;
        try (var writer = Files.newBufferedWriter(output)) {
            var labels = new ArrayList<>(Arrays.asList(header).subList(0, 7));
            labels.add(header[header.length - 2]);
            labels.add(header[header.length - 1]);
            labels.addAll(List.of("bin1_low", "bin1_high", "bin2_low", "bin2_high", "sumCC", "StrongConn"));
            writer.write(String.join("\t", labels));
            writer.newLine();
            for (var chromosome : chromosomes.entrySet()) {
                Collection<Pixel> pixels = chromosome.getValue().values();
                var columnIndex = new TreeMap<Long,ArrayList<Long>>();
                for (Pixel pixel : pixels)
                    columnIndex.computeIfAbsent(pixel.cell.x, ignored -> new ArrayList<>()).add(pixel.cell.y);
                for (var list : columnIndex.values()) list.sort(null);
                List<List<Pixel>> groups = components(chromosome.getValue());
                components += groups.size();
                for (var group : groups) {
                    Bounds b = bounds(group);
                    double density = density(b, columnIndex);
                    group.sort(PRIORITY);
                    var blocked = new HashSet<Cell>();
                    for (Pixel pixel : group) {
                        Cell cell = pixel.cell;
                        if (blocked.contains(cell)) continue;
                        writePixel(writer, chromosome.getKey(), size, pixel, b, density);
                        reported++;
                        for (int dx = -2; dx <= 2; dx++)
                            for (int dy = -2; dy <= 2; dy++) blocked.add(cell.offset(dx, dy));
                    }
                }
            }
        }
        manifest.put("input_rows", rows);
        manifest.put("trans_rows_excluded", trans);
        manifest.put("missing_q_rows_excluded", missing);
        manifest.put("outside_q_cutoff", excluded);
        manifest.put("duplicate_bins_excluded", duplicates);
        manifest.put("irregular_intervals", irregular);
        manifest.put("connected_components", components);
        manifest.put("reported_loops", reported);
        if (duplicates != 0) warnings.add("Retained the first significant row for each unordered bin pair; duplicate rows: " + duplicates);
        if (irregular != 0) warnings.add("Reconstructed uniform anchors from floor(end / resolution) for " + irregular + " non-grid rows, as in FitHiChIP. Check the supplied resolution and chromosome-end bins.");
        if (reported == 0) warnings.add("No cis interactions passed the strict Q cutoff. Check the score table, FDR and input coverage.");
    }

    private static void validateHeader(String[] header) throws IOException {
        if (header.length < 9)
            throw new IOException("Expected a header with six anchor columns, count and final P/Q fields");
        int n = header.length;
        if ("sumCC".equalsIgnoreCase(header[n - 2]) && "StrongConn".equalsIgnoreCase(header[n - 1]))
            throw new IOException("This is an already merged loop table. Supply the original scored or significant interaction table, or score-expected's scored.tsv");
        if (integerToken(header[1]) && integerToken(header[2]) && integerToken(header[4]) && integerToken(header[5]))
            throw new IOException("The input starts with BEDPE data. Add a header naming the six anchor columns, count and final P/Q fields; keep the first data row");
    }

    private static boolean integerToken(String token) {
        try {
            Long.parseLong(token);
            return true;
        } catch (NumberFormatException ignored) {
            return false;
        }
    }

    private static List<List<Pixel>> components(Map<Cell,Pixel> nodes) {
        var seen = new HashSet<Cell>();
        var result = new ArrayList<List<Pixel>>();
        for (Cell seed : nodes.keySet()) {
            if (!seen.add(seed)) continue;
            var queue = new ArrayDeque<Cell>();
            var group = new ArrayList<Pixel>();
            queue.add(seed);
            while (!queue.isEmpty()) {
                Cell current = queue.removeFirst();
                group.add(nodes.get(current));
                for (int dx = -1; dx <= 1; dx++) {
                    for (int dy = -1; dy <= 1; dy++) {
                        Cell neighbor = current.offset(dx, dy);
                        if (nodes.containsKey(neighbor) && seen.add(neighbor)) queue.addLast(neighbor);
                    }
                }
            }
            result.add(group);
        }
        // NetworkX yields components in input-node order, and Python's size sort is stable.
        result.sort(Comparator.comparingInt((List<Pixel> group) -> group.size()).reversed());
        return result;
    }

    private static Bounds bounds(List<Pixel> group) {
        long xmin = Long.MAX_VALUE, ymin = Long.MAX_VALUE, xmax = 0, ymax = 0, count = 0;
        for (Pixel pixel : group) {
            xmin = Math.min(xmin, pixel.cell.x);
            xmax = Math.max(xmax, pixel.cell.x);
            ymin = Math.min(ymin, pixel.cell.y);
            ymax = Math.max(ymax, pixel.cell.y);
            count = Math.addExact(count, pixel.count);
        }
        return new Bounds(xmin, xmax, ymin, ymax, count);
    }

    private static double density(Bounds b, NavigableMap<Long,ArrayList<Long>> index) {
        // StrongConn counts all significant pixels in the rectangle, including other components.
        long occupied = 0;
        for (var ys : index.subMap(b.xMin, true, b.xMax, true).values()) {
            int lower = Collections.binarySearch(ys, b.yMin);
            int upper = Collections.binarySearch(ys, b.yMax);
            int start = lower < 0 ? -lower - 1 : lower;
            int end = upper < 0 ? -upper - 1 : upper + 1;
            occupied += end - start;
        }
        return occupied / ((double) (b.xMax - b.xMin + 1) * (b.yMax - b.yMin + 1));
    }

    private static double probability(String value, long row, String field) throws IOException {
        double number = Double.parseDouble(value);
        if (!Double.isFinite(number) || number < 0 || number > 1)
            throw new IOException("Invalid " + field + " at row " + row);
        return number;
    }

    private static void writePixel(BufferedWriter out, String chrom, int size, Pixel p, Bounds b, double density)
            throws IOException {
        out.write(String.join("\t", chrom, Long.toString((p.cell.x - 1) * size), Long.toString(p.cell.x * size),
                chrom, Long.toString((p.cell.y - 1) * size), Long.toString(p.cell.y * size),
                Long.toString(p.count), Double.toString(p.p), Double.toString(p.q),
                Long.toString((b.xMin - 1) * size), Long.toString(b.xMax * size),
                Long.toString((b.yMin - 1) * size), Long.toString(b.yMax * size),
                Long.toString(b.totalCount), Double.toString(density)));
        out.newLine();
    }
}
