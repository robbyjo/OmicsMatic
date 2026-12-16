/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Counts extracted IBD tracts at the focal positions of one chromosome. */
final class TskibdGridCli {
    static final String HELP = """
        tskibd count-grid --segments segments.ibd --map grid.tsv --out NEW
          Count tracts covering each map bp, including both ends. Output counts.tsv
          contains BPWINDOW, CMWINDOW and COUNT in map order, omitting zero counts.
          Input is tab-separated with a header (plain or gzip). For tskibd the
          segment columns are Start and End. Use --start-column and --end-column
          to select other endpoint headers. The map must contain bp and cm and
          describe one chromosome. Run separately for each chromosome.
        """;

    private TskibdGridCli() {}

    private record FocalPoint(double position, String bp, String cm, int row) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length <= 1 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("segments", "map", "start-column", "end-column", "out"));
            return VariantScoreAnalysis.execute("tskibd", "count-grid", options, out, err,
                    (work, manifest, warnings) -> count(options, work, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage());
            return 2;
        }
    }

    private static List<String> header(BufferedReader reader, Path input) throws IOException {
        String line = reader.readLine();
        if (line == null) throw new IOException("Missing tab-separated header in " + input);
        return Arrays.asList(line.split("\t", -1));
    }

    private static int column(List<String> names, String key) throws IOException {
        int index = names.indexOf(key);
        if (index < 0 || index != names.lastIndexOf(key)) {
            throw new IOException("Expected one column named " + key + " in " + names);
        }
        return index;
    }

    private static double number(String value, Path file, long line) throws IOException {
        try {
            double x = Double.parseDouble(value);
            if (Double.isFinite(x)) return x;
        } catch (NumberFormatException ignored) {
            // Report the input location for both invalid and nonfinite coordinates.
        }
        throw new IOException("Invalid coordinate '" + value + "' in " + file + " at line " + line);
    }

    private static String[] fields(String line, int required, Path file, long row) throws IOException {
        String[] values = line.split("\t", -1);
        if (values.length <= required) throw new IOException("Short row in " + file + " at line " + row);
        return values;
    }

    private static List<FocalPoint> mapPoints(Path file) throws IOException {
        var points = new ArrayList<FocalPoint>();
        try (var in = IbdSegments.reader(file)) {
            var names = header(in, file);
            int bp = column(names, "bp"), cm = column(names, "cm");
            int chrom = names.contains("chrom") ? column(names, "chrom") : -1;
            int required = Math.max(chrom, Math.max(bp, cm));
            String chromosome = null;
            String line;
            while ((line = in.readLine()) != null) {
                long row = points.size() + 2L;
                String[] values = fields(line, required, file, row);
                if (chrom >= 0) {
                    if (chromosome == null) chromosome = values[chrom];
                    if (!chromosome.equals(values[chrom])) {
                        throw new IOException("Grid contains multiple chromosomes. Supply a separate map per chromosome");
                    }
                }
                double position = number(values[bp], file, row);
                number(values[cm], file, row);
                points.add(new FocalPoint(position, values[bp], values[cm], points.size()));
            }
        }
        return points;
    }

    // First grid position >= endpoint (lower) or > endpoint (upper).
    private static int bound(FocalPoint[] grid, double endpoint, boolean upper) {
        int lo = 0, hi = grid.length;
        while (lo < hi) {
            int mid = lo + (hi - lo) / 2;
            double bp = grid[mid].position();
            if (bp < endpoint || (upper && bp == endpoint)) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }

    private static void count(Map<String,String> options, Path work, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        Path segments = Path.of(FollowupSupport.required(options, "segments"));
        Path map = Path.of(FollowupSupport.required(options, "map"));
        var points = mapPoints(map);
        FocalPoint[] sorted = points.toArray(FocalPoint[]::new);
        Arrays.sort(sorted, Comparator.comparingDouble(FocalPoint::position));
        long[] changes = new long[sorted.length + 1];
        long rows = 0;
        try (var in = IbdSegments.reader(segments)) {
            var names = header(in, segments);
            int start = column(names, options.getOrDefault("start-column", "Start"));
            int end = column(names, options.getOrDefault("end-column", "End"));
            int required = Math.max(start, end);
            String line;
            while ((line = in.readLine()) != null) {
                rows++;
                String[] values = fields(line, required, segments, rows + 1);
                double left = number(values[start], segments, rows + 1);
                double right = number(values[end], segments, rows + 1);
                // A reversed tract overlaps no position under the paper's predicates.
                if (left <= right) {
                    changes[bound(sorted, left, false)]++;
                    changes[bound(sorted, right, true)]--;
                }
            }
        }

        long[] counts = new long[sorted.length];
        long active = 0;
        for (int i = 0; i < sorted.length; i++) {
            active += changes[i];
            counts[sorted[i].row()] = active;
        }
        int emitted = 0;
        try (var tab = VariantScoreAnalysis.output(work, "counts.tsv", "BPWINDOW", "CMWINDOW", "COUNT")) {
            for (FocalPoint point : points) {
                long value = counts[point.row()];
                if (value > 0) {
                    tab.printRecord(point.bp(), point.cm(), value);
                    emitted++;
                }
            }
        }
        manifest.put("segments", segments.toAbsolutePath().normalize().toString());
        manifest.put("map", map.toAbsolutePath().normalize().toString());
        manifest.put("segment_rows", rows);
        manifest.put("grid_rows", points.size());
        manifest.put("positive_grid_rows", emitted);
        if (emitted == 0) warnings.add("No focal position overlaps a supplied segment. Verify the chromosome and bp coordinates.");
    }
}
