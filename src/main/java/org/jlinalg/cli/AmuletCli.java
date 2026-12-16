/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Poisson;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.network.NetworkAnalysis;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** AMULET v1.1 statistical stages on precomputed human ATAC overlap measurements. */
final class AmuletCli {
    private AmuletCli() {}

    private static final String HELP = """
            amulet score --cells CELLS.tsv --matrix INCIDENCE.tsv [--qrep 0.01] [--q 0.01] --out NEW
              CELLS contains library, cell_id, barcode including cells with zero overlaps.
              INCIDENCE has library, region_id, cell_id for each positive binary union-region entry.
              Uses separate repeat and multiplet tests in each library. Both cutoffs are strict.
            amulet counts --counts FILTERED.tsv [--q 0.01] --out NEW
              FILTERED contains library, cell_id, barcode, regions after repeat removal and re-merging.
              Supply filtered union-region counts, never raw OverlapSummary totals.
            SKIP3. Restore missing input files and retry with a new --out.
            FAIL2. Correct the listed inputs or options. See docs/literature/amulet.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = switch (args[0]) {
                case "score" -> Set.of("cells", "matrix", "qrep", "q", "out");
                case "counts" -> Set.of("counts", "q", "out");
                default -> throw new IllegalArgumentException("Choose score or counts");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("amulet", args[0], opts, out, err, (dir, m, w) ->
                    analyze(opts, args[0].equals("score"), dir, m, w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See amulet --help.");
            return 2;
        }
    }

    private static double cutoff(Map<String,String> opts, String name) throws IOException {
        double q = number(opts.getOrDefault(name, "0.01"), "--" + name);
        if (q < 0 || q > 1) throw new IOException("Use --" + name + " in [0,1]");
        return q;
    }

    private static final class Library {
        final Map<String,Integer> index = new LinkedHashMap<>();
        final List<String> barcodes = new ArrayList<>();
        final List<Integer> values = new ArrayList<>();
        final Set<String> unique = new HashSet<>();
        final Map<String,List<Integer>> regions = new LinkedHashMap<>();
        int[] counts;
    }

    private static String id(CSVRecord row, String key) throws IOException {
        String s = field(row, key);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl)
                || s.equals("NA") || s.equals("NaN") || s.equals("."))
            throw new IOException("Check " + key + " at row " + row.getRecordNumber());
        return s;
    }

    private static Map<String,Library> libraries(Path path, boolean score) throws IOException {
        Map<String,Library> result = new LinkedHashMap<>();
        try (var rows = open(path, "library", "cell_id", "barcode")) {
            if (rows.getHeaderNames().contains("regions") == score)
                throw new IOException(score ? "Omit regions in score mode or use counts" : "Include a regions column");
            for (var row : rows) {
                String lib = id(row, "library"), cell = id(row, "cell_id"), barcode = id(row, "barcode");
                Library l = result.computeIfAbsent(lib, key -> new Library());
                if (l.index.putIfAbsent(cell, l.index.size()) != null || !l.unique.add(barcode))
                    throw new IOException("Duplicate cell_id or barcode in library " + lib + " at row " + row.getRecordNumber());
                l.barcodes.add(barcode);
                if (!score) {
                    String s = field(row, "regions");
                    if (!s.matches("[0-9]+")) throw new IOException("Use nonnegative integer regions at row " + row.getRecordNumber());
                    l.values.add(Integer.parseInt(s));
                }
            }
            if (result.isEmpty()) throw new IOException("Supply all called cells, including zeros");
            for (Library l : result.values()) {
                l.counts = score ? new int[l.index.size()] : l.values.stream().mapToInt(Integer::intValue).toArray();
            }
        }
        return result;
    }

    private static void incidences(Map<String,Library> libraries, Path path) throws IOException {
        try (var rows = open(path, "library", "cell_id", "region_id")) {
            if (rows.getHeaderNames().size() != 3)
                throw new IOException("Use only library, cell_id and region_id for positive binary entries");
            for (var row : rows) {
                Library l = libraries.get(id(row, "library"));
                String cell = id(row, "cell_id");
                Integer i = l == null ? null : l.index.get(cell);
                if (i == null) throw new IOException("Unknown library or cell_id at matrix row " + row.getRecordNumber());
                l.regions.computeIfAbsent(id(row, "region_id"), key -> new ArrayList<>(1)).add(i);
            }
        }
    }

    private record Test(double mean, double[] p, double[] q) {}

    private static Test test(int[] counts, String library) throws IOException {
        double mean = Arrays.stream(counts).average().orElse(0);
        // poisson.sf(0,0) is zero. Running BH on an empty signal would flag every cell.
        if (mean == 0) throw new IOException("No positive overlaps in " + library
                + ". Check the input and repeat filter before calling multiplets");
        double[] p = new double[counts.length];
        var cache = new HashMap<Integer,Double>();
        for (int i = 0; i < counts.length; i++) {
            // AMULET uses P(X > observed), including for observed = 0.
            p[i] = cache.computeIfAbsent(counts[i], k -> Poisson.cumulative(k, mean, false, false));
        }
        return new Test(mean, p, NetworkAnalysis.bh(p));
    }

    private static void analyze(Map<String,String> opts, boolean score, Path dir,
                                Map<String,Object> m, List<String> warnings) throws IOException {
        double q = cutoff(opts, "q"), qrep = cutoff(opts, "qrep");
        Pin cells = input(opts, score ? "cells" : "counts");
        Pin matrix = score ? input(opts, "matrix") : null;
        var data = libraries(cells.path(), score);
        if (score) {
            incidences(data, matrix.path());
            m.put("repeat_q_lt", qrep);
        } else {
            warnings.add("Repeat filtering was supplied by the user. Verify that the regions column counts distinct retained union regions for every cell, including zeros.");
        }
        m.put("multiplet_q_lt", q);
        m.put("libraries", data.size());
        m.put("model", "AMULET v1.1 upper Poisson survival P(X > k), per-library BH");
        int total = 0;
        try (var regionTable = score ? output(dir, "regions.tsv", "library", "region_id", "cells",
                     "mean", "p", "q", "repeat") : null;
             var calls = output(dir, "multiplets.tsv", "library", "cell_id", "barcode",
                     "regions", "p", "q", "multiplet");
             var summary = output(dir, "libraries.tsv", "library", "cells", "union_regions",
                     "repeats", "mean_regions", "multiplets")) {
            for (var entry : data.entrySet()) {
                String lib = entry.getKey();
                Library l = entry.getValue();
                int removed = 0;
                if (score) {
                    int[] observed = l.regions.values().stream().mapToInt(List::size).toArray();
                    Test r = test(observed, lib);
                    int[] seen = new int[l.counts.length];
                    int j = 0;
                    for (var region : l.regions.entrySet()) {
                        boolean repeat = r.q[j] < qrep;
                        regionTable.printRecord(lib, region.getKey(), observed[j], r.mean, r.p[j], r.q[j], repeat);
                        if (repeat) removed++;
                        for (int i : region.getValue()) {
                            if (seen[i] == j + 1) throw new IOException("Duplicate region and cell in " + lib
                                    + ". Supply one binary entry per pair");
                            seen[i] = j + 1;
                            if (!repeat) l.counts[i]++;
                        }
                        j++;
                    }
                }
                Test c = test(l.counts, lib);
                int positive = 0;
                for (var cell : l.index.entrySet()) {
                    int i = cell.getValue();
                    boolean multiplet = c.q[i] < q;
                    if (multiplet) positive++;
                    calls.printRecord(lib, cell.getKey(), l.barcodes.get(i), l.counts[i], c.p[i], c.q[i], multiplet);
                }
                if (positive == l.index.size())
                    warnings.add("All cells in " + lib + " meet the threshold. Inspect mean_regions, depth and --q before filtering.");
                total += positive;
                summary.printRecord(lib, l.index.size(), score ? l.regions.size() : "NA",
                        score ? removed : "NA", c.mean, positive);
            }
        }
        cells.check();
        if (score) matrix.check();
        m.put("multiplets", total);
    }
}
