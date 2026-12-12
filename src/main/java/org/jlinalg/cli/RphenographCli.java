/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.singlecell.RphenographClustering;

final class RphenographCli {
    private RphenographCli() {}
    private static final String HELP = """
            rphenograph cluster --input CELLS.tsv[.gz] [--k 30] [--seed 1] [--threads N] [--igraph-version 2.3.1|2.0.3] [--tables full|membership] --out NEW_DIRECTORY
            rphenograph cluster-original --input CELLS.tsv [--k 30] [--seed 1] [--tables full|membership] [--rscript Rscript] [--r-library DIR] --out NEW_DIRECTORY
            Supply literal cell identifiers in the first column, followed by finite numeric features.
            Use the transformed or corrected coordinates appropriate to your experiment.
            cluster computes exact RANN-style Euclidean neighbors, the half-Jaccard weighted graph and
            weighted Louvain communities in Java. Rows without a positive graph link receive NA.
            neighbors.tsv, edges.tsv and membership.tsv retain cell identifiers. summary.json records the
            modularity and graph sizes. See WARNINGS.md for skipped inputs (exit 3) or invalid data (exit 2).
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("cluster-original")) return RphenographOriginal.run(args, out, err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("cluster")) throw new IllegalArgumentException("Select cluster or cluster-original");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("input", "out", "k", "seed", "threads", "tables", "igraph-version"));
            return VariantScoreAnalysis.execute("Rphenograph", "cluster", options, out, err,
                    (dir, manifest, warnings) -> analyze(options, dir, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See rphenograph --help.");
            return 2;
        }
    }

    private record Cells(String[] ids, double[][] values, int features) {}

    private static Cells read(Path path) throws IOException {
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply a readable cell-by-feature matrix at " + path);
        try (var reader = FollowupSupport.textReader(path)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("The cell matrix is empty");
            String[] header = line.split("\t", -1);
            if (header.length < 2 || header[0].isBlank()) throw new IOException("Supply a cell-ID column and one or more feature columns");
            var names = new HashSet<String>();
            for (int j = 1; j < header.length; j++) {
                if (header[j].isBlank() || !names.add(header[j])) throw new IOException("Supply distinct nonempty feature names");
            }
            var ids = new ArrayList<String>();
            var seen = new HashSet<String>();
            var values = new ArrayList<double[]>();
            while ((line = reader.readLine()) != null) {
                String[] columns = line.split("\t", -1);
                int row = ids.size() + 2;
                if (columns.length != header.length) throw new IOException("Wrong column count on line " + row);
                if (columns[0].isBlank() || !seen.add(columns[0])) throw new IOException("Duplicate or empty cell identifier on line " + row);
                double[] v = new double[columns.length - 1];
                for (int j = 1; j < columns.length; j++) {
                    try { v[j - 1] = Double.parseDouble(columns[j]); }
                    catch (NumberFormatException ex) { throw new IOException("Nonnumeric " + header[j] + " on line " + row); }
                    if (!Double.isFinite(v[j - 1])) throw new IOException("Nonfinite " + header[j] + " on line " + row);
                }
                ids.add(columns[0]);
                values.add(v);
            }
            return new Cells(ids.toArray(String[]::new), values.toArray(double[][]::new), header.length - 1);
        }
    }

    private static void analyze(Map<String,String> options, Path out, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        int k = FollowupSupport.integer(options, "k", 30, 1, Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(options, "seed", 1, 0, Integer.MAX_VALUE);
        int threads = FollowupSupport.integer(options, "threads", 1, 1, 256);
        Path input = Path.of(FollowupSupport.required(options, "input"));
        String tables = options.getOrDefault("tables", "full");
        if (!Set.of("full", "membership").contains(tables)) throw new IOException("Choose --tables full or membership");
        Cells cells = read(input);
        String igraphVersion = options.getOrDefault("igraph-version", "2.3.1");
        var fit = RphenographClustering.cluster(cells.values, k, seed, threads, igraphVersion);
        var coeff = fit.coefficients();
        if (tables.equals("full")) writeGraph(out, cells, fit, k);
        try (var w = Files.newBufferedWriter(out.resolve("membership.tsv"))) {
            w.write("cell\tcluster\n");
            for (int i = 0; i < cells.ids.length; i++) {
                int c = fit.membership()[i];
                w.write(cells.ids[i] + "\t" + (c == 0 ? "NA" : Integer.toString(c)) + "\n");
            }
        }
        int omitted = cells.ids.length - fit.vertices();
        if (omitted != 0) warnings.add(omitted + " cells had no positive graph edge; their cluster is NA. Use --tables full to inspect neighborhood ranks.");
        Map<String,Object> summary = new LinkedHashMap<>();
        summary.put("cells", cells.ids.length);
        summary.put("features", cells.features);
        summary.put("tables", tables); summary.put("igraph_version", igraphVersion);
        summary.put("requested_threads", threads); summary.put("neighbor_threads", fit.neighborThreads());
        summary.put("k", k); summary.put("seed", seed);
        summary.put("graph_vertices", fit.vertices()); summary.put("omitted_cells", omitted);
        summary.put("graph_edges", coeff.positiveRows()); summary.put("clusters", fit.clusters());
        summary.put("modularity", fit.modularity()); summary.put("levels", fit.levels());
        NextflowFiles.writeJson(out.resolve("summary.json"), summary);
        manifest.put("engine", "native Java RANN, Jaccard graph and weighted Louvain");
    }

    private static void writeGraph(Path out, Cells cells, RphenographClustering.Result fit, int k) throws IOException {
        var coeff = fit.coefficients();
        try (var w = Files.newBufferedWriter(out.resolve("neighbors.tsv"))) {
            w.write("cell\trank\tneighbor\n");
            for (int i = 0; i < cells.ids.length; i++) {
                for (int j = 0; j < k; j++) {
                    w.write(cells.ids[i] + "\t" + (j + 1) + "\t" + cells.ids[fit.neighbors()[i*k+j] - 1] + "\n");
                }
            }
        }
        try (var w = Files.newBufferedWriter(out.resolve("edges.tsv"))) {
            w.write("from\tto\tweight\n");
            for (int e = 0; e < coeff.positiveRows(); e++) {
                int a = coeff.fromOneBased(e) - 1, b = coeff.toOneBased(e) - 1;
                if (fit.graphIndex()[a] > fit.graphIndex()[b]) {
                    int swap = a; a = b; b = swap;
                }
                w.write(cells.ids[a] + "\t" + cells.ids[b] + "\t" + coeff.weight(e) + "\n");
            }
        }
    }
}
