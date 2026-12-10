/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

/** Native MAGIC fixed-time diffusion of existing quantitative measurements. */
public final class MagicNativeCli {
    private MagicNativeCli() {}

    public static final String HELP = """
        magic impute --expression CELLS_BY_GENES.tsv --out NEW
              [--genes NAMES.txt] [--knn 5] [--knn-max N] [--decay 1|none] [--t 3]
              [--n-pca 100|none] [--solver exact|approximate] [--seed 0]
              [--coordinates CELL_COORDINATES.tsv | --graph GRAPH.tsv]
              [--bandwidth-precision float32|float64] [--export-graph true|false]
        Each dense input starts with cell, then named numeric columns. Named genes are returned
        in expression-column order. Uses Euclidean neighborhoods and fixed positive diffusion time.
        Supplied graph coordinates or a symmetric exported affinity/transition table support
        exact diffusion of expression on an existing embedding or graph.
        """;

    private static final Set<String> OPTIONS = Set.of("expression", "genes", "knn", "knn-max", "decay", "t", "n-pca",
            "solver", "seed", "coordinates", "graph", "bandwidth-precision", "export-graph", "out");

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("magic", "impute", options, out, err,
                    (work,manifest,warnings) -> impute(options,work,manifest,warnings));
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See magic impute --help.");
            return 2;
        }
    }

    private static int positive(String s, String option) throws IOException {
        try {
            int value = Integer.parseInt(s);
            if (value > 0) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a positive integer for --" + option);
    }

    private static void impute(Map<String,String> opts, Path work, Map<String,Object> manifest,
                               List<String> warnings) throws Exception {
        Path path = Path.of(FollowupSupport.required(opts, "expression"));
        var expr = MagicNativeInput.read(path);
        var selected = opts.containsKey("genes") ? Path.of(opts.get("genes")) : null;
        int[] columns = MagicNativeInput.columns(expr.features(), selected, warnings);
        String solver = opts.getOrDefault("solver", "exact");
        if (!Set.of("approximate", "exact").contains(solver)) throw new IOException("Expected --solver exact or approximate");
        String precision = opts.getOrDefault("bandwidth-precision", "float32");
        if (!Set.of("float32", "float64").contains(precision)) throw new IOException("Expected --bandwidth-precision float32 or float64");
        String export = opts.getOrDefault("export-graph", "false");
        if (!Set.of("false", "true").contains(export)) throw new IOException("Expected --export-graph true or false");
        String time = opts.getOrDefault("t", "3");
        if (time.equals("auto")) throw new IOException("Use magic impute-original for automatic Procrustes diffusion time, or specify a fixed positive --t");
        int steps = positive(time, "t");
        long seed = Long.parseLong(opts.getOrDefault("seed", "0"));
        if (seed < 0 || seed > 0xffffffffL) throw new IOException("Expected a uint32 NumPy seed");
        var pcText = opts.getOrDefault("n-pca", "100");
        int pcs = pcText.equals("none") ? 0 : positive(pcText, "n-pca");
        var decayText = opts.getOrDefault("decay", "1");
        double decay = decayText.equals("none") ? Double.NaN : Double.parseDouble(decayText);
        if (!decayText.equals("none") && (!(decay > 0) || !Double.isFinite(decay))) throw new IOException("Expected positive finite --decay or none");
        int k = positive(opts.getOrDefault("knn", "5"), "knn");
        int kMax = opts.containsKey("knn-max") ? positive(opts.get("knn-max"), "knn-max") : Math.multiplyExact(3, k);
        if (opts.containsKey("graph") && opts.containsKey("coordinates")) throw new IOException("Choose only one of --coordinates and --graph");
        if (opts.containsKey("graph") && List.of("knn", "knn-max", "decay", "bandwidth-precision").stream().anyMatch(opts::containsKey))
            throw new IOException("A supplied --graph already defines the affinities. Remove graph-construction parameters");
        boolean external = opts.containsKey("graph") || opts.containsKey("coordinates");
        if (external && (solver.equals("approximate") || opts.containsKey("n-pca")))
            throw new IOException("Use --solver exact and omit --n-pca when supplying coordinates or a fixed graph");
        if (!external && pcs != 0 && pcs < expr.features().size() && pcs >= expr.cells().size())
            warnings.add("PCA was disabled as in graphtools because the requested rank reached the smaller matrix dimension.");
        MagicNativeInput.Projection projection = null;
        double[][] coordinates = expr.values();
        if (opts.containsKey("coordinates")) {
            var coords = Path.of(opts.get("coordinates"));
            coordinates = MagicNativeInput.align(MagicNativeInput.read(coords), expr.cells());
            manifest.put("coordinates_sha256", FollowupSupport.hash(coords));
        } else if (!external && pcs > 0 && pcs < Math.min(expr.cells().size(), expr.features().size())) {
            projection = MagicNativeInput.project(expr.values(), pcs, seed);
            coordinates = projection.points();
        }
        MagicDiffusionGraph graph;
        if (opts.containsKey("graph")) {
            var graphPath = Path.of(opts.get("graph"));
            graph = MagicDiffusionGraph.read(graphPath, expr.cells());
            manifest.put("graph_sha256", FollowupSupport.hash(graphPath));
        } else {
            graph = MagicDiffusionGraph.build(coordinates, k, kMax, decay, precision.equals("float32"), warnings);
        }
        boolean shortList = selected != null && columns.length < coordinates[0].length;
        boolean usePcs = solver.equals("approximate") && !shortList && projection != null;
        if (solver.equals("approximate") && shortList)
            warnings.add("The named subset is smaller than graph dimension; MAGIC uses exact gene-space diffusion for this call.");
        double[][] signal = usePcs ? coordinates : MagicNativeInput.selected(expr.values(), columns);
        double[][] result = graph.diffuse(signal, steps);
        if (usePcs) result = projection.invert(result, columns);
        writeMatrix(work, expr, columns, result);
        if (export.equals("true")) {
            try (var file = VariantScoreAnalysis.output(work, "graph.tsv", "cell", "neighbor", "affinity", "transition")) {
                graph.write(file, expr.cells());
            }
        }
        boolean[] measured = new boolean[expr.features().size()];
        for (double[] row : expr.values())
            for (int j = 0; j < measured.length; j++) if (row[j] != 0) measured[j] = true;
        int empty = 0;
        for (boolean observed : measured) if (!observed) empty++;
        if (empty > 0) warnings.add(empty + " genes have zero expression in every input cell.");
        manifest.put("expression_sha256", FollowupSupport.hash(path));
        if (selected != null) manifest.put("genes_sha256", FollowupSupport.hash(selected));
        manifest.put("release", "magic-impute 3.0.0");
        manifest.put("cells", expr.cells().size());
        manifest.put("output_genes", columns.length);
        manifest.put("graph_entries", graph.entries());
        manifest.put("graph_dimensions", opts.containsKey("graph") ? null : coordinates[0].length);
        manifest.put("solver_requested", solver);
        manifest.put("diffusion_space", usePcs ? "PCA with inverse projection" : "original expression");
        manifest.put("seed", seed);
        manifest.put("steps", steps);
        manifest.put("bandwidth_precision", external && opts.containsKey("graph") ? "supplied affinity" : precision);
    }

    private static void writeMatrix(Path work, MagicNativeInput.Matrix expr, int[] selected, double[][] values) throws IOException {
        var header = new String[selected.length+1];
        header[0] = "cell";
        for (int j = 0; j < selected.length; j++) header[j+1] = expr.features().get(selected[j]);
        try (var file = VariantScoreAnalysis.output(work, "imputed.tsv", header)) {
            var fields = new Object[header.length];
            for (int i = 0; i < values.length; i++) {
                fields[0] = expr.cells().get(i);
                for (int j = 0; j < selected.length; j++) {
                    if (!Double.isFinite(values[i][j])) throw new IOException("Nonfinite imputed value for " + fields[0] + " / " + header[j+1]);
                    fields[j+1] = values[i][j];
                }
                file.printRecord(fields);
            }
        }
    }
}
