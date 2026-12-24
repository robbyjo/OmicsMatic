/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.stats.SeuratCellCycle;
import org.jlinalg.stats.SeuratModuleScore;

/** Score supplied signatures on one normalized assay layer in two passes over the matrix. */
final class SeuratModuleCli {
    private SeuratModuleCli() {}

    // Preserve padding so label() can reject it rather than matching a different feature.
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();

    private static final String HELP = """
            seurat-module --expression DATA.tsv[.gz] --modules MODULES.tsv[.gz] --out NEW
              [--nbin 24] [--ctrl 100] [--seed 1]
            seurat-module cycle --expression DATA.tsv[.gz] --modules PHASES.tsv[.gz] --out NEW
              [--nbin 24] [--ctrl SHORTER_LIST_SIZE] [--seed 1]
            For cycle use exactly S and G2M in the module column. Missing genes trigger
            a warning and are listed in features.tsv. Provide at least two matching
            genes per phase. Default ctrl uses the shorter list before matching.
            Review the two scores, predicted phase and S minus G2M contrast in scores.tsv.
            For other signatures use the command without cycle, with complete lists.
            Java implementation of Seurat AddModuleScore for one supplied normalized layer.
            DATA has a gene header followed by unique cell IDs, one feature per row.
            MODULES has module and gene columns. Supply complete, case-sensitive names
            in the intended order. Use the entire data matrix as the control pool.
            Keep row and module order stable. Use at least two cells. No normalization,
            imputation, alias lookup or clustering. Remove padding from identifiers.
            Read scores.tsv, controls.tsv, bins.tsv and manifest.yaml. Review WARNINGS.md.
            SKIP3. Restore missing inputs. FAIL2. Check the names, numeric values and
            control bin sizes, then rerun in a new directory. No Seurat runtime required.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || args[0].equals("-h")
                || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean cycle = args[0].equals("cycle");
            String[] flags = cycle ? Arrays.copyOfRange(args, 1, args.length) : args;
            var options = FollowupSupport.options(flags, Set.of("expression", "modules", "nbin", "ctrl", "seed", "out"));
            return VariantScoreAnalysis.execute("seurat-module", cycle ? "cycle" : "score", options, out, err, (dir, manifest, warnings) -> {
                int bins = FollowupSupport.integer(options, "nbin", 24, 2, 1000000);
                int seed = FollowupSupport.integer(options, "seed", 1, 0, Integer.MAX_VALUE);
                Pin expression = AnalysisFileSupport.input(options, "expression");
                Pin modules = AnalysisFileSupport.input(options, "modules");
                manifest.put("input_sha256", Map.of("expression", expression.sha256(), "modules", modules.sha256()));
                manifest.put("nbin", bins);
                manifest.put("seed", seed);
                var data = summarize(expression);
                var requested = definitions(modules, data, cycle, dir, warnings);
                var signatures = requested.sets();
                int ctrl = FollowupSupport.integer(options, "ctrl", requested.defaultCtrl(), 1, 1000000);
                manifest.put("ctrl", ctrl);
                if (cycle) {
                    manifest.put("ctrl_source", options.containsKey("ctrl") ? "explicit" : "shorter supplied signature");
                    manifest.put("score_order", "S then G2M, signature and first-draw order");
                }
                String[] labels = signatures.keySet().toArray(String[]::new);
                int[][] features = signatures.values().stream()
                        .map(set -> set.stream().mapToInt(Integer::intValue).toArray()).toArray(int[][]::new);
                var selection = SeuratModuleScore.plan(data.means(), features, bins, ctrl, seed);
                int[][] controls = selection.controls();
                int[] assignment = selection.bins();
                manifest.put("features", data.genes().size());
                manifest.put("cells", data.cells().size());
                manifest.put("modules", labels.length);
                manifest.put("control_pool", "all supplied features, including signature features");
                try (var table = VariantScoreAnalysis.output(dir, "bins.tsv", "gene", "mean", "bin")) {
                    for (int i = 0; i < assignment.length; i++)
                        table.printRecord(data.genes().get(i), data.means()[i], assignment[i]);
                }
                int overlaps = 0;
                try (var table = VariantScoreAnalysis.output(dir, "controls.tsv", "module", "rank", "gene", "in_module")) {
                    for (int m = 0; m < labels.length; m++) {
                        var members = signatures.get(labels[m]);
                        for (int j = 0; j < controls[m].length; j++) {
                            int index = controls[m][j];
                            boolean included = members.contains(index);
                            if (included) overlaps++;
                            table.printRecord(labels[m], j + 1, data.genes().get(index), included);
                        }
                    }
                }
                manifest.put("module_control_overlaps", overlaps);
                if (overlaps > 0) warnings.add("WARNING. " + overlaps + " module-control pairs include a signature feature. "
                        + "Seurat samples from the full pool. Review in_module in controls.tsv before interpretation.");
                double[][] scores = score(expression, data, features, controls, cycle);
                if (cycle) writeCycle(dir, data, scores, warnings);
                else {
                    var header = new ArrayList<>(List.of("cell"));
                    header.addAll(Arrays.asList(labels));
                    try (var table = VariantScoreAnalysis.output(dir, "scores.tsv", header.toArray(String[]::new))) {
                        var fields = new Object[labels.length + 1];
                        for (int j = 0; j < data.cells().size(); j++) {
                            fields[0] = data.cells().get(j);
                            for (int m = 0; m < labels.length; m++) fields[m + 1] = scores[m][j];
                            table.printRecord(fields);
                        }
                    }
                }
                expression.check();
                modules.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See seurat-module --help.");
            return 2;
        }
    }

    private record Data(List<String> cells, List<String> genes, double[] means) {}

    private static String label(String x) throws IOException {
        if (x.isBlank() || !x.equals(x.strip()) || x.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonblank names without control characters or surrounding spaces");
        return x;
    }

    private static double value(String token, String gene, String cell) throws IOException {
        try {
            double v = Double.parseDouble(token);
            if (Double.isFinite(v)) return v;
        } catch (NumberFormatException ignored) {
            // Report the affected measurement below.
        }
        throw new IOException("Supply finite expression for " + gene + " in " + cell);
    }

    private static Data summarize(Pin expression) throws IOException {
        try (var input = AnalysisFileSupport.open(expression.path(), TSV, "gene")) {
            var header = input.getHeaderNames();
            if (header.size() < 3 || !header.get(0).equals("gene"))
                throw new IOException("Start the expression header with gene followed by at least two cells");
            List<String> cells = List.copyOf(header.subList(1, header.size()));
            for (var cell : cells) label(cell);
            var names = new LinkedHashSet<String>();
            var means = new ArrayList<Double>();
            for (var row : input) {
                String gene = label(AnalysisFileSupport.field(row, "gene"));
                if (!names.add(gene)) throw new IOException("Duplicate expression feature " + gene);
                double sum = 0;
                for (int j = 0; j < cells.size(); j++) sum += value(row.get(j + 1), gene, cells.get(j));
                if (!Double.isFinite(sum)) throw new IOException("Expression sum overflow for " + gene);
                means.add(sum / cells.size());
            }
            expression.check();
            if (names.isEmpty()) throw new IOException("Supply expression rows");
            return new Data(cells, List.copyOf(names), means.stream().mapToDouble(Double::doubleValue).toArray());
        }
    }

    private record Signatures(Map<String,Set<Integer>> sets, int defaultCtrl) {}

    private static Signatures definitions(Pin modules, Data data, boolean cycle, Path dir,
                                          List<String> warnings) throws IOException {
        var lookup = new HashMap<String,Integer>();
        for (int i = 0; i < data.genes().size(); i++) lookup.put(data.genes().get(i), i);
        var requested = new LinkedHashMap<String,Set<String>>();
        try (var input = AnalysisFileSupport.open(modules.path(), TSV, "module", "gene")) {
            for (var row : input) {
                String name = label(AnalysisFileSupport.field(row, "module"));
                String gene = label(AnalysisFileSupport.field(row, "gene"));
                if (name.equals("cell")) throw new IOException("Rename the module named cell to avoid a column collision");
                if (!requested.computeIfAbsent(name, unused -> new LinkedHashSet<>()).add(gene))
                    throw new IOException("Remove repeated gene " + gene + " in module " + name);
            }
        }
        modules.check();
        if (requested.isEmpty()) throw new IOException("Supply at least one module");
        if (cycle && !requested.keySet().equals(Set.of("S", "G2M")))
            throw new IOException("Use exactly the module names S and G2M for cell-cycle scoring");
        // CellCycleScoring fixes ctrl before AddModuleScore intersects with the available genes.
        int ctrl = cycle ? Math.min(requested.get("S").size(), requested.get("G2M").size()) : 100;
        var sets = new LinkedHashMap<String,Set<Integer>>();
        try (var coverage = cycle ? VariantScoreAnalysis.output(dir, "features.tsv", "module", "gene", "present") : null) {
            for (String name : cycle ? List.of("S", "G2M") : requested.keySet()) {
                var indices = new LinkedHashSet<Integer>();
                for (String gene : requested.get(name)) {
                    Integer index = lookup.get(gene);
                    if (coverage != null) coverage.printRecord(name, gene, index != null);
                    if (index != null) indices.add(index);
                    else if (!cycle) throw new IOException("Unknown gene " + gene + " in " + name + ". Check exact feature names");
                }
                int missing = requested.get(name).size() - indices.size();
                if (cycle && indices.size() < 2)
                    throw new IOException("Supply at least two matching feature names from " + name
                            + " in the expression file. Check exact identifiers and letter case");
                if (missing > 0) warnings.add("WARNING. " + name + " has " + missing + " absent genes. "
                        + "Only matching genes were scored. Review features.tsv and verify exact names before use.");
                sets.put(name, indices);
            }
        }
        return new Signatures(sets, ctrl);
    }

    private static void writeCycle(Path dir, Data data, double[][] scores, List<String> warnings)
            throws IOException {
        int ties = 0;
        try (var table = VariantScoreAnalysis.output(dir, "scores.tsv", "cell", "S.Score", "G2M.Score",
                "Phase", "CC.Difference")) {
            for (int j = 0; j < data.cells().size(); j++) {
                var call = new SeuratCellCycle.Assignment(scores[0][j], scores[1][j]);
                if (call.phase().equals("Undecided")) ties++;
                table.printRecord(data.cells().get(j), call.sScore(), call.g2mScore(), call.phase(), call.difference());
            }
        }
        if (ties > 0) warnings.add("WARNING. " + ties + " cells have tied nonnegative scores. "
                + "Keep their phase as Undecided and check expression and feature coverage.");
    }

    // Exact zero and tie decisions depend on summation order. Cache only selected nonzero
    // values for cycle mode, then reduce in signature order and first-draw control order.
    private record SparseRow(int[] cells, double[] values) {
        void addTo(double[] sums) {
            for (int k = 0; k < cells.length; k++) sums[cells[k]] += values[k];
        }
    }

    // A nonnegative index contributes to the signature. Its bitwise complement
    // contributes to the control. A feature may have both roles in a module.
    private static double[][] score(Pin expression, Data data, int[][] features, int[][] controls, boolean cycle) throws IOException {
        var roles = new HashMap<Integer,List<Integer>>();
        for (int m = 0; m < features.length; m++) {
            for (int i : features[m]) roles.computeIfAbsent(i, k -> new ArrayList<>()).add(m);
            for (int i : controls[m]) roles.computeIfAbsent(i, k -> new ArrayList<>()).add(~m);
        }
        int n = data.cells().size();
        var signal = new double[features.length][n];
        var background = new double[features.length][n];
        SparseRow[] selectedRows = cycle ? new SparseRow[data.genes().size()] : null;
        int[] indices = new int[cycle ? n : 0];
        double[] values = new double[indices.length];
        int i = 0;
        try (var input = AnalysisFileSupport.open(expression.path(), TSV, "gene")) {
            var header = input.getHeaderNames();
            if (!header.get(0).equals("gene") || !data.cells().equals(header.subList(1, header.size())))
                throw new IOException("Cell order changed between passes");
            for (var row : input) {
                String gene = AnalysisFileSupport.field(row, "gene");
                if (i >= data.genes().size() || !gene.equals(data.genes().get(i)))
                    throw new IOException("Feature order changed between passes");
                var selected = roles.get(i++);
                if (selected == null) continue;
                int used = 0;
                for (int j = 0; j < n; j++) {
                    double v = value(row.get(j + 1), gene, data.cells().get(j));
                    if (cycle) {
                        if (v != 0) {
                            indices[used] = j;
                            values[used++] = v;
                        }
                    } else for (int m : selected) {
                        if (m >= 0) signal[m][j] += v;
                        else background[~m][j] += v;
                    }
                }
                if (cycle) selectedRows[i - 1] = new SparseRow(Arrays.copyOf(indices, used), Arrays.copyOf(values, used));
            }
        }
        if (i != data.genes().size()) throw new IOException("Changed feature count between passes");
        for (int m = 0; m < features.length; m++) {
            if (cycle) {
                for (int idx : features[m]) selectedRows[idx].addTo(signal[m]);
                for (int idx : controls[m]) selectedRows[idx].addTo(background[m]);
            }
            for (int j = 0; j < n; j++) {
                signal[m][j] = signal[m][j] / features[m].length - background[m][j] / controls[m].length;
                if (!Double.isFinite(signal[m][j])) throw new IOException("Score overflow in " + data.cells().get(j));
            }
        }
        return signal;
    }
}
