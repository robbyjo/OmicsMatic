/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class SpagePrediction {
    private SpagePrediction() {}
    private static final Comparator<String> UNICODE = (a,b) -> Arrays.compare(a.codePoints().toArray(), b.codePoints().toArray());

    static void predict(boolean holdout, Map<String,String> options, Path dir,
                        Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path ref = SpageCli.input(options, "reference", manifest), query = SpageCli.input(options, "spatial", manifest);
        int pv = Integer.parseInt(FollowupSupport.required(options, "n-pv"));
        String solver = options.getOrDefault("pca-solver", "auto");
        if (!Set.of("auto", "full").contains(solver)) throw new IOException("Choose --pca-solver auto or full");
        if (options.containsKey("seed") && options.containsKey("rng-state")) throw new IOException("Supply either --seed or --rng-state");
        SpageRandomState initial;
        if (options.containsKey("rng-state")) {
            initial = SpageRandomState.read(SpageCli.input(options, "rng-state", manifest));
        } else {
            long seed = Long.parseLong(options.getOrDefault("seed", "0"));
            initial = new SpageRandomState(seed);
            manifest.put("seed", seed);
        }
        var rnaGenes = SpageMatrix.header(ref);
        var spatialSet = new HashSet<>(SpageMatrix.header(query));
        var common = rnaGenes.stream().filter(spatialSet::contains).sorted(UNICODE).toList();
        var targets = options.containsKey("genes") ? SpageCli.genes(SpageCli.input(options, "genes", manifest)) :
                holdout ? common : rnaGenes.stream().filter(g -> !spatialSet.contains(g)).sorted(UNICODE).toList();
        if (targets.isEmpty()) throw new IOException("No genes to predict. Check panel overlap or supply --genes");
        var available = new HashSet<>(holdout ? common : rnaGenes);
        for (String g : targets) if (!available.contains(g)) throw new IOException("Target gene lacks required measurements: " + g);
        var selected = new LinkedHashSet<>(common);
        selected.addAll(targets);
        var source = SpageMatrix.read(ref, List.copyOf(selected));
        var spatial = SpageMatrix.read(query, common);
        if (source.cells().size() < SpageModel.NEIGHBORS)
            throw new IOException("SpaGE requires at least 50 reference cells. Supply a larger normalized reference");
        Map<String,Integer> index = index(source.genes());
        var targetColumns = targets.stream().mapToInt(index::get).toArray();
        if (!holdout && targets.stream().anyMatch(spatialSet::contains))
            warnings.add("A requested gene is present in the alignment panel. Use leave-one-out to assess held-out accuracy.");
        int cells = spatial.cells().size();
        double[][] results = new double[cells][targets.size()];
        int fits = holdout ? targets.size() : 1;
        long empty = 0, undefined = 0, ties = 0, missing = 0;
        try (var alignment = VariantScoreAnalysis.output(dir, "alignment.tsv", "fit", "shared_genes", "pv", "cosine", "retained", "reference_solver", "spatial_solver");
             var diagnostics = VariantScoreAnalysis.output(dir, "neighbors-summary.tsv", "fit", "cell_id", "eligible_neighbors", "boundary_tie", "undefined_weights")) {
            for (int f = 0; f < fits; f++) {
                String name = holdout ? targets.get(f) : "joint";
                var panel = holdout ? common.stream().filter(g -> !g.equals(name)).toList() : common;
                if (pv < 1 || pv > Math.min(panel.size(), Math.min(cells, source.cells().size())))
                    throw new IOException("Invalid --n-pv for " + name + ". Choose 1 through min(shared training genes, reference cells, spatial cells)");
                int[] cols = panel.stream().mapToInt(index::get).toArray();
                var model = SpageModel.fit(source.standardized(cols), spatial.standardized(cols), pv, solver.equals("full"), initial.copy());
                if (model.ambiguousPcaBoundary())
                    warnings.add("Fit " + name + " ends at a tied or null PCA component. The selected subspace can vary by solver.");
                for (int k = 0; k < pv; k++)
                    alignment.printRecord(name, panel.size(), k+1, model.cosines()[k], k < model.retained(), model.referenceSolver(), model.spatialSolver());
                int[] predicted = holdout ? new int[]{targetColumns[f]} : targetColumns;
                for (int i = 0; i < cells; i++) {
                    var row = SpageModel.transfer(model.reference(), model.spatial()[i], source.values(), predicted);
                    diagnostics.printRecord(name, spatial.cells().get(i), row.eligible(), row.tiedBoundary(), row.undefinedWeights());
                    System.arraycopy(row.predictions(), 0, results[i], holdout ? f : 0, predicted.length);
                    if (row.eligible() == 0) empty++;
                    if (row.undefinedWeights()) undefined++;
                    if (row.tiedBoundary()) ties++;
                    for (double v : row.predictions()) if (!Double.isFinite(v)) missing++;
                }
            }
        }
        if (empty != 0) warnings.add(empty + " cell-fits have no eligible neighbors. Their upstream empty dot product is zero; exclude these unsupported predictions from interpretation.");
        if (undefined != 0) warnings.add(undefined + " cell-fits have undefined weights. Inspect eligible neighbor counts and use a more diverse reference.");
        if (ties != 0) warnings.add(ties + " cell-fits tied at the 50th neighbor. Native selection uses input order at exact ties; compare with spage original when tied membership matters.");
        if (missing != 0) warnings.add(missing + " nonfinite predictions are recorded as NA. Inspect reference target expression and neighbor diagnostics.");
        write(dir, "predictions.tsv", spatial.cells(), targets, results);
        manifest.put("pca_solver_policy", solver.equals("full") ? "full" : "scikit-learn-0.24-and-1.2-auto");
        manifest.put("requested_principal_vectors", pv);
        manifest.put("minimum_pv_cosine_exclusive", SpageModel.MIN_COSINE);
        manifest.put("neighbors", SpageModel.NEIGHBORS);
        manifest.put("reference_cells", source.cells().size());
        manifest.put("spatial_cells", cells);
        manifest.put("shared_genes", common.size());
        manifest.put("targets", targets);
        manifest.put("fits", fits);
        manifest.put("empty_neighborhoods", empty);
        manifest.put("undefined_weights", undefined);
        manifest.put("tied_boundaries", ties);
        manifest.put("nonfinite_predictions", missing);
    }

    static void assemble(Map<String,String> options, Path dir, Map<String,Object> manifest,
                         List<String> warnings) throws IOException {
        var measuredPath = SpageCli.input(options, "measured", manifest);
        var predictionPath = SpageCli.input(options, "predictions", manifest);
        var order = SpageCli.genes(SpageCli.input(options, "genes", manifest));
        var measuredGenes = new HashSet<>(SpageMatrix.header(measuredPath));
        var predictedGenes = new HashSet<>(SpageMatrix.header(predictionPath));
        var measured = SpageMatrix.read(measuredPath, order.stream().filter(measuredGenes::contains).toList());
        var missing = order.stream().filter(g -> !measuredGenes.contains(g)).toList();
        for (String g : missing) if (!predictedGenes.contains(g)) throw new IOException("Missing clock gene " + g + ". Supply its measured or imputed expression");
        var predicted = SpageMatrix.read(predictionPath, missing);
        var cellIndex = index(predicted.cells());
        if (cellIndex.size() != measured.cells().size() || !cellIndex.keySet().containsAll(measured.cells()))
            throw new IOException("Clock input assembly requires matching measured and predicted spatial cell IDs");
        var measuredIndex = index(measured.genes());
        var predictedIndex = index(predicted.genes());
        double[][] result = new double[measured.cells().size()][order.size()];
        long floors = 0, nonfinite = 0;
        for (int i = 0; i < result.length; i++) {
            int row = cellIndex.get(measured.cells().get(i));
            for (int j = 0; j < order.size(); j++) {
                String g = order.get(j);
                Integer col = measuredIndex.get(g);
                double v = col == null ? predicted.values()[row][predictedIndex.get(g)] : measured.values()[i][col];
                if (v < 0) {v = 0; floors++;}
                if (!Double.isFinite(v)) nonfinite++;
                result[i][j] = v;
            }
        }
        if (nonfinite != 0) warnings.add(nonfinite + " clock-input values are missing. Inspect measured and predicted matrices before applying a clock.");
        write(dir, "clock-input.tsv", measured.cells(), order, result);
        manifest.put("measured_genes", measured.genes().size());
        manifest.put("imputed_genes", missing.size());
        manifest.put("values_floored", floors);
        manifest.put("missing_values", nonfinite);
    }

    private static Map<String,Integer> index(List<String> labels) {
        var map = new HashMap<String,Integer>();
        for (int i = 0; i < labels.size(); i++) map.put(labels.get(i), i);
        return map;
    }

    private static void write(Path dir, String file, List<String> cells, List<String> genes, double[][] values) throws IOException {
        var header = new ArrayList<>(List.of("cell_id"));
        header.addAll(genes);
        try (var output = VariantScoreAnalysis.output(dir, file, header.toArray(String[]::new))) {
            Object[] row = new Object[header.size()];
            for (int i = 0; i < cells.size(); i++) {
                row[0] = cells.get(i);
                for (int j = 0; j < genes.size(); j++) row[j+1] = Double.isFinite(values[i][j]) ? values[i][j] : "NA";
                output.printRecord(row);
            }
        }
    }
}
