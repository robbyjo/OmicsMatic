/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.singlecell.ScarchesTransfer;
import static org.jlinalg.cli.FollowupSupport.*;

final class ScarchesTransferCli {
    private ScarchesTransferCli() {}

    private static final String HELP = """
            scarches-transfer --reference REF.tsv --query QUERY.tsv --labels LABELS.tsv
              --label-prefix PREFIX --out NEW_DIR [--neighbors K] [--min-probability P]
            Reference and query tables start with cell followed by the same ordered latent axes.
            The reference label table starts with cell. Matching annotation columns are selected by prefix.
            Default K is 15 for ArchMap. Provide 50 for the scArches package default.
            The optional cutoff labels lower-probability votes Unknown. Read WARNINGS.md for affected cells.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"})) { out.print(HELP); return 0; }
        try {
            var opts = options(args, Set.of("reference","query","labels","label-prefix","neighbors","min-probability","out"));
            transaction(opts, "scarches-transfer", (dir,manifest) -> execute(opts,dir,manifest,err));
            out.println("Saved scArches predictions, neighbor weights and warnings in " + opts.get("out"));
            return 0;
        } catch (Exception e) {
            err.println("ERROR: " + e.getMessage());
            err.println("Check the reference, query and labels against scarches-transfer --help and rerun in a new directory.");
            return 2;
        }
    }

    private static DelimitedData read(Map<String,String> opts, String key, Map<String,Object> manifest) throws IOException {
        Path file = Path.of(required(opts,key));
        String before = hash(file);
        DelimitedData t = DelimitedData.read(file);
        if (!hash(file).equals(before)) throw new IOException(key + " changed while reading");
        manifest.put(key + "_sha256", before);
        if (t.header().size() < 2 || !t.header().get(0).equals("cell") || new HashSet<>(t.header()).size() != t.header().size())
            throw new IOException(key + " needs a unique header beginning with cell");
        var ids = new HashSet<String>();
        for (String[] row : t.rows())
            if (row[0].isBlank() || !ids.add(row[0])) throw new IOException("Blank or duplicate " + key + " cell ID: " + row[0]);
        return t;
    }

    private static double[] point(String[] row) {
        double[] vector = new double[row.length - 1];
        for (int j = 0; j < vector.length; j++) vector[j] = finite(row[j + 1], "coordinate for " + row[0]);
        return vector;
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest, PrintStream err) throws IOException {
        var ref = read(opts,"reference",manifest);
        var query = read(opts,"query",manifest);
        var labels = read(opts,"labels",manifest);
        if (!ref.header().equals(query.header())) throw new IOException("Supply the same named latent axes in the same order");
        String prefix = required(opts,"label-prefix");
        List<String> names = labels.header().stream().skip(1).filter(n -> n.startsWith(prefix)).toList();
        if (names.isEmpty()) throw new IOException("No annotation column begins with " + prefix);
        Map<String,String[]> byCell = new HashMap<>();
        for (String[] r : labels.rows()) byCell.put(r[0],r);
        if (byCell.size() != ref.rows().size()) throw new IOException("Reference cells and label IDs must match exactly");
        String[][] annotations = new String[names.size()][ref.rows().size()];
        for (int j = 0; j < names.size(); j++) {
            int col = labels.column(names.get(j));
            for (int i = 0; i < ref.rows().size(); i++) {
                String id = ref.rows().get(i)[0];
                String[] row = byCell.get(id);
                if (row == null || row[col].isBlank()) throw new IOException("Supply an explicit " + names.get(j) + " label for " + id);
                annotations[j][i] = row[col];
            }
        }
        int k = integer(opts,"neighbors",15,1,ref.rows().size());
        Double cutoff = opts.containsKey("min-probability") ? number(opts,"min-probability",0) : null;
        var model = new ScarchesTransfer(ref.rows().stream().map(ScarchesTransferCli::point).toArray(double[][]::new));
        int ties = 0, flat = 0, undefined = 0;
        try (var pred = Files.newBufferedWriter(dir.resolve("predictions.tsv"));
             var knn = Files.newBufferedWriter(dir.resolve("neighbors.tsv"))) {
            row(pred,new String[]{"cell","annotation","label","best_probability","uncertainty","boundary_tie","zero_spread","undefined_weights"});
            row(knn,new String[]{"cell","rank","reference_cell","distance","weight"});
            for (String[] cell : query.rows()) {
                var result = model.neighbors(point(cell),k);
                if (result.boundaryTie()) ties++;
                if (result.zeroSpread()) flat++;
                if (result.undefinedWeights()) undefined++;
                for (int i = 0; i < k; i++) {
                    var n = result.neighbors()[i];
                    row(knn,new String[]{cell[0], Integer.toString(i+1), ref.rows().get(n.index())[0],
                            Double.toString(n.distance()),Double.toString(result.weights()[i])});
                }
                for (int j = 0; j < names.size(); j++) {
                    var call = ScarchesTransfer.predict(result,annotations[j],cutoff);
                    row(pred,new String[]{cell[0],names.get(j),call.label() == null ? "" : call.label(),
                            Double.toString(call.probability()),Double.toString(call.uncertainty()),Boolean.toString(result.boundaryTie()),
                            Boolean.toString(result.zeroSpread()),Boolean.toString(result.undefinedWeights())});
                }
            }
        }
        manifest.put("reference_cells",ref.rows().size());
        manifest.put("query_cells",query.rows().size());
        manifest.put("latent_axes",ref.header().subList(1,ref.header().size()));
        manifest.put("annotation_columns",names);
        manifest.put("neighbors",k);
        manifest.put("scarches_source_commit","66deab332e60407ac70f84375ab849b08a5dfab9");
        StringBuilder warnings = new StringBuilder();
        if (ties > 0) warnings.append(ties).append(" query cells have a tie crossing the neighbor boundary. Java uses reference row order. Compare the selected IDs with the originating backend before interpreting these cells.\n");
        if (flat > 0) warnings.append(flat).append(" query cells have zero distance spread. All selected neighbors receive equal weight. Inspect their labels before interpreting the vote.\n");
        if (undefined > 0) warnings.append(undefined).append(" query cells have undefined weights from numerical underflow. Their probability is zero and uncertainty is one. Exclude these calls and check the scale of the supplied embedding.\n");
        Files.writeString(dir.resolve("WARNINGS.md"),warnings.isEmpty() ? "No numerical or neighbor-boundary warnings.\n" : warnings.toString());
        if (!warnings.isEmpty()) err.print("WARNING: " + warnings);
    }
}
