/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Reshape the two directional CellPhoneDB score columns selected in the P100 figure script. */
final class CcplotrPrepare {
    private CcplotrPrepare() {}
    static final Set<String> OPTIONS = Set.of("scores", "sender", "receiver", "averages", "out");

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String sender = FollowupSupport.required(options, "sender");
        String receiver = FollowupSupport.required(options, "receiver");
        CcplotrTable.checkLabel(sender);
        CcplotrTable.checkLabel(receiver);
        if (sender.equals(receiver)) throw new IOException("Supply two distinct cell types for the bidirectional score table");
        String forward = sender + "|" + receiver;
        String reverse = receiver + "|" + sender;
        var scores = GgdistData.file(options, "scores", manifest);
        var genes = new LinkedHashSet<String>();
        long total = 0, emitted = 0;
        try (var table = CcplotrTable.open(scores, "gene_a", "gene_b", forward, reverse);
             var writer = VariantScoreAnalysis.output(dir, "interactions.tsv", "source", "target", "ligand", "receptor", "score")) {
            for (var row : table) {
                CcplotrTable.checkWidth(row);
                total++;
                String ligand = row.get("gene_a");
                String receptor = row.get("gene_b");
                if (CcplotrTable.missing(ligand) || CcplotrTable.missing(receptor)) continue;
                double outgoing = CcplotrTable.number(row, forward);
                double incoming = CcplotrTable.number(row, reverse);
                if (!(outgoing > 0 || incoming > 0)) continue;
                CcplotrTable.checkLabel(ligand);
                CcplotrTable.checkLabel(receptor);
                genes.add(ligand);
                genes.add(receptor);
                if (outgoing > 0) {
                    writer.printRecord(sender, receiver, ligand, receptor, outgoing);
                    emitted++;
                }
                if (incoming > 0) {
                    writer.printRecord(receiver, sender, ligand, receptor, incoming);
                    emitted++;
                }
            }
        }
        manifest.put("score_table_rows", total);
        manifest.put("positive_directed_interactions", emitted);
        manifest.put("selected_genes", genes.size());
        if (options.containsKey("averages")) {
            var averages = GgdistData.file(options, "averages", manifest);
            long values = 0;
            try (var table = CcplotrTable.open(averages, "gene");
                 var writer = VariantScoreAnalysis.output(dir, "expression.tsv", "gene", "cell_type", "mean_exp")) {
                var columns = table.getHeaderNames().stream().filter(s -> !s.equals("gene")).toList();
                if (columns.isEmpty()) throw new IOException("The averages table needs an expression column for each cluster");
                for (var row : table) {
                    CcplotrTable.checkWidth(row);
                    if (!genes.contains(row.get("gene"))) continue;
                    for (String column : columns) {
                        // The study uses gsub("RNA.", "", .), then replaces literal dots with underscores.
                        String cell = column.replaceAll("RNA.", "").replace('.', '_');
                        CcplotrTable.checkLabel(cell);
                        double value = CcplotrTable.number(row, column);
                        writer.printRecord(row.get("gene"), cell, Double.isNaN(value) ? "NA" : value);
                        values++;
                    }
                }
            }
            manifest.put("cluster_average_values", values);
        }
        if (emitted == 0) warnings.add("The two selected columns contain no positive scores for complete gene pairs. Check the cell labels and input table before plotting.");
    }
}
