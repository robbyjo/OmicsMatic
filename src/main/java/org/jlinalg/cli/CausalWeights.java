/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.CausalFitCli.node;

/** Sparse stored counts per feature, matching the R046 cell-type subset X.getnnz(axis=0). */
final class CausalWeights {
    private CausalWeights() {}

    static Map<String,Double> read(Map<String,Path> files, String target, boolean atlas,
                                    Map<String,Long> counts, List<String> warnings) throws IOException {
        Map<String,Double> weights = new LinkedHashMap<>();
        if (files.containsKey("weights")) {
            if (files.size() != 1 || target != null)
                throw new IOException("Use either --weights or expression data with a target");
            try (var f = CausalPrior.table(files.get("weights"),"node","weight")) {
                for (var r : f) {
                    String n = node(field(r,"node"));
                    double w = number(field(r,"weight"),"weight");
                    if (w < 0 || w > 1 || weights.put(n,w) != null)
                        throw new IOException("Use one weight in [0,1] per node");
                }
            }
            if (weights.isEmpty()) throw new IOException("Supply at least one node weight");
            return weights;
        }
        if (files.isEmpty() && target == null) return weights;
        if (!files.keySet().equals(Set.of("expression","genes","cells")))
            throw new IOException("Supply --expression, --genes and --cells together");
        if (atlas && target != null && !target.equals("Monocyte"))
            throw new IOException("The R046 scores require the Monocyte target");
        if (atlas) target = "Monocyte";
        if (target == null || target.isBlank()) throw new IOException("Select --target for the expression subset");

        var genes = new LinkedHashSet<String>();
        try (var f = CausalPrior.table(files.get("genes"),"node")) {
            for (var r : f) {
                if (!genes.add(node(field(r,"node")))) throw new IOException("Duplicate gene name");
            }
        }
        var cells = new HashSet<String>();
        var selected = new BitSet();
        try (var f = CausalPrior.table(files.get("cells"),"cell","cell_type")) {
            for (var r : f) {
                if (!cells.add(field(r,"cell"))) throw new IOException("Duplicate cell identifier");
                if (field(r,"cell_type").equals(target)) selected.set(cells.size()-1);
            }
        }
        int n = selected.cardinality();
        if (genes.isEmpty() || n == 0) throw new IOException("Supply genes and at least one cell of the requested type");
        counts.put("genes",(long)genes.size());
        counts.put("cells",(long)cells.size());
        counts.put("target_cells",(long)n);
        int[] frequency = new int[genes.size()];
        long read = 0, zeros = 0;
        try (var in = FollowupSupport.textReader(files.get("expression"))) {
            String line = in.readLine();
            if (line == null || !line.strip().matches(
                    "(?i)%%MatrixMarket\\s+matrix\\s+coordinate\\s+(real|integer)\\s+general"))
                throw new IOException("Use a real or integer general coordinate Matrix Market file");
            boolean integers = line.toLowerCase(Locale.ROOT).contains("integer");
            String[] shape = triple(data(in));
            if (positive(shape[0],"gene count") != genes.size() || positive(shape[1],"cell count") != cells.size())
                throw new IOException("Expected a genes-by-cells matrix matching both annotation files");
            long entries = Long.parseLong(shape[2]);
            if (entries < 0) throw new IOException("Negative Matrix Market entry count");
            while ((line = data(in)) != null) {
                if (++read > entries) throw new IOException("Extra Matrix Market entries");
                String[] p = triple(line);
                int row = positive(p[0],"gene index")-1, col = positive(p[1],"cell index")-1;
                if (row >= genes.size() || col >= cells.size())
                    throw new IOException("Coordinate out of bounds at entry " + read);
                double value = integers ? Long.parseLong(p[2]) : number(p[2],"expression");
                if (selected.get(col)) {
                    if (value == 0) zeros++;
                    if (++frequency[row] > n)
                        throw new IOException("Stored count exceeds target cells. Check repeated coordinates");
                }
            }
            if (read != entries) throw new IOException("Incomplete Matrix Market entries");
        } catch (NumberFormatException e) {
            throw new IOException("Expected integer counts and declared integer values in Matrix Market data",e);
        }
        counts.put("stored_entries",read);
        counts.put("selected_explicit_zeros",zeros);
        warnings.add("Weights count stored entries per selected cell, including " + zeros
                + " explicit zeros. Check matrix orientation, annotation order and repeated coordinates.");
        int i = 0;
        for (String gene : genes) weights.put(gene,(double)frequency[i++]/n);
        return weights;
    }

    private static String data(BufferedReader in) throws IOException {
        String line;
        while ((line = in.readLine()) != null) {
            line = line.strip();
            if (!line.isEmpty() && !line.startsWith("%")) return line;
        }
        return null;
    }

    private static String[] triple(String line) throws IOException {
        String[] xs = line == null ? new String[0] : line.split("\\s+");
        if (xs.length != 3) throw new IOException("Expected three fields in the Matrix Market record");
        return xs;
    }
}
