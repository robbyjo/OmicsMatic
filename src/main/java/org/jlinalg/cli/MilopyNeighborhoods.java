/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;

final class MilopyNeighborhoods {
    private MilopyNeighborhoods() {}
    static final Set<String> OPTIONS = Set.of("edition", "cells", "embedding", "connectivities", "distances", "prop", "seed", "precision");

    static void run(Map<String, String> opt, Path dir, Map<String, Object> manifest, List<String> warnings) throws IOException {
        MilopyNative.edition(opt, manifest);
        var cells = MilopyTable.axis(GgdistData.file(opt, "cells", manifest), "cell");
        boolean single = switch (opt.getOrDefault("precision", "float64")) {
            case "float64" -> false;
            case "float32" -> true;
            default -> throw new IOException("Use --precision float32 or float64 to match the source embedding");
        };
        var x = coordinates(GgdistData.file(opt, "embedding", manifest), cells, single);
        var graph = MilopyMatrix.read(GgdistData.file(opt, "connectivities", manifest), cells.size(), cells.size());
        var distances = MilopyMatrix.read(GgdistData.file(opt, "distances", manifest), cells.size(), cells.size());
        for (double value : distances.values())
            if (value < 0) throw new IOException("Distances must be nonnegative");
        double prop = FollowupSupport.number(opt, "prop", 0.1);
        BigInteger seed = new BigInteger(opt.getOrDefault("seed", "42"));
        var result = MilopyGraph.refine(graph, distances, x, prop, seed, single);
        BitSet sampled = new BitSet(cells.size()), refined = new BitSet(cells.size());
        for (int i : result.sampled()) sampled.set(i);
        for (int i : result.centers()) refined.set(i);
        try (var output = VariantScoreAnalysis.output(dir, "cells.tsv", "cell", "nhood_ixs_random", "nhood_ixs_refined")) {
            for (int i = 0; i < cells.size(); i++) output.printRecord(cells.get(i), sampled.get(i) ? 1 : 0, refined.get(i) ? 1 : 0);
        }
        try (var output = VariantScoreAnalysis.output(dir, "neighborhoods.tsv", "index_cell", "kth_distance")) {
            for (int n = 0; n < result.centers().length; n++) output.printRecord(cells.get(result.centers()[n]), result.kthDistances()[n]);
        }
        try (var matrix = Files.newBufferedWriter(dir.resolve("membership.mtx"))) {
            matrix.write("%%MatrixMarket matrix coordinate integer general\n");
            matrix.write(cells.size() + " " + result.centers().length + " " + result.membership().length + "\n");
            for (int i = 0; i < cells.size(); i++)
                for (int j = result.offsets()[i]; j < result.offsets()[i + 1]; j++)
                    matrix.write((i + 1) + " " + (result.membership()[j] + 1) + " 1\n");
        }
        if (result.centers().length == 0) warnings.add("No neighbourhoods were selected. Check the sampling proportion and population before downstream testing.");
        manifest.put("cells", cells.size());
        manifest.put("dimensions", x[0].length);
        manifest.put("sampled_vertices", result.sampled().length);
        manifest.put("neighborhoods", result.centers().length);
        manifest.put("membership_entries", result.membership().length);
        manifest.put("prop", prop);
        manifest.put("seed", seed.toString());
        manifest.put("precision", single ? "float32" : "float64");
    }

    private static double[][] coordinates(Path path, List<String> cells, boolean single) throws IOException {
        var positions = new HashMap<String, Integer>();
        for (int i = 0; i < cells.size(); i++) positions.put(cells.get(i), i);
        double[][] result = new double[cells.size()][];
        try (var table = MilopyTable.open(path)) {
            if (!table.header.get(0).equals("cell") || table.header.size() < 2)
                throw new IOException("Embedding header requires cell followed by numeric coordinate columns");
            for (CSVRecord row; (row = table.next()) != null;) {
                String cell = row.get(0);
                Integer i = positions.get(cell);
                if (i == null || result[i] != null) throw new IOException("Unknown or duplicate embedding cell: " + cell);
                double[] values = new double[table.header.size() - 1];
                for (int d = 0; d < values.length; d++) {
                    double v = Double.parseDouble(row.get(d + 1));
                    values[d] = single ? (float) v : v;
                    if (!Double.isFinite(values[d])) throw new IOException("Nonfinite coordinate for " + cell);
                }
                result[i] = values;
            }
        }
        for (int i = 0; i < cells.size(); i++) if (result[i] == null)
            throw new IOException("Missing embedding for cell " + cells.get(i));
        return result;
    }
}
