/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class TissueTables {
    private TissueTables() {}
    static Map<String,Integer> index(List<String> names) {
        var result = new HashMap<String,Integer>();
        for (int i=0; i<names.size(); i++) result.put(names.get(i), i);
        return result;
    }

    static SpageMatrix read(Path path) throws IOException {return SpageMatrix.read(path, SpageMatrix.header(path));}

    static double[][] align(Path path, List<String> cells, List<String> genes) throws IOException {
        var available = new HashSet<>(SpageMatrix.header(path));
        for (String g : genes) if (!available.contains(g)) throw new IOException("Missing column " + g + " in " + path.getFileName());
        var input = SpageMatrix.read(path, genes);
        var rows = index(input.cells());
        if (rows.size()!=cells.size() || !rows.keySet().containsAll(cells))
            throw new IOException("Cell identities differ in " + path.getFileName() + ". Align both matrices to the same spatial cells");
        double[][] result = new double[cells.size()][];
        for (int i=0; i<cells.size(); i++) result[i] = input.values()[rows.get(cells.get(i))];
        return result;
    }

    static String value(double v) {
        if (Double.isNaN(v)) return "NA";
        return Double.toString(v);
    }

    static void write(Path root, String name, List<String> cells, List<String> genes, double[][] data) throws IOException {
        var header = new ArrayList<>(List.of("cell_id")); header.addAll(genes);
        try (var out = VariantScoreAnalysis.output(root, name, header.toArray(String[]::new))) {
            Object[] fields = new Object[header.size()];
            for (int r=0; r<cells.size(); r++) {
                fields[0] = cells.get(r);
                for (int g=0; g<genes.size(); g++) fields[g+1] = value(data[r][g]);
                out.printRecord(fields);
            }
        }
    }

    static double quantile(double[] sorted, double p) {
        if (sorted.length==0 || !(p>=0 && p<=1)) return Double.NaN;
        double at=p*(sorted.length-1);
        int lo=(int)Math.floor(at), hi=(int)Math.ceil(at);
        return sorted[lo]+(at-lo)*(sorted[hi]-sorted[lo]);
    }
}
