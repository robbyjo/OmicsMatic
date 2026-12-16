/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Explicitly labeled samples and assay scales for reference-gene normalization. */
final class GeNormAssays {
    record Matrix(List<String> samples, List<String> genes, double[][] values) {}
    private GeNormAssays() {}

    static Matrix read(Path path, String scale) throws IOException {
        try (var r = FollowupSupport.textReader(path)) {
            String h = r.readLine();
            if (h == null) throw new IOException("Empty expression matrix");
            var header = h.split("\t", -1);
            if (header.length < 3 || !header[0].equals("sample_id")) throw new IOException("Expected sample_id and at least two named assays");
            List<String> genes = List.copyOf(Arrays.asList(header).subList(1,header.length));
            Set<String> ids = new HashSet<>();
            for (String gene : genes) add(ids,gene,"assay");
            ids.clear();
            var samples = new ArrayList<String>();
            var rows = new ArrayList<double[]>();
            String line;
            while ((line = r.readLine()) != null) {
                var f = line.split("\t",-1);
                if (f.length != header.length) throw new IOException("Incorrect expression row width at row " + (rows.size()+2));
                add(ids,f[0],"sample"); samples.add(f[0]);
                if ((long)samples.size()*genes.size() > 10_000_000L || samples.size() > 100_000)
                    throw new IOException("Expression matrix exceeds the supported entry or sample limit");
                var row = new double[genes.size()];
                for (int j=0;j<row.length;j++) {
                    double x = numeric(f[j+1]);
                    if (!Double.isFinite(x) || ("quantity".equals(scale) && x <= 0))
                        throw new IOException("Invalid " + scale + " for " + f[0] + ", " + genes.get(j));
                    row[j] = "quantity".equals(scale) ? Math.log(x)/Math.log(2) : x;
                }
                rows.add(row);
            }
            if (rows.size()<2) throw new IOException("At least two measured samples are required");
            return new Matrix(List.copyOf(samples),genes,rows.toArray(double[][]::new));
        }
    }

    static List<String> names(Path path) throws IOException {
        var ordered = new ArrayList<String>();
        Set<String> seen = new HashSet<>();
        try (var reader = FollowupSupport.textReader(path)) {
            String name;
            while ((name=reader.readLine())!=null) { add(seen,name,"listed identifier"); ordered.add(name); }
        }
        if (ordered.isEmpty()) throw new IOException("Empty identifier file " + path);
        return ordered;
    }

    static int[] lookup(List<String> selected,List<String> all) throws IOException {
        Map<String,Integer> positions = new LinkedHashMap<>();
        for (int j=0;j<all.size();j++) positions.put(all.get(j),j);
        int[] selectedPositions = new int[selected.size()];
        for (int j=0;j<selected.size();j++) {
            Integer index = positions.get(selected.get(j));
            if (index==null) throw new IOException("Unknown identifier " + selected.get(j));
            selectedPositions[j] = index;
        }
        return selectedPositions;
    }

    static Map<String,Double> cqToLog2(Matrix m, Path path, int[] calibrators) throws IOException {
        Map<String,Double> efficiencies = new LinkedHashMap<>();
        try (var reader = FollowupSupport.textReader(path)) {
            if (!"gene\tefficiency".equals(reader.readLine())) throw new IOException("Expected gene and efficiency columns");
            String line;
            while ((line=reader.readLine())!=null) {
                var f = line.split("\t",-1);
                if (f.length!=2 || f[0].isBlank()) throw new IOException("Incomplete efficiency row");
                double e = numeric(f[1]);
                if (!Double.isFinite(e) || e<=1 || efficiencies.putIfAbsent(f[0],e)!=null)
                    throw new IOException("Expected one finite amplification factor above 1 per assay");
            }
        }
        if (!efficiencies.keySet().equals(Set.copyOf(m.genes()))) throw new IOException("Efficiencies must cover exactly the expression assays");
        for (int g=0;g<m.genes().size();g++) {
            double base=0;
            for (int i:calibrators) base+=m.values()[i][g]/calibrators.length;
            double logE=Math.log(efficiencies.get(m.genes().get(g)))/Math.log(2);
            for (double[] row:m.values()) {
                row[g]=(base-row[g])*logE;
                if (!Double.isFinite(row[g])) throw new IOException("Cq conversion overflow for " + m.genes().get(g));
            }
        }
        return efficiencies;
    }

    static double[][] columns(Matrix m,int[] columns) {
        double[][] v = new double[m.samples().size()][columns.length];
        for (int i=0;i<v.length;i++) for (int j=0;j<columns.length;j++) v[i][j]=m.values()[i][columns[j]];
        return v;
    }

    private static double numeric(String token) throws IOException {
        // Double.parseDouble also accepts hex floats, suffixes, whitespace and NaN.
        for (int i=0;i<token.length();i++) {
            char c=token.charAt(i);
            if (!(c>='0' && c<='9') && c!='.' && c!='-' && c!='+' && c!='e' && c!='E')
                throw new IOException("Expected a finite decimal number, found " + token);
        }
        return Double.parseDouble(token);
    }

    private static void add(Set<String> seen,String value,String kind) throws IOException {
        if (value.isBlank() || value.indexOf('"')>=0 || value.indexOf('\t')>=0 || !seen.add(value))
            throw new IOException("Blank, duplicate or unsupported " + kind + " " + value);
    }
}
