/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** GCTA sparse triangle and headerless phenotype/covariate tables, aligned by literal IID. */
final class SparseRemlData {
    private SparseRemlData() {}

    record Panel(double[] y, double[][] x, int[][] families, List<Edge> edges, int largest) {}
    record Edge(int i, int j, double g) {}
    private record Table(Map<String,double[]> rows, int columns) {}

    private static final class Lines implements AutoCloseable {
        final BufferedReader reader;
        final Path file;
        int line;

        Lines(Path file) throws IOException {
            this.file = file;
            reader = FollowupSupport.textReader(file);
        }

        String[] next(int expected) throws IOException {
            String s;
            while ((s = reader.readLine()) != null) {
                line++;
                if (s.isBlank()) continue;
                String[] fields = s.strip().split("\\s+");
                if (fields.length < 2 || expected != 0 && fields.length != expected)
                    throw error("Check column count and remove headers");
                return fields;
            }
            return null;
        }

        IOException error(String message) {
            return new IOException(message + " at " + file.getFileName() + " line " + line);
        }

        @Override public void close() throws IOException { reader.close(); }
    }

    private static Table table(Path file, int width, Map<String,String> ids,
                               List<String> warnings) throws IOException {
        Map<String,double[]> result = new HashMap<>();
        int extra = 0, differentFamily = 0, missing = 0;
        try (var lines = new Lines(file)) {
            String[] f;
            while ((f = lines.next(width)) != null) {
                if (width == 0) width = f.length;
                if (width < 3) throw lines.error("Expected FID IID and numeric data");
                if (result.containsKey(f[1])) throw lines.error("Duplicate IID");
                if (!ids.containsKey(f[1])) extra++;
                else if (!ids.get(f[1]).equals(f[0])) differentFamily++;
                double[] row = new double[width - 2];
                boolean complete = true;
                for (int i = 2; i < width; i++) {
                    if ("NA".equals(f[i])) complete = false;
                    else row[i-2] = number(f[i], "observation");
                }
                if (!complete) missing++;
                result.put(f[1], complete ? row : null);
            }
        }
        if (result.isEmpty()) throw new IOException("No observations in " + file.getFileName());
        if (extra + differentFamily + missing > 0)
            warnings.add(file.getFileName() + " has " + extra + " IDs outside the GRM, " + differentFamily
                    + " FID discrepancies and " + missing + " rows containing NA. Check matching by IID alone.");
        return new Table(result,width - 2);
    }

    private static int index(String s, int limit, Lines lines) throws IOException {
        try {
            // R's write.table can emit integral indices such as 1e+05.
            int i = new java.math.BigDecimal(s).intValueExact();
            if (i >= 0 && i < limit) return i;
        } catch (NumberFormatException | ArithmeticException ignored) {}
        throw lines.error("Expected zero-based GRM index");
    }

    static Panel read(Map<String,String> options, Map<String,Object> manifest,
                      List<String> warnings, boolean inclusive) throws IOException {
        String prefix = required(options,"grm");
        Pin samples = Pin.read(Path.of(prefix + ".grm.id"));
        Pin triangle = Pin.read(Path.of(prefix + ".grm.sp"));
        Pin traits = input(options,"pheno");
        Pin covars = options.containsKey("covar") ? input(options,"covar") : null;
        List<String> ids = new ArrayList<>();
        Map<String,String> idMap = new HashMap<>();
        try (var lines = new Lines(samples.path())) {
            String[] f;
            while ((f = lines.next(2)) != null) {
                if (f[1].equals("NA") || idMap.putIfAbsent(f[1],f[0]) != null)
                    throw lines.error("Missing or duplicate GRM IID");
                ids.add(f[1]);
            }
        }
        var phen = table(traits.path(),3,idMap,warnings);
        var cov = covars == null ? null : table(covars.path(),0,idMap,warnings);
        int p = cov == null ? 1 : cov.columns + 1;
        int[] keep = new int[ids.size()];
        Arrays.fill(keep,-1);
        int n = 0;
        for (int i = 0; i < ids.size(); i++) {
            String iid = ids.get(i);
            if (phen.rows.get(iid) != null && (cov == null || cov.rows.get(iid) != null)) keep[i] = n++;
        }
        if (n <= p + 1) throw new IOException("Too few complete matching IIDs for these covariates");
        if (n < ids.size()) warnings.add((ids.size()-n) + " GRM participants excluded. Check IID sets and missing values.");
        double[] y = new double[n];
        double[][] x = new double[n][p];
        double low = Double.POSITIVE_INFINITY, high = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < ids.size(); i++) {
            int j = keep[i];
            if (j < 0) continue;
            String iid = ids.get(i);
            y[j] = phen.rows.get(iid)[0];
            low = Math.min(low,y[j]);
            high = Math.max(high,y[j]);
            x[j][0] = 1;
            if (cov != null) System.arraycopy(cov.rows.get(iid),0,x[j],1,p-1);
        }
        boolean quantitative = false;
        for (double value : y) if (value != low && value != high) quantitative = true;
        if (!quantitative) throw new IOException("Use a nonconstant quantitative trait with more than two values");

        var sets = new Families(n);
        boolean[] diagonal = new boolean[ids.size()];
        Set<Long> pairs = new HashSet<>();
        List<Edge> edges = new ArrayList<>();
        int cutoff = 0, boundary = 0, dropped = 0;
        try (var lines = new Lines(triangle.path())) {
            String[] f;
            while ((f = lines.next(3)) != null) {
                int a = index(f[0],ids.size(),lines), b = index(f[1],ids.size(),lines);
                double g = number(f[2],"relationship");
                if (a == b) {
                    if (diagonal[a] || g <= 0) throw lines.error("Expected one positive diagonal entry per IID");
                    diagonal[a] = true;
                } else {
                    long key = ((long)Math.min(a,b) << 32) | Math.max(a,b);
                    if (!pairs.add(key)) throw lines.error("Repeated GRM pair. Supply one triangle only");
                    if (g == 0.05) boundary++;
                    if (g >= 2 || g < 0.05 || !inclusive && g == 0.05) {
                        cutoff++;
                        continue;
                    }
                }
                int i = keep[a], j = keep[b];
                if (i < 0 || j < 0) {
                    if (a != b) dropped++;
                    continue;
                }
                edges.add(new Edge(i,j,g));
                if (i != j) sets.join(i,j);
            }
        }
        for (boolean present : diagonal)
            if (!present) throw new IOException("Include one positive diagonal per GRM IID");
        if (edges.size() == n) throw new IOException("No relative pair remains. Check GRM thresholds and complete IIDs");
        int[][] families = sets.partition();
        int largest = Arrays.stream(families).mapToInt(a -> a.length).max().orElseThrow();
        if (boundary > 0) warnings.add(boundary + " input pairs at exactly 0.05 were "
                + (inclusive ? "eligible per source" : "excluded per paper") + ". Review --threshold.");
        if (dropped > 0) warnings.add(dropped + " eligible pairs lost to missing participants. Check cohort inputs.");
        manifest.put("grm_id_sha256",samples.sha256());
        manifest.put("grm_sp_sha256",triangle.sha256());
        manifest.put("pheno_sha256",traits.sha256());
        if (covars != null) manifest.put("covar_sha256",covars.sha256());
        manifest.put("pair_counts",Map.of("input",pairs.size(),"outside_threshold",cutoff,
                "at_0.05",boundary,"missing_participants",dropped,"used",edges.size()-n));
        manifest.put("participants",Map.of("input",ids.size(),"complete",n,"connected_components",families.length,
                "largest_component",largest));
        samples.check();
        triangle.check();
        traits.check();
        if (covars != null) covars.check();
        return new Panel(y,x,families,edges,largest);
    }

    private static final class Families {
        final int[] parent;
        Families(int n) {
            parent = new int[n];
            Arrays.fill(parent,-1);
        }
        int root(int a) {
            if (parent[a] >= 0) parent[a] = root(parent[a]);
            return parent[a] < 0 ? a : parent[a];
        }
        void join(int i, int j) {
            int a = root(i), b = root(j);
            if (a == b) return;
            if (parent[a] > parent[b]) { int t = a; a = b; b = t; }
            parent[a] += parent[b];
            parent[b] = a;
        }
        int[][] partition() {
            int[] idx = new int[parent.length];
            int count = 0;
            for (int i = 0; i < parent.length; i++) if (parent[i] < 0) idx[i] = count++;
            int[][] groups = new int[count][];
            for (int i = 0; i < parent.length; i++) if (parent[i] < 0) groups[idx[i]] = new int[-parent[i]];
            int[] next = new int[count];
            for (int i = 0; i < parent.length; i++) {
                int group = idx[root(i)];
                groups[group][next[group]++] = i;
            }
            return groups;
        }
    }
}
