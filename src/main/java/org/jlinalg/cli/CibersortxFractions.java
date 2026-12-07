/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import org.jlinalg.singlecell.RelativeFractionSvr;

/** Estimate relative fractions from a supplied signature on the linear expression scale. */
final class CibersortxFractions {
    private CibersortxFractions() { }

    static final String HELP = """
        cibersortx fractions --signature TSV --mixture TSV [--mode none --permutations 0 --quantile-normalization true|false] --out NEW
          Use a gene-by-cell-type signature and gene-by-sample mixture on a nonnegative linear scale.
          Fits relative fractions without batch correction. Quantile normalization defaults to false.
          The reported P-value of 9999 denotes zero permutations. Use fractions-original for permutation tests.
        """;

    static Set<String> inputs() { return Set.of("signature","mixture"); }
    static Set<String> options() { return Set.of("signature","mixture","quantile-normalization","mode","permutations"); }

    private record Matrix(List<String> columns, Map<String,double[]> rows, int inputGenes) { }

    private static Matrix read(Path file, Set<String> retained) throws IOException {
        Map<String,double[]> rows = new TreeMap<>();
        Set<String> seen = new HashSet<>();
        try (var table = new OmniPathTable(file)) {
            List<String> header = table.header();
            if (header.size() < 2) throw new IOException("Supply a gene identifier column followed by numeric profiles in " + file);
            String[] row;
            while ((row = table.next()) != null) {
                String gene = row[0];
                if (gene.isBlank() || !seen.add(gene))
                    throw new IOException("Blank or repeated gene identifier '" + gene + "' in " + file);
                boolean keep = retained == null || retained.contains(gene);
                double[] expression = keep ? new double[row.length - 1] : null;
                for (int j = 1; j < row.length; j++) {
                    double value;
                    try { value = Double.parseDouble(row[j]); }
                    catch (NumberFormatException e) { throw new IOException("Invalid expression for " + gene + " in " + header.get(j), e); }
                    if (!Double.isFinite(value) || value < 0)
                        throw new IOException("Supply finite, nonnegative linear expression for " + gene + " in " + header.get(j));
                    if (keep) expression[j - 1] = value;
                }
                if (keep) rows.put(gene,expression);
            }
            return new Matrix(List.copyOf(header.subList(1,header.size())),rows,seen.size());
        }
    }

    /** preprocessCore assigns a tie the target at its mean rank, interpolating half ranks. */
    static void normalizeQuantiles(double[][] rows) {
        int n = rows.length;
        double[] target = new double[n];
        double[] values = new double[n];
        for (int j = 0; j < rows[0].length; j++) {
            for (int i = 0; i < n; i++) values[i] = rows[i][j];
            Arrays.sort(values);
            for (int i = 0; i < n; i++) target[i] += values[i] / rows[0].length;
        }
        Integer[] order = new Integer[n];
        Arrays.setAll(order,i -> i);
        for (int j = 0; j < rows[0].length; j++) {
            final int column = j;
            for (int i = 0; i < n; i++) values[i] = rows[i][column];
            Arrays.sort(order,Comparator.comparingDouble(i -> values[i]));
            int start = 0;
            while (start < n) {
                int end = start + 1;
                while (end < n && values[order[end]] == values[order[start]]) end++;
                double mid = start + (end - start - 1) * 0.5;
                int lo = (int) mid, hi = (int) Math.ceil(mid);
                double value = target[lo] + (target[hi] - target[lo]) * (mid - lo);
                for (int i = start; i < end; i++) rows[order[i]][column] = value;
                start = end;
            }
        }
    }

    static Map<String,Object> run(Map<String,String> opts, Path products) throws IOException {
        if (!opts.getOrDefault("mode","none").equals("none") || FollowupSupport.integer(opts,"permutations",0,0,Integer.MAX_VALUE) != 0)
            throw new IOException("Use fractions-original for B-mode batch correction or permutation P-values. Native fractions supports --mode none --permutations 0");
        boolean qn = FollowupSupport.bool(opts,"quantile-normalization",false);
        Matrix signature = read(Path.of(FollowupSupport.required(opts,"signature")),null);
        if (signature.columns.size() < 2) throw new IOException("The signature must have at least two cell types");
        List<String> header = new ArrayList<>(List.of("Mixture"));
        header.addAll(signature.columns);
        header.addAll(List.of("P-value","Correlation","RMSE"));
        if (Set.copyOf(header).size() != header.size())
            throw new IOException("Rename a cell type that collides with a result field (Mixture, P-value, Correlation or RMSE)");
        Matrix mixture = read(Path.of(FollowupSupport.required(opts,"mixture")),qn ? null : signature.rows.keySet());
        List<String> genes = signature.rows.keySet().stream().filter(mixture.rows::containsKey).toList();
        if (genes.size() < 2) throw new IOException("Fewer than two shared genes. Match exact gene identifiers in the signature and mixture");
        if (qn) normalizeQuantiles(mixture.rows.values().toArray(double[][]::new));
        double[][] x = new double[genes.size()][], y = new double[genes.size()][];
        for (int i = 0; i < genes.size(); i++) {
            x[i] = signature.rows.get(genes.get(i));
            y[i] = mixture.rows.get(genes.get(i));
        }
        var solver = new RelativeFractionSvr(x);
        List<String[]> results = new ArrayList<>();
        List<String[]> fits = new ArrayList<>();
        List<String> warnings = new ArrayList<>();
        for (int j = 0; j < mixture.columns.size(); j++) {
            double[] sample = new double[y.length];
            for (int i = 0; i < y.length; i++) sample[i] = y[i][j];
            String name = mixture.columns.get(j);
            RelativeFractionSvr.Fit fit;
            try { fit = solver.estimate(sample); }
            catch (IllegalArgumentException e) { throw new IOException("Mixture " + name + ": " + e.getMessage(),e); }
            String[] row = new String[header.size()];
            row[0] = name;
            double[] weights = fit.fractions();
            for (int k = 0; k < weights.length; k++) row[k + 1] = Double.toString(weights[k]);
            row[row.length - 3] = "9999";
            row[row.length - 2] = Double.isFinite(fit.correlation()) ? Double.toString(fit.correlation()) : "NA";
            if (!Double.isFinite(fit.correlation()))
                warnings.add("Mixture " + name + " has constant reconstructed expression, so its correlation is undefined.");
            row[row.length - 1] = Double.toString(fit.rmse());
            results.add(row);
            fits.add(new String[]{name,Double.toString(fit.nu()),Long.toString(Arrays.stream(weights).filter(w -> w>0).count())});
        }
        FollowupSupport.table(products.resolve("fractions.tsv"),header,results);
        FollowupSupport.table(products.resolve("fits.tsv"),List.of("Mixture","nu","nonzero_cell_types"),fits);
        warnings.add("Zero permutations were requested. P-value 9999 is the CIBERSORTx untested sentinel. Use a permutation-tested original run before filtering by deconvolution significance.");
        if (genes.size() < signature.inputGenes)
            warnings.add((signature.inputGenes - genes.size()) + " signature genes were absent from the mixture. Fractions use the exact gene intersection.");
        Map<String,Object> report = new LinkedHashMap<>();
        report.put("signature_genes",signature.inputGenes);
        report.put("mixture_genes",mixture.inputGenes);
        report.put("shared_genes",genes.size());
        report.put("cell_types",signature.columns.size());
        report.put("mixtures",mixture.columns.size());
        report.put("quantile_normalization",qn);
        report.put("batch_correction","none");
        report.put("permutations",0);
        report.put("warnings",warnings);
        return report;
    }
}
