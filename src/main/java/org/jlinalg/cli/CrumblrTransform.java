/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Centered log ratios and type-specific capped precision from observed cell counts. */
final class CrumblrTransform {
    private CrumblrTransform() { }

    static int write(Path input, Path destination, double prior, double probability, double cap,
                     double tau, boolean historical, boolean twoClass) throws IOException {
        DelimitedData table = DelimitedData.read(input);
        var labels = table.header();
        int types = labels.size() - 1, samples = table.rows().size();
        if (!labels.get(0).equals("sample") || types < 2 || samples < 2)
            throw new IOException("Counts require sample in the first column, at least two populations and at least two samples.");
        if (!(tau > 0 && Double.isFinite(tau) && prior > 0 && Double.isFinite(prior) && probability >= 0 && probability <= 1 && cap > 0 && Double.isFinite(cap)))
            throw new IOException("Use a positive finite pseudocount and cap and a quantile between zero and one.");
        String[] header = new String[samples + 1];
        header[0] = "population";
        var ids = new HashSet<String>();
        double[][] ratios = new double[types][samples], weights = new double[types][samples];
        int empty = 0;
        for (int j = 0; j < samples; j++) {
            String[] row = table.rows().get(j);
            header[j+1] = row[0];
            if (row[0].isBlank() || !ids.add(row[0]) || row[0].equals("population"))
                throw new IOException("Require unique nonempty sample names, distinct from the output header population.");
            double[] counts = new double[types];
            double total = 0;
            for (int k = 0; k < types; k++) {
                double v = FollowupSupport.finite(row[k+1],labels.get(k+1));
                if (v < 0 || v != Math.rint(v) || v > 9_007_199_254_740_991d - total)
                    throw new IOException("Require exact nonnegative integer counts and representable sample totals for " + row[0]);
                counts[k] = v;
                total += v;
            }
            if (total == 0) empty++;
            double sumLog = 0, sumInverse = 0;
            for (double x : counts) {
                sumLog += Math.log(x + prior);
                sumInverse += 1.0 / (x + prior);
            }
            for (int k = 0; k < types; k++) {
                double x = counts[k] + prior;
                double var;
                if (twoClass) {
                    double other = (total-counts[k]) + prior;
                    ratios[k][j] = (Math.log(x) - Math.log(other)) / 2;
                    var = (1/x + 1/other) / 4;
                } else {
                    ratios[k][j] = Math.log(x) - sumLog/types;
                    var = (1 - 2.0/types)/x + sumInverse/((double)types*types);
                }
                weights[k][j] = 1/(tau*var);
                if (!Double.isFinite(ratios[k][j]) || !Double.isFinite(weights[k][j]) || weights[k][j] <= 0)
                    throw new IOException("Pseudocount produced unrepresentable CLR or precision for " + row[0]);
            }
        }

        try (var clr = Files.newBufferedWriter(destination.resolve("clr.tsv"));
             var w = Files.newBufferedWriter(destination.resolve("weights.tsv"));
             var vst = Files.newBufferedWriter(destination.resolve(historical ? "studentized.tsv" : "standardized.tsv"))) {
            FollowupSupport.row(clr,header);
            FollowupSupport.row(w,header);
            FollowupSupport.row(vst,header);
            for (int k = 0; k < types; k++) {
                if (!historical) {
                    double[] ordered = weights[k].clone();
                    Arrays.sort(ordered);
                    double at = probability*(samples-1);
                    int lo = (int)at, hi = Math.min(lo+1,samples-1);
                    double threshold = ordered[lo] + (at-lo)*(ordered[hi]-ordered[lo]);
                    for (int j = 0; j < samples; j++) weights[k][j] = Math.min(cap,weights[k][j]/threshold);
                }
                double scale = historical ? Arrays.stream(weights[k]).map(Math::sqrt).average().orElseThrow()
                        : Math.sqrt(Arrays.stream(weights[k]).sum());
                if (!Double.isFinite(scale) || scale <= 0) throw new IOException("Unrepresentable stabilization scale.");
                String[] a = new String[samples+1], b = new String[samples+1], c = new String[samples+1];
                a[0] = b[0] = c[0] = labels.get(k+1);
                for (int j = 0; j < samples; j++) {
                    a[j+1] = Double.toString(ratios[k][j]);
                    b[j+1] = Double.toString(weights[k][j]);
                    c[j+1] = Double.toString(ratios[k][j]*Math.sqrt(weights[k][j])/scale);
                }
                FollowupSupport.row(clr,a);
                FollowupSupport.row(w,b);
                FollowupSupport.row(vst,c);
            }
        }
        return empty;
    }
}
