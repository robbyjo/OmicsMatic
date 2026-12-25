/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Deseq2DispersionTrend;
import org.jlinalg.sequence.Deseq2DispersionTrend.Type;

final class Deseq2NativeTrend {
    private Deseq2NativeTrend() {}
    private static final String LOCAL = "Local smoothing requires the original package. Use --engine original "
            + "--rscript PATH with R 4.6.1 and DESeq2 1.52.0, or supply a matching --trend instead of fitting.";

    static void run(Map<String,String> opts, Path dir, Deseq2NormalizationCli.Counts data, double[] sf,
                    int[] groups, Map<String,Object> meta, List<String> warnings) throws IOException {
        if (!Collections.disjoint(opts.keySet(),Set.of("rscript","libraries","timeout")))
            throw new IOException("Remove --rscript, --libraries and --timeout for --engine native");
        String name = opts.get("fit");
        meta.put("requested_fit",name);
        Type type = switch (name) {
            case "parametric" -> Type.PARAMETRIC;
            case "mean" -> Type.MEAN;
            case "local" -> throw new VariantScoreAnalysis.Unavailable(LOCAL);
            default -> throw new IOException("Use --fit parametric or mean with --engine native");
        };
        int nsub = 0;
        if (opts.containsKey("nsub")) {
            try { nsub = Integer.parseInt(opts.get("nsub")); }
            catch (NumberFormatException e) { throw new IOException("Use a positive integer for --nsub"); }
            if (nsub <= 0) throw new IOException("Use a positive integer for --nsub");
        }
        meta.put("design",groups == null ? "~1" : "~group");
        meta.put("fit_method",nsub == 0 ? "full" : "vst subset");
        Deseq2DispersionTrend.Fit fit;
        try {
            fit = Deseq2DispersionTrend.fit(data.values(),sf,groups,type,nsub);
        } catch (Deseq2DispersionTrend.LocalFitRequired e) {
            throw new VariantScoreAnalysis.Unavailable(e.getMessage()+". "+LOCAL);
        }
        meta.put("fit_rows",fit.genes().size());
        int grids = 0, zeros = 0;
        try (var order = Files.newBufferedWriter(dir.resolve("fit-rows.tsv"));
             var genes = Files.newBufferedWriter(dir.resolve("gene-dispersions.tsv"))) {
            order.write("gene\n");
            genes.write("gene\tbaseMean\tdispGeneEst\tdispGeneIter\n");
            for (var g : fit.genes()) {
                String id = data.genes().get(g.row());
                order.write(id+"\n");
                genes.write(id+"\t"+g.baseMean()+"\t");
                if (g.iterations() == 0) {
                    genes.write("NA\tNA\n");
                    zeros++;
                } else {
                    genes.write(g.dispersion()+"\t"+g.iterations()+"\n");
                    if (g.grid()) grids++;
                }
            }
        }
        meta.put("all_zero_fit_rows",zeros);
        meta.put("grid_refits",grids);
        String trend = type == Type.MEAN ? "mean\tmean\t"+fit.intercept()
                : "parametric\tasymptDisp\t"+fit.intercept()+"\nparametric\textraPois\t"+fit.slope();
        Files.writeString(dir.resolve("trend.tsv"),"fit\tparameter\tvalue\n"+trend+"\n");
        warnings.add("Gene-wise dispersions describe the trend fit before shrinkage. Use a separate model for differential testing.");
    }
}
