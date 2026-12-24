/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.MultivariateLdsc;
import org.jlinalg.genetics.MultivariateLdsc.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native Genomic SEM covariance preparation from already munged GWAS summaries. */
final class MultivariateLdscCli {
    private MultivariateLdscCli() {}

    static final String HELP = """
        genomicsem-tools ldsc --traits TRAITS.tsv --ld DIR --out NEW [--wld DIR]
          [--chr 22] [--select ALL|ODD|EVEN|1,2,3] [--blocks 200] [--chisq-max X]
          [--stand true|false] [--intersection pairwise|common]
        Tab-separated header in order: trait, file, sample_prevalence, population_prevalence.
        Use NA for both fractions for a quantitative trait. Relative files resolve beside TRAITS.tsv.
        Supply munged SNP A1 A2 Z N tables and chromosome .l2.ldscore.gz and .l2.M_5_50 files.
        Default pairwise intersections align jackknife block numbers. Common uses identical SNPs.
        Review WARNINGS.md, trait-qc.tsv and blocks.tsv before using S.tsv and V.tsv.
        Missing prerequisites skip (3). Invalid inputs fail (2). Retry in a fresh output directory.
        See docs/literature/multivariate-ldsc.md for limits and required checks.

        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        Map<String,String> opt;
        try {
            opt = FollowupSupport.options(args, Set.of("traits","ld","wld","chr","select","blocks",
                    "chisq-max","stand","intersection","out"));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See genomicsem-tools ldsc --help.");
            return 2;
        }
        return execute("genomicsem-tools", "ldsc", opt, out, err, (dir, manifest, warnings) -> {
            boolean stand = FollowupSupport.bool(opt, "stand", false);
            boolean common = switch (opt.getOrDefault("intersection", "pairwise")) {
                case "pairwise" -> false;
                case "common" -> true;
                default -> throw new IOException("Use --intersection pairwise or common");
            };
            int requested = FollowupSupport.integer(opt, "blocks", 200, 2, 10000);
            var data = MultivariateLdscInputs.read(opt, manifest, warnings);
            var labels = data.traits().stream().map(Trait::name).toList();
            int blocks = MultivariateLdsc.blockCount(labels.size(), requested);
            if (blocks != requested) warnings.add("Genomic SEM overrides the requested block count above 18 traits. Using " + blocks + ".");
            if (blocks > 1000) warnings.add("More than 1000 blocks. Inspect dependence across blocks before inference.");
            if (blocks <= labels.size() * (labels.size() + 1) / 2)
                warnings.add("Too few blocks for full-rank V. Increase the block count with adequate SNPs before models requiring an inverse.");
            Fit fit = MultivariateLdsc.fit(data.ld(), data.weights(), data.m(), data.traits(), requested, common, stand);
            manifest.put("trait_order", labels);
            manifest.put("requested_blocks", requested);
            manifest.put("blocks", blocks);
            manifest.put("standardized", stand);
            manifest.put("intersection", common ? "common" : "pairwise");
            manifest.put("common_snps", fit.commonSnps());
            if (data.counts().stream().anyMatch(c -> c.retained() != fit.commonSnps()))
                warnings.add(common
                        ? "Common intersection selected. All regressions use the same " + fit.commonSnps() + " post-QC SNPs. This changes the per-trait sample of variants."
                        : "Marker sets differ. Jackknife blocks align by ordinal across pairs. Inspect boundaries in blocks.tsv. Use --intersection common for identical SNPs.");
            for (int i = 0; i < labels.size(); i++) {
                if (fit.s()[i][i] <= 0) warnings.add("Nonpositive heritability for " + labels.get(i)
                        + ". Retained without adjustment. Do not interpret genetic correlations.");
            }
            if (stand) warnings.add("Standardized sampling covariance uses fixed fitted scale factors. It does not account for uncertainty in the denominators.");
            warnings.add("Verify ancestry, genome build, allele orientation and block alignment. Check S and V for singularity or indefiniteness before model fitting. No smoothing was applied.");
            products(dir, data, labels, fit);
            for (var pin : data.pins()) pin.check();
        });
    }

    private static void products(Path dir, MultivariateLdscInputs.Data data, List<String> labels, Fit fit)
            throws IOException {
        var pairs = GenomicsemData.pairs(labels);
        matrix(dir, "S", labels, fit.s());
        matrix(dir, "I", labels, fit.intercept());
        matrix(dir, "V", pairs, fit.v());
        if (fit.standardizedS() != null) {
            matrix(dir, "S_Stand", labels, fit.standardizedS());
            matrix(dir, "V_Stand", pairs, fit.standardizedV());
        }
        try (var qc = output(dir, "trait-qc.tsv", "trait","rows","missing","unmatched","chisq_max",
                "above_threshold","retained","palindromic","liability_factor")) {
            for (var c : data.counts())
                qc.printRecord(c.name(), c.rows(), c.missing(), c.unmatched(), c.cutoff(), c.outliers(),
                        c.retained(), c.palindromes(), c.conversion());
        }
        try (var table = output(dir, "pairs.tsv", "id","snps","flips","N","M","mean_product","intercept","intercept_se",
                     "observed","estimate","se","standardized","standardized_se");
             var blocks = output(dir, "blocks.tsv", "id","block","snps","first_snp","last_snp","delete_observed","delete_intercept")) {
            for (int k = 0; k < pairs.size(); k++) {
                var p = fit.pairs().get(k);
                boolean stand = fit.standardizedS() != null;
                table.printRecord(pairs.get(k), p.count(), p.flips(), p.meanN(), data.m(), p.meanProduct(), p.intercept(),
                        p.interceptSe(), p.observed(), fit.s()[p.i()][p.j()], Math.sqrt(fit.v()[k][k]),
                        stand ? fit.standardizedS()[p.i()][p.j()] : "NA", stand ? Math.sqrt(fit.standardizedV()[k][k]) : "NA");
                int r = 0;
                for (var b : p.blocks()) blocks.printRecord(pairs.get(k), ++r, b.count(), data.markers().get(b.first()).id(),
                        data.markers().get(b.last()).id(), b.delete(), b.deleteIntercept());
            }
        }
    }

    private static void matrix(Path dir, String name, List<String> labels, double[][] values) throws IOException {
        var header = new ArrayList<>(labels);
        header.add(0, "id");
        try (var w = output(dir, name + ".tsv", header.toArray(String[]::new))) {
            Object[] row = new Object[header.size()];
            for (int i = 0; i < labels.size(); i++) {
                row[0] = labels.get(i);
                for (int j = 0; j < labels.size(); j++) row[j+1] = values[i][j];
                w.printRecord(row);
            }
        }
    }
}
