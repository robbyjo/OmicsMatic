/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.xwas.StratifiedLdsc;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Matched SNP controls for joint stratified LDSC using a shared block partition. */
final class LdscMatched {
    private LdscMatched() {}

    static final String HELP = """
        ldsc-tools matched --reference TSV --statistics TSV --ld TSV --targets NAME[,NAME...]
          --maf-cuts LIST --distance-cuts LIST --seed LONG --blocks N --intercept free|NUMBER
          --controls simultaneous|one-at-time [--repeats 100] --out NEW_DIR
        Match SNPs by MAF and absolute TSS distance. Declare comma-separated bin boundaries,
        or 'none' for one bin. Controls are sampled without replacement per target set per draw.
        Reference: SNP CHR BP MAF TSS_DISTANCE COUNTED POOL followed by binary annotation columns.
        Statistics: SNP N CHISQ WEIGHT_LD in reference order. LD: SNP PARTNER R2_ADJ ordered
        by regression SNP then reference partner, including each diagonal. Missing pairs mean zero.
        Results use overlap-adjusted per-SNP heritability and a paired block jackknife delta SE.
        Check WARNINGS.md. SKIP3: restore missing inputs. FAIL2: correct data or settings and
        retry in a new directory. See docs/literature/ldsc-matched.md for assumptions and limits.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println(HELP);
            return 0;
        }
        Map<String,String> o;
        try {
            o = options(args, Set.of("reference","statistics","ld","targets","maf-cuts",
                    "distance-cuts","seed","blocks","intercept","controls","repeats","out"));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ldsc-tools matched --help.");
            return 2;
        }
        return execute("ldsc-tools", "matched", o, out, err, (dir, manifest, warnings) -> {
            var ref = AnalysisFileSupport.input(o,"reference");
            var stats = AnalysisFileSupport.input(o,"statistics");
            var ld = AnalysisFileSupport.input(o,"ld");
            List<String> targets = List.of(required(o,"targets").split(",",-1));
            int blocks = Integer.parseInt(required(o,"blocks"));
            int repeats = integer(o,"repeats",100,2,10000);
            if (blocks < 2 || blocks > 10000 || (long)targets.size() * blocks * (repeats + 1) > 50_000_000)
                throw new IOException("Check block count and requested delete table size (maximum 50 million rows)");
            String setting = required(o,"intercept");
            Double intercept = setting.equals("free") ? null : Double.valueOf(setting);
            String mode = required(o,"controls");
            if (!Set.of("simultaneous","one-at-time").contains(mode))
                throw new IOException("Select --controls simultaneous or one-at-time");
            long seed = Long.parseLong(required(o,"seed"));
            double[] maf = Arrays.stream(cuts(o,"maf-cuts")).mapToDouble(Double::parseDouble).toArray();
            long[] distances = Arrays.stream(cuts(o,"distance-cuts")).mapToLong(Long::parseLong).toArray();
            var panel = new LdscMatchedInputs(ref.path(),stats.path(),ld.path(),targets);
            manifest.put("reference_snps", panel.ids.size());
            manifest.put("counted_snps", panel.counted.cardinality());
            manifest.put("regression_snps", panel.n.length);
            manifest.put("ld_rows", panel.edges);
            manifest.put("joint_annotations", panel.columns);
            manifest.put("repeats", repeats);
            manifest.put("models", 1 + repeats * (mode.equals("simultaneous") ? 1 : targets.size()));
            manifest.put("input_sha256", Map.of("reference",ref.sha256(),"statistics",stats.sha256(),"ld",ld.sha256()));
            warnings.add("MATCHING. Check the selected pool, MAF and TSS bins, reference universe, LD windows "
                    + "and control replacement mode. Unlisted pairs count as zero. Review matches.tsv.");
            warnings.add("INFERENCE. Delta intervals use paired delete blocks conditional on the sampled controls. "
                    + "Review denominator stability and Monte Carlo error before interpreting a fold.");
            int[][][] draws = sample(panel, maf, distances, repeats, seed, dir);
            analyze(panel, draws, blocks, intercept, mode.equals("simultaneous"), dir, warnings);
            for (var file : List.of(ref, stats, ld)) {
                file.check();
                if (!hash(file.path()).equals(file.sha256())) throw new IOException("Changed input " + file.path());
            }
        });
    }

    private static String[] cuts(Map<String,String> o, String key) {
        String text = required(o, key);
        return text.equals("none") ? new String[0] : text.split(",",-1);
    }

    private static int[][][] sample(LdscMatchedInputs p, double[] maf, long[] distance, int repeats,
                                    long seed, Path dir) throws IOException {
        int[][][] draws = new int[p.target.length][][];
        long cells = 0;
        try (var matches = output(dir,"matches.tsv","annotation","repeat","target","control","maf_bin",
                "distance_bin","target_maf","control_maf","target_distance","control_distance")) {
            for (int t = 0; t < p.target.length; t++) {
                int j = p.target[t];
                int[] positions = p.annotations[j].stream().toArray();
                cells += (long)positions.length * repeats;
                if (cells > 50_000_000) throw new IOException("Requested matches exceed 50 million rows");
                boolean[] target = new boolean[p.ids.size()];
                for (int i : positions) target[i] = true;
                try {
                    draws[t] = LdscMatchedSampler.draw(p.maf, p.distance, target, p.pool, maf,
                            distance, repeats, seed + 0x9e3779b97f4a7c15L * t);
                } catch (IOException e) {
                    throw new IOException("Matching " + p.columns.get(j) + " failed. " + e.getMessage(), e);
                }
                for (int r = 0; r < repeats; r++) {
                    for (int u = 0; u < positions.length; u++) {
                        int i = positions[u], k = draws[t][r][u];
                        matches.printRecord(p.columns.get(j), r+1, p.ids.get(i), p.ids.get(k),
                                LdscMatchedSampler.bin(maf, p.maf[i]), LdscMatchedSampler.bin(distance, p.distance[i]),
                                p.maf[i], p.maf[k], p.distance[i], p.distance[k]);
                    }
                }
            }
        }
        return draws;
    }

    private static void analyze(LdscMatchedInputs p, int[][][] draws, int blocks, Double intercept,
                                boolean joint, Path dir, List<String> warnings) throws IOException {
        int n = p.target.length, repeats = draws[0].length;
        double[][] full = new double[n][repeats + 1];
        double[][][] deletes = new double[n][repeats + 1][blocks];
        BitSet[] original = p.annotations.clone();
        for (int j : p.target) p.score(j, original[j]);
        var issues = new LinkedHashMap<String,Integer>();
        try (var fits = output(dir,"fits.tsv","annotation","repeat","count","per_snp","category_h2",
                     "total_h2","snp_fraction","h2_fraction","enrichment","tau","intercept");
             var drop = output(dir,"deletes.tsv","annotation","repeat","block","start_row","end_row","per_snp");
             var results = output(dir,"results.tsv","annotation","observed_per_snp","control_mean","fold",
                     "delta_se","lower95","upper95","observed_se","control_se","covariance","control_mc_se",
                     "weak_denominator","repeats","blocks")) {
            fit(p, blocks, intercept, 0, 0, n, full, deletes, fits, drop, issues);
            int step = joint ? n : 1;
            for (int start = 0; start < n; start += step) {
                for (int r = 1; r <= repeats; r++) {
                    for (int t = start; t < start + step; t++) {
                        var selected = new BitSet(p.ids.size());
                        for (int i : draws[t][r-1]) selected.set(i);
                        p.score(p.target[t], selected);
                    }
                    fit(p, blocks, intercept, r, start, start + step, full, deletes, fits, drop, issues);
                }
                for (int t = start; t < start + step; t++) p.score(p.target[t], original[p.target[t]]);
            }
            for (int t = 0; t < n; t++) {
                String name = p.columns.get(p.target[t]);
                var z = LdscMatchedRatio.compute(full[t], deletes[t]);
                results.printRecord(name, z.observed(), z.controlMean(), z.fold(), z.se(), z.lower95(), z.upper95(),
                        z.observedSe(), z.controlSe(), z.covariance(), z.controlMcSe(), z.weakDenominator(), repeats, blocks);
                if (z.weakDenominator()) warnings.add("UNSTABLE DENOMINATOR for " + name
                        + ". The control mean interval includes zero. Do not interpret the delta interval as reliable.");
                if (z.controlMean() < 0 || z.observed() < 0) warnings.add("NEGATIVE PER-SNP HERITABILITY for "
                        + name + ". Retained as estimated. Review model stability before interpreting the ratio.");
            }
        }
        issues.forEach((message, count) -> warnings.add("S-LDSC (" + count + " fits). " + message));
    }

    private static void fit(LdscMatchedInputs p, int blocks, Double intercept, int repeat, int start, int end,
                            double[][] full, double[][][] deletes, TableWriter fits, TableWriter drop,
                            Map<String,Integer> issues) throws IOException {
        int k = p.columns.size();
        BitSet[] counted = new BitSet[k];
        double[] counts = new double[k];
        for (int j = 0; j < k; j++) {
            counted[j] = (BitSet)p.annotations[j].clone();
            counted[j].and(p.counted);
            counts[j] = counted[j].cardinality();
            if (counts[j] == 0) throw new IOException("No counted SNPs for " + p.columns.get(j) + " in repeat " + repeat);
        }
        StratifiedLdsc.Result model;
        try {
            model = StratifiedLdsc.fit(p.chi, p.scores, p.weight, p.n, counts, blocks, intercept);
        } catch (IllegalArgumentException | ArithmeticException e) {
            throw new IOException("Joint fit for " + p.columns.get(p.target[start]) + " at repeat "
                    + repeat + " failed. " + e.getMessage(), e);
        }
        for (String message : model.warnings()) issues.merge(message, 1, Integer::sum);
        double[] beta = model.estimates();
        double[][] leave = model.deleteValues();
        int[] boundaries = model.separators();
        for (int t = start; t < end; t++) {
            int col = p.target[t];
            String name = p.columns.get(col);
            // Sum every coefficient active at each counted member of the category.
            // A marginal coefficient alone omits baseline and overlapping contributions.
            double[] overlap = new double[k];
            for (int j = 0; j < k; j++) {
                BitSet common = (BitSet)counted[col].clone();
                common.and(counted[j]);
                overlap[j] = common.cardinality();
            }
            double h2 = dot(overlap, beta);
            double fraction = counts[col] / p.counted.cardinality();
            double share = h2 / model.totalH2();
            if (!Double.isFinite(share / fraction)) throw new IOException("Nonfinite enrichment for " + name);
            full[t][repeat] = h2 / counts[col];
            fits.printRecord(name, repeat, (int)counts[col], full[t][repeat], h2, model.totalH2(),
                    fraction, share, share / fraction, beta[col], beta[k]);
            for (int b = 0; b < blocks; b++) {
                double value = dot(overlap, leave[b]) / counts[col];
                deletes[t][repeat][b] = value;
                drop.printRecord(name, repeat, b+1, boundaries[b]+1, boundaries[b+1], value);
            }
        }
    }

    private static double dot(double[] overlap, double[] coefficients) throws IOException {
        double sum = 0, correction = 0;
        for (int j = 0; j < overlap.length; j++) {
            double term = overlap[j] * coefficients[j] - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
        }
        if (!Double.isFinite(sum)) throw new IOException("Nonfinite overlap estimate");
        return sum;
    }
}
