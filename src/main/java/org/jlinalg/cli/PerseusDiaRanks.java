/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.PerseusStatistics.Report;

/** P020 signed protein scores and sensitivity to shifted-normal imputation. */
final class PerseusDiaRanks {
    private PerseusDiaRanks() {}

    record Settings(boolean adjusted, int[] seeds) {}
    record Ranking(double[] scores, int[] ranks, Integer[] order) {}

    static Settings settings(Map<String,String> opts, int primary) throws IOException {
        if (!opts.containsKey("rank-by") && !opts.containsKey("imputation-seeds")) return null;
        boolean adjusted = switch (opts.getOrDefault("rank-by", "p")) {
            case "p" -> false;
            case "p-s0" -> true;
            default -> throw new IOException("Choose --rank-by p or p-s0 for dia");
        };
        if (!opts.containsKey("imputation-seeds")) return new Settings(adjusted, new int[]{primary});
        if (!"all".equals(opts.get("permutations")))
            throw new IOException("Use --permutations all with --imputation-seeds to keep the permutation distribution fixed");
        var seeds = new ArrayList<Integer>();
        var streams = new HashSet<Long>();
        seeds.add(primary);
        streams.add(stream(primary));
        boolean listed = false;
        for (String part : opts.get("imputation-seeds").split(",", -1)) {
            int seed;
            try {
                seed = Integer.parseInt(part.strip());
            } catch (NumberFormatException e) {
                throw new IOException("Use comma-separated signed 32-bit integers for --imputation-seeds");
            }
            if (seed == primary && !listed) {
                listed = true;
                continue;
            }
            if (!streams.add(stream(seed)))
                throw new IOException("Remove duplicate imputation streams from --seed and --imputation-seeds. Opposite signs use the same stream");
            seeds.add(seed);
        }
        if (seeds.size() < 2) throw new IOException("Include at least one imputation seed distinct from --seed");
        return new Settings(adjusted, seeds.stream().mapToInt(Integer::intValue).toArray());
    }

    // Match the signed seed reduction in PerseusStatistics.Draws, including Integer.MIN_VALUE.
    private static long stream(int seed) {
        return Math.min(Integer.MAX_VALUE, Math.abs((long)seed));
    }

    static Ranking rank(Report report, boolean adjusted) {
        int n = report.tests().length;
        var order = new Integer[n];
        var scores = new double[n];
        var ranks = new int[n];
        for (int i = 0; i < n; i++) {
            var t = report.tests()[i];
            double score = t.difference() * (adjusted ? t.adjustedP() : t.p());
            if (!Double.isFinite(score)) throw new IllegalArgumentException("Nonfinite DIA score. Check the intensities.");
            scores[i] = score == 0 ? 0 : score;
            order[i] = i;
        }
        // Stable sort keeps input order within a tie. Competition ranks skip tied positions.
        Arrays.sort(order, (a,b) -> Double.compare(scores[b], scores[a]));
        for (int j = 0; j < n; j++) {
            int i = order[j];
            ranks[i] = j > 0 && scores[i] == scores[order[j-1]] ? ranks[order[j-1]] : j+1;
        }
        return new Ranking(scores, ranks, order);
    }

    static void checkSize(int seeds, int n, int paths, int rawRows, int columns) throws IOException {
        if ((long)seeds * paths > 100_000_000L / Math.max(1,n)
                || (long)seeds * rawRows > 100_000_000L / columns)
            throw new IOException("Reduce --imputation-seeds or the design. Across seeds allow at most 100 million permuted rows and 100 million input cells");
    }

    private static final class Range {
        int passes, count, minRank = Integer.MAX_VALUE, maxRank;
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        double mean, m2, minSe = Double.POSITIVE_INFINITY, maxSe, minP = 1, maxP, minQ = 1, maxQ;
        boolean signChanged;

        void add(PerseusStatistics.Test t, double q, boolean pass, int rank) {
            double x = t.difference();
            min = Math.min(min,x);
            max = Math.max(max,x);
            double delta = x - mean;
            mean += delta / ++count;
            m2 += delta * (x - mean);
            minSe = Math.min(minSe,t.se());
            maxSe = Math.max(maxSe,t.se());
            minP = Math.min(minP,t.p());
            maxP = Math.max(maxP,t.p());
            minQ = Math.min(minQ,q);
            maxQ = Math.max(maxQ,q);
            minRank = Math.min(minRank,rank);
            maxRank = Math.max(maxRank,rank);
            if (pass) passes++;
            signChanged = min < 0 && max > 0;
        }

        String status() { return passes == count ? "ALWAYS" : passes == 0 ? "NEVER" : "CHANGES"; }
    }

    private static int missing(double[] raw, int[] arm) {
        int count = 0;
        for (int j : arm) if (Double.isNaN(raw[j]) || raw[j] == 0) count++;
        return count;
    }

    static void write(Path dir, Settings options, List<String> ids, double[][] raw, int[] membership,
                      PerseusImputation.Result prepared, int[][] arms, Report base,
                      Map<String,Object> manifest, List<String> warnings) throws IOException {
        Ranking nominal = rank(base, options.adjusted());
        try (var table = output(dir,"ranked.tsv","rank","protein_id","difference","p","p_s0","score","pass")) {
            for (int i : nominal.order()) {
                var t = base.tests()[i];
                table.printRecord(nominal.ranks()[i],ids.get(i),t.difference(),t.p(),t.adjustedP(),
                        nominal.scores()[i],base.selected()[i]);
            }
        }
        String field = options.adjusted() ? "p_s0" : "p";
        manifest.put("rank_by", field);
        manifest.put("rank_rule","difference * " + field + ", descending, competition ranks, source order within ties");
        warnings.add("Ranking uses the signed log2 difference times " + field +
                ". Verify the P field and group order. Check ID mapping before enrichment. All retained groups are ranked.");
        if (options.seeds().length == 1) return;
        var plan = PerseusBalanced.all(arms);
        int n = ids.size(), affected = 0;
        int[] left = new int[n], right = new int[n];
        Range[] stats = new Range[n];
        for (int i = 0; i < n; i++) {
            double[] row = raw[prepared.indices()[i]];
            left[i] = missing(row,arms[0]);
            right[i] = missing(row,arms[1]);
            if (left[i] + right[i] > 0) affected++;
            stats[i] = new Range();
        }
        int same = 0;
        try (var tests = output(dir,"seed-tests.tsv","seed","primary","protein_id","difference","se","df",
                     "statistic","p","statistic_s0","p_s0","q","pass","score","rank");
             var totals = output(dir,"seed-summary.tsv","seed","primary","rows","affected","passing",
                     "gained","lost","sign_changes","rank_changes")) {
            for (int seed : options.seeds()) {
                boolean primary = seed == options.seeds()[0];
                Report fit = base;
                Ranking ranks = nominal;
                if (!primary && affected != 0) {
                    // Reconstruct all columns before selecting the two arms. Non-tested columns consume draws too.
                    var trial = PerseusImputation.prepare(raw,membership,seed);
                    if (!Arrays.equals(prepared.indices(),trial.indices()))
                        throw new IOException("Retained rows changed during DIA imputation");
                    if (Arrays.deepEquals(prepared.values(),trial.values())) same++;
                    fit = PerseusStatistics.permutation(trial.values(),arms,false,0.1,plan);
                    ranks = rank(fit,options.adjusted());
                }
                int passing = 0, gained = 0, lost = 0, signs = 0, moved = 0;
                for (int i = 0; i < n; i++) {
                    var t = fit.tests()[i];
                    boolean pass = fit.selected()[i];
                    boolean changed = Math.signum(t.difference()) * Math.signum(base.tests()[i].difference()) < 0;
                    if (pass) passing++;
                    if (pass && !base.selected()[i]) gained++;
                    if (!pass && base.selected()[i]) lost++;
                    if (changed) signs++;
                    if (nominal.ranks()[i] != ranks.ranks()[i]) moved++;
                    stats[i].add(t,fit.q()[i],pass,ranks.ranks()[i]);
                    tests.printRecord(seed,primary,ids.get(i),t.difference(),t.se(),t.df(),t.statistic(),t.p(),
                            t.adjusted(),t.adjustedP(),fit.q()[i],pass,ranks.scores()[i],ranks.ranks()[i]);
                }
                totals.printRecord(seed,primary,n,affected,passing,gained,lost,signs,moved);
            }
        }
        int changes = 0, signChanges = 0, rankChanges = 0;
        try (var rows = output(dir,"seed-stability.tsv","protein_id","imputed_first","imputed_second","seeds",
                "min_difference","max_difference","mean_difference","sd_difference","min_se","max_se",
                "min_p","max_p","min_q","max_q","min_rank","max_rank","passes","status","sign_changed")) {
            for (int i = 0; i < n; i++) {
                Range r = stats[i];
                if (r.status().equals("CHANGES")) changes++;
                if (r.signChanged) signChanges++;
                if (r.minRank != r.maxRank) rankChanges++;
                rows.printRecord(ids.get(i),left[i],right[i],r.count,r.min,r.max,r.mean,
                        Math.sqrt(r.m2 / (r.count - 1)),r.minSe,r.maxSe,r.minP,r.maxP,r.minQ,r.maxQ,
                        r.minRank,r.maxRank,r.passes,r.status(),r.signChanged);
            }
        }
        manifest.put("imputation_seeds", Arrays.stream(options.seeds()).boxed().toList());
        manifest.put("seed_affected_rows",affected);
        manifest.put("seed_selection_changes",changes);
        manifest.put("seed_sign_changes",signChanges);
        manifest.put("seed_rank_changes",rankChanges);
        if (affected == 0) warnings.add("Neither tested group needed imputation. Repeated fits are identical.");
        if (same > 0) warnings.add(same + " additional seeds reproduced the primary imputed matrix exactly.");
        warnings.add("Across " + options.seeds().length + " imputations, " + changes + " selections, "
                + signChanges + " effect signs and " + rankChanges + " ranks varied. Check seed-stability.tsv. "
                + "Changes in other rows can affect ranks and FDR. Do not select a seed by the results.");
    }
}
