/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.FollowupSupport.*;

/** Quantitative default RGC strategy. Retain dosage columns for one set at a time. */
final class RegenieGene {
    private static final List<String> GROUPS = List.of("M1", "pLoF", "LoF");
    private static final List<String> VARIANCE = List.of("ACATV", "SKATO-ACAT");
    private final RegenieMasks masks;
    private final RegenieMasks.Bin cutoff;
    private final int draws;
    private final RegenieChiBar.Subsets rng;
    private final TableWriter results, components, estimates, weights;
    private final Map<String,Map<String,Map<String,Double>>> scores = new HashMap<>();
    private final List<RegenieSbat.Column> columns = new ArrayList<>();
    private int combinations, partial, sampled, integrated, skipped, reduced;

    static Map<String,String> traitOptions(Map<String,String> o) {
        var trait = new HashMap<>(o);
        trait.keySet().removeAll(Set.of("annotations", "masks", "set-list", "aaf-bins",
                "vc-max-aaf", "vc-mac-thr", "sbat-draws", "seed"));
        return trait;
    }

    private RegenieGene(RegenieMasks masks, RegenieMasks.Bin cutoff, int draws, int seed,
                        TableWriter results, TableWriter components, TableWriter estimates, TableWriter weights) {
        this.masks = masks;
        this.cutoff = cutoff;
        this.draws = draws;
        this.rng = new RegenieChiBar.Subsets(seed);
        this.results = results;
        this.components = components;
        this.estimates = estimates;
        this.weights = weights;
    }

    static void run(Map<String,String> o, RegenieInputs.Genotypes bed, RegenieQtData data, boolean first,
                    double minMac, Path dir, Map<Path,String> hashes, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        int draws = integer(o, "sbat-draws", 10, 1, 1024);
        int seed = integer(o, "seed", 17, 0, Integer.MAX_VALUE);
        var inputs = new HashMap<>(o);
        inputs.put("mask-rule", "max");
        RegenieMasks masks;
        RegenieMasks.Bin cutoff;
        if (o.containsKey("five-votes")) {
            masks = RegenieFive.read(inputs, bed, hashes, dir, manifest, warnings);
            cutoff = RegenieFiveCutoff.of(masks, o).bin();
        } else {
            var bins = RegenieMasks.cutoffs(required(o, "vc-max-aaf"));
            if (bins.size() != 2) throw new IOException("Provide a single --vc-max-aaf cutoff");
            cutoff = bins.get(1);
            String csv = required(o, "aaf-bins");
            if (!RegenieMasks.cutoffs(csv).contains(cutoff))
                inputs.put("aaf-bins", csv + "," + o.get("vc-max-aaf"));
            masks = RegenieMasks.read(inputs, bed, hashes, warnings);
        }
        long count = (long)masks.bins().size()*masks.definitions().size();
        if (count * data.y().length > Runtime.getRuntime().maxMemory()/96)
            throw new IOException("Insufficient heap for joint masks. Increase -Xmx or use the upstream genes method.");
        try (var results = output(dir, "results.tsv", "CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ",
                     "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P", "EXTRA");
             var components = output(dir, "components.tsv", "SET", "GROUP", "TEST", "SOURCE", "LOG10P");
             var estimates = output(dir, "sbat.tsv", "SET", "GROUP", "ID", "DESIGN", "STATUS",
                     "BETA_OLS", "BETA_POS", "BETA_NEG", "BETA_SBAT", "SELECTED");
             var weights = output(dir, "weights.tsv", "SET", "GROUP", "DF", "WEIGHT", "SUBSETS", "SIGMA2",
                     "STAT_POS", "STAT_NEG")) {
            var joint = new RegenieGene(masks, cutoff, draws, seed, results, components, estimates, weights);
            var variance = new LinkedHashMap<String,Object>();
            var burden = new LinkedHashMap<String,Object>();
            var notices = new ArrayList<String>();
            inputs.put("vc-tests", "acatv,skat,skato-acat");
            RegenieVc.run(inputs, bed, copy(data), first, minMac, Files.createDirectory(dir.resolve("variance")),
                    hashes, variance, notices, joint);
            for (String s : notices) warnings.add("variance/ " + s);
            notices.clear();
            RegenieBurden.run(masks, bed, data, first, minMac, Files.createDirectory(dir.resolve("burden")),
                    burden, notices, joint, null);
            for (String s : notices) warnings.add("burden/ " + s);
            manifest.put("variance", variance);
            manifest.put("burden", burden);
            manifest.put("sbat_draws", draws);
            manifest.put("seed", seed);
            manifest.put("gene_p_rows", joint.combinations);
            manifest.put("partial_groups", joint.partial);
            manifest.put("skipped_groups", joint.skipped);
            if (joint.combinations == 0) throw new IOException("No gene test passed. Review masks and min MAC.");
            if (joint.partial + joint.skipped > 0) warnings.add("INCOMPLETE GENE TESTS. " + joint.partial
                    + " groups used fewer than four components and " + joint.skipped + " groups were skipped. "
                    + "Review components.tsv, burden/excluded.tsv and variance/excluded.tsv before use.");
            if (joint.reduced > 0) warnings.add("RANK REDUCTION. Inspect sbat.tsv for " + joint.reduced
                    + " groups with dependent masks. Tied pivots can change the retained masks, SBAT and GENE_P. "
                    + "Compare retained masks with upstream --sbat-verbose before interpreting sensitive results. "
                    + "All valid burden scores still enter ACAT.");
            if (joint.integrated > 0) warnings.add("NUMERICAL SBAT WEIGHTS. " + joint.integrated
                    + " groups used numerical orthant probabilities, including " + joint.sampled
                    + " groups with sampled subsets. Check weights.tsv and confirm sensitive results with the "
                    + "upstream runtime. For sampled subsets vary --seed or increase --sbat-draws.");
        }
    }

    // Both engines transform the phenotype, covariates and LOCO vectors in place.
    private static RegenieQtData copy(RegenieQtData data) {
        var predictions = new HashMap<Integer,double[]>();
        data.predictions().forEach((chr, y) -> predictions.put(chr, y.clone()));
        return new RegenieQtData(data.indices(), data.y().clone(),
                data.covariates().stream().map(v -> v.clone()).toList(), predictions, data.rint());
    }

    RegenieMasks varianceMasks(boolean fixed) {
        if (fixed) return masks; // Bit offsets depend on the full bin list.
        return new RegenieMasks("max", "ADD", List.of(masks.bins().get(0), cutoff),
                masks.genes(), masks.definitions());
    }

    void variance(String gene, String name, String test, double logP) {
        if (VARIANCE.contains(test)) scores.computeIfAbsent(gene, k -> new HashMap<>())
                .computeIfAbsent(name, k -> new HashMap<>()).put(test, logP);
    }

    void accept(String id, String name, RegenieMasks.Bin bin, double logP, double[] sparse,
                double[] projected, int df) {
        columns.add(new RegenieSbat.Column(id, name, bin, logP,
                sparse == null ? RegenieSbat.dense(projected, df) : sparse, sparse != null));
    }

    void finish(RegenieMasks.Gene gene, double[] residual, double scale, int df) throws IOException {
        double[] y = residual.clone();
        for (int i = 0; i < y.length; i++) y[i] /= scale;
        var groups = GROUPS.stream().filter(masks.definitions()::containsKey).toList();
        boolean sole = masks.definitions().size() == 1 && !groups.isEmpty();
        group(gene, sole ? groups.get(0) : "", true, y, df);
        if (!sole) for (String name : groups) group(gene, name, false, y, df);
        scores.remove(gene.name());
        columns.clear();
    }

    private void group(RegenieMasks.Gene gene, String name, boolean all, double[] y, int df) throws IOException {
        String suffix = name.isEmpty() ? "" : "_" + name;
        String label = name.isEmpty() ? "ALL" : name;
        var input = columns.stream().filter(c -> all || c.mask().equals(name)).toList();
        if (input.isEmpty()) {
            skipped++;
            components.printRecord(gene.name(), label, "GENE_P", "NO_VALID_BURDEN", "NA");
            return;
        }
        var byBin = new HashMap<String,RegenieSbat.Column>();
        for (var c : input) byBin.put(c.id(), c);
        var sources = new LinkedHashMap<String,List<Double>>();
        sources.put("BURDEN-ACAT", new ArrayList<>());
        sources.put("ACATV-ACAT", new ArrayList<>());
        sources.put("SKATO-ACAT", new ArrayList<>());
        double best = -1;
        String strongest = "";
        var values = scores.getOrDefault(gene.name(), Map.of());
        for (String mask : masks.definitions().keySet()) {
            if (!all && !name.equals(mask)) continue;
            for (var bin : masks.bins()) {
                String id = gene.name() + "." + mask + "." + bin.label();
                var c = byBin.get(id);
                if (c != null) {
                    sources.get("BURDEN-ACAT").add(c.logP());
                    components.printRecord(gene.name(), label, "BURDEN-ACAT", id, c.logP());
                    if (c.logP() > 0 && c.logP() > best) { best = c.logP(); strongest = mask; }
                }
                if (!bin.equals(cutoff) || (!all && c == null)) continue;
                for (String test : VARIANCE) {
                    Double logP = values.getOrDefault(mask, Map.of()).get(test);
                    if (logP == null) continue;
                    String combined = test.equals("ACATV") ? "ACATV-ACAT" : "SKATO-ACAT";
                    sources.get(combined).add(logP);
                    components.printRecord(gene.name(), label, combined, id, logP);
                    if (logP > best) { best = logP; strongest = mask; }
                }
            }
        }

        var omnibus = new TreeMap<String,Double>();
        for (var e : sources.entrySet()) {
            if (e.getValue().isEmpty()) continue;
            double logP = RemetaAcat.combine(e.getValue());
            omnibus.put(e.getKey(), logP);
            row(gene, y.length, "ADD-" + e.getKey() + suffix, logP, e.getValue().size(), "");
        }
        RegenieSbat.Fit fit;
        try {
            fit = RegenieSbat.fit(input, y, df, draws, rng);
        } catch (IOException | ArithmeticException error) {
            throw new IOException("SBAT failed for " + gene.name() + " group " + label + ". "
                    + error.getMessage() + " Check rank or use the upstream genes method.", error);
        }
        int rank = fit.retained().size();
        if (rank < input.size()) reduced++;
        if (rank >= 4 || fit.sampled()) integrated++;
        if (fit.sampled()) sampled++;
        diagnostics(gene.name(), label, input, fit);
        row(gene, y.length, "ADD-BURDEN-SBAT" + suffix, fit.logP(), rank, "");
        row(gene, y.length, "ADD-BURDEN-SBAT_POS" + suffix, fit.pos().logP(), rank, "");
        row(gene, y.length, "ADD-BURDEN-SBAT_NEG" + suffix, fit.neg().logP(), rank, "");
        omnibus.put("SBAT", fit.logP());
        for (var e : omnibus.entrySet())
            components.printRecord(gene.name(), label, "GENE_P", e.getKey(), e.getValue());
        row(gene, y.length, "GENE_P" + suffix, RemetaAcat.combine(new ArrayList<>(omnibus.values())),
                omnibus.size(), all ? strongest : "");
        combinations++;
        if (omnibus.size() < 4) partial++;
    }

    private void row(RegenieMasks.Gene gene, int n, String test, double logP, int df, String strongest)
            throws IOException {
        var value = RegenieVcStats.fromLog(logP, test);
        String extra = "DF=" + df + (strongest.isEmpty() ? "" : ";STRONGEST_MASK=" + strongest);
        results.printRecord(gene.chr(), gene.pos(), gene.name(), "NA", "NA", "NA", n, test,
                "NA", "NA", value.chisq(), value.logP(), extra);
    }

    private void diagnostics(String gene, String label, List<RegenieSbat.Column> input, RegenieSbat.Fit fit)
            throws IOException {
        for (int k = 0; k < fit.weights().length; k++)
            weights.printRecord(gene, label, k, fit.weights()[k], fit.sampled() ? "SAMPLED" : "ENUMERATED",
                    fit.sigma2(), fit.pos().statistic(), fit.neg().statistic());
        boolean positive = fit.pos().logP() > fit.neg().logP();
        for (var c : input) {
            int i = fit.retained().indexOf(c);
            String design = c.sparse() ? "SPARSE" : "DENSE";
            if (i < 0) {
                estimates.printRecord(gene, label, c.id(), design, "DEPENDENT", "NA", "NA", "NA", "NA", "NA");
            } else {
                double beta = (positive ? fit.pos() : fit.neg()).beta()[i];
                estimates.printRecord(gene, label, c.id(), design, "RETAINED", fit.ols()[i],
                        fit.pos().beta()[i], fit.neg().beta()[i], beta, beta != 0 ? 1 : 0);
            }
        }
    }
}
