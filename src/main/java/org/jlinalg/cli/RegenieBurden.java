/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;

/** Quantitative and case-control hard-call burdens with a matched, previously fitted LOCO vector. */
final class RegenieBurden {
    private RegenieBurden() {}

    private static final class Mask {
        final String id, allele, name;
        final Set<String> categories;
        final RegenieMasks.Bin bin;
        int sites;
        int[] counts;

        Mask(String gene, String name, Set<String> categories, RegenieMasks.Bin bin) {
            this.name = name;
            this.categories = categories;
            this.bin = bin;
            allele = name + "." + bin.label();
            id = gene + "." + allele;
        }

        void include(byte[] calls, String rule) {
            if (sites++ == 0) {
                counts = new int[calls.length];
                Arrays.fill(counts, -1);
            }
            for (int i = 0; i < calls.length; i++) {
                if (calls[i] < 0) continue;
                if (rule.equals("max")) counts[i] = Math.max(counts[i], calls[i]);
                else {
                    counts[i] = Math.addExact(Math.max(counts[i], 0), calls[i]);
                    if (rule.equals("comphet")) counts[i] = Math.min(2, counts[i]);
                }
            }
        }
    }

    static void run(RegenieMasks masks, RegenieInputs.Genotypes bed, RegenieQtData data, boolean first,
                    double minMac, Path dir, Map<String,Object> manifest, List<String> warnings,
                    RegenieGene joint, Map<String,String> binary) throws IOException {
        int n = data.indices().length;
        var basis = RegenieQt.basis(data.covariates(), n);
        var bt = binary == null ? null : new RegenieBtBurden(binary, masks, data, basis, manifest, warnings);
        double sy = bt == null ? RegenieQt.quantitative(data, basis, manifest, warnings) : 1;
        var scales = new LinkedHashMap<String,Double>();
        byte[] packed = new byte[(int)((bed.sampleKeys().size() + 3L) / 4)];
        byte[] calls = new byte[n];
        double[] g = new double[n];
        long tested = 0, skipped = 0, imputed = 0, carried = 0, unused = 0;
        try (var bytes = new RandomAccessFile(bed.files().get(0).toFile(), "r");
             var result = bt != null ? bt.output(dir) : VariantScoreAnalysis.output(dir, "results.tsv", "CHROM", "GENPOS", "ID", "ALLELE0",
                     "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P");
             var excluded = VariantScoreAnalysis.output(dir, "excluded.tsv", "CHROM", "GENPOS", "ID",
                     "N_OBSERVED", "MAC", "REASON");
             var sites = VariantScoreAnalysis.output(dir, "sites.tsv", "SET", "VARIANT", "CATEGORY", "N",
                     "ALT_COUNT", "AAF", "STATUS");
             var members = VariantScoreAnalysis.output(dir, "membership.tsv", "ID", "VARIANT", "CATEGORY",
                     "N", "AAF", "ORIGIN")) {
            for (var gene : masks.genes()) {
                String chromosome = Integer.toString(gene.chr());
                double[] residual = data.predictions().get(gene.chr());
                if (residual == null) throw new IOException("Missing LOCO chromosome " + chromosome);
                if (bt == null && !scales.containsKey(chromosome))
                    scales.put(chromosome, RegenieQt.residualScale(residual, data.y(), n - basis.size(), chromosome));
                var group = new ArrayList<Mask>();
                for (var entry : masks.definitions().entrySet())
                    for (var bin : masks.bins())
                        group.add(new Mask(gene.name(), entry.getKey(), entry.getValue(), bin));

                for (var site : gene.sites()) {
                    bytes.seek(3L + site.index() * packed.length);
                    bytes.readFully(packed);
                    int observed = 0;
                    long ac = 0;
                    for (int i = 0; i < n; i++) {
                        int count = RegenieQt.dosage(packed, data.indices()[i], first);
                        calls[i] = (byte)count;
                        if (count < 0) continue;
                        observed++;
                        ac += count;
                    }
                    double aaf = observed == 0 ? 0 : ac / (2.0 * observed);
                    boolean eligible = ac > 0 && ac < 2L * observed;
                    boolean filtered = eligible && bt != null && bt.excludeSite(ac, observed);
                    boolean matched = false, used = false;
                    if (eligible && !filtered && site.fixed() >= 0) {
                        // Fixed membership was checked against the supplied stratum before this fit.
                        // Do not re-bin on complete cases or carry singletons above strict cutoffs.
                        for (long bits = site.fixed(); bits != 0; bits &= bits - 1) {
                            var mask = group.get(Long.numberOfTrailingZeros(bits));
                            matched = used = true;
                            mask.include(calls, masks.rule());
                            members.printRecord(mask.id, site.id(), site.category(), observed, aaf, "fixed");
                        }
                    } else if (eligible && !filtered) for (var mask : group) {
                        if (!mask.categories.contains(site.category())) continue;
                        matched = true;
                        boolean singletonBin = mask.bin.cutoff() == 0;
                        // REGENIE accumulates the singleton column into later columns.
                        // Its printed SNP list, in contrast, uses each literal AAF cutoff.
                        boolean carry = !singletonBin && aaf > mask.bin.cutoff();
                        if (ac != 1 && (singletonBin || carry)) continue;
                        if (carry && !masks.rule().equals("max"))
                            throw new IOException("Singleton " + site.id() + " exceeds the smallest AAF cutoff. "
                                    + "Raise that cutoff to at least " + aaf + " to avoid ambiguous sum or comphet dosage.");
                        if (carry) carried++;
                        used = true;
                        mask.include(calls, masks.rule());
                        members.printRecord(mask.id, site.id(), site.category(), observed, aaf,
                                singletonBin ? "singleton" : carry ? "carried_singleton" : "cutoff");
                    }
                    if (!used) unused++;
                    sites.printRecord(gene.name(), site.id(), site.category(), observed, ac, observed == 0 ? "NA" : aaf,
                            observed == 0 ? "NO_CALLS" : !eligible ? "MONOMORPHIC" : filtered ? "SITE_MAF" : !matched ? "NO_CATEGORY_MATCH"
                                    : used ? "INCLUDED" : "ABOVE_CUTOFF");
                }

                for (var mask : group) {
                    long total = 0, coded = 0;
                    int observed = 0;
                    if (mask.sites > 0) for (int i = 0; i < n; i++) {
                        int count = mask.counts[i];
                        if (count < 0) { g[i] = Double.NaN; continue; }
                        total += count;
                        observed++;
                        int value = switch (masks.test()) {
                            case "DOM" -> Math.min(1, count);
                            case "REC" -> count == 2 ? 1 : 0;
                            default -> count;
                        };
                        coded += value;
                        g[i] = value;
                    }
                    boolean sum = masks.rule().equals("sum");
                    long mac = sum ? total : Math.min(total, 2L * observed - total);
                    String reason = mask.sites == 0 ? "EMPTY_MASK" : mac == 0 ? "MONOMORPHIC"
                            : mac < minMac ? "LOW_MAC" : bt == null ? null : bt.codingExclusion(coded, observed);
                    if (reason == null) {
                        double mean = (double)coded / observed;
                        if (observed < n)
                            for (int i = 0; i < n; i++) if (Double.isNaN(g[i])) g[i] = mean;
                        double frequency = total / (2.0 * observed * (sum ? mask.sites : 1));
                        if (bt != null) {
                            reason = bt.test(result, gene, mask.id, mask.allele, mask.counts, mask.sites, observed,
                                    total, mac, frequency, residual, g);
                        } else {
                            double[] sparse = joint == null ? null : RegenieSbat.sparseDosage(g);
                            var score = RegenieQt.score(g, basis, residual, sy, scales.get(chromosome), mask.id);
                            if (score == null) reason = "NO_RESIDUAL_VARIANCE";
                            else {
                                result.printRecord(chromosome, gene.pos(), mask.id, "ref", mask.allele, frequency,
                                        observed, masks.test(), score.beta(), score.se(), score.chisq(), score.logP());
                                if (joint != null) joint.accept(mask.id, mask.name, mask.bin, score.logP(),
                                        sparse, g, n - basis.size());
                            }
                        }
                        if (reason == null) {
                            tested++;
                            imputed += n - observed;
                            continue;
                        }
                    }
                    skipped++;
                    excluded.printRecord(chromosome, gene.pos(), mask.id, observed, mac, reason);
                }
                if (joint != null) joint.finish(gene, residual, scales.get(chromosome), n - basis.size());
            }
        }
        if (bt != null) bt.finish(dir, manifest, warnings);
        if (tested == 0) throw new IOException("No testable masks. Check annotations, ALT orientation, calls, bins, MAC and coding.");
        if (unused > 0) warnings.add("UNUSED SET MEMBERS. Inspect " + unused + " entries in sites.tsv for exclusions.");
        if (carried > 0) warnings.add("SINGLETON CARRY. " + carried + " memberships exceed the literal cutoff. "
                + "Review carried_singleton in membership.tsv before using these cumulative max masks.");
        if (skipped > 0) warnings.add("EXCLUDED " + skipped + " MASKS. Review excluded.tsv for empty bins, MAC, coding and numerical failures.");
        if (imputed > 0) warnings.add("MISSING GENOTYPES. Mean-imputed " + imputed + " all-missing mask calls. Check call rates.");
        if (masks.rule().equals("comphet"))
            warnings.add("UNPHASED COMPHET. Verify phase independently before inferring variants in trans.");
        manifest.put("mask_rule", masks.rule());
        manifest.put("test", masks.test());
        manifest.put("sets", masks.genes().size());
        if (bt == null) manifest.put("loco_scales", scales);
        manifest.put("tested", tested);
        manifest.put("excluded", skipped);
        manifest.put("mean_imputed_calls", imputed);
        manifest.put("carried_singleton_memberships", carried);
    }
}
