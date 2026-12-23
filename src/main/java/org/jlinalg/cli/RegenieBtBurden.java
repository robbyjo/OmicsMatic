/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.FollowupSupport.*;

/** Binary case-control step 2 on collapsed hard calls. */
final class RegenieBtBurden {
    private final RegenieBt model;
    private final double[] y;
    private final double siteLimit;
    private final String test;
    private final boolean sum, adjust;
    private final int minHoms;
    private long filtered, missingGroup;

    record Entry(String id, double logP) {}
    private final Map<String,List<Entry>> families = new LinkedHashMap<>();
    private final Map<String,Integer> failures = new HashMap<>();

    static Map<String,String> traitOptions(Map<String,String> o) {
        var trait = RegenieMasks.traitOptions(o);
        trait.keySet().removeAll(Set.of("site-maf-lt", "min-homs", "adjust"));
        return trait;
    }

    RegenieBtBurden(Map<String,String> o, RegenieMasks masks, RegenieQtData data,
                    List<double[]> basis, Map<String,Object> manifest, List<String> warnings) throws IOException {
        y = data.y();
        test = masks.test();
        sum = masks.rule().equals("sum");
        adjust = o.containsKey("adjust");
        if (adjust && !"bh".equals(o.get("adjust"))) throw new IOException("Use --adjust bh or omit --adjust");
        if (o.containsKey("min-homs") && !test.equals("REC"))
            throw new IOException("--min-homs applies only to recessive testing");
        minHoms = integer(o, "min-homs", 0, 0, Integer.MAX_VALUE);
        siteLimit = number(o, "site-maf-lt", 1);
        if (o.containsKey("site-maf-lt")) {
            if (!(siteLimit > 0 && siteLimit <= .5))
                throw new IOException("Supply --site-maf-lt in (0,0.5] or omit it");
            manifest.put("site_maf_lt", siteLimit);
            warnings.add("SITE MAF. This strict filter uses observed alleles in the complete analysis sample. "
                    + "Check sites.tsv and confirm that the reference population and AAF bins match the study.");
        }
        manifest.put("min_homs", minHoms);
        manifest.put("adjustment", adjust ? "BH per mask and bin" : "none");
        model = new RegenieBt(o, data, basis, manifest, warnings);
    }

    boolean excludeSite(long total, int observed) {
        double maf = Math.min(total, 2L*observed-total)/(2.0*observed);
        if (maf < siteLimit) return false;
        filtered++;
        return true;
    }

    String codingExclusion(long coded, int observed) {
        if (coded < minHoms) return "LOW_HOM_COUNT";
        if (!test.equals("ADD") && coded < 1e-6*observed) return "NO_CODED_CARRIERS";
        return null;
    }

    TableWriter output(Path dir) throws IOException {
        return VariantScoreAnalysis.output(dir, "results.tsv", "CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1",
                "A1FREQ", "A1FREQ_CASES", "A1FREQ_CONTROLS", "N", "N_CASES", "N_CONTROLS",
                "TEST", "BETA", "SE", "CHISQ", "LOG10P", "SCORE_LOG10P", "CORRECTION");
    }

    String test(TableWriter out, RegenieMasks.Gene gene, String id, String allele, int[] raw,
                int sites, int observed, long total, long mac, double frequency,
                double[] prediction, double[] g) throws IOException {
        // REGENIE only flips a built mask for certain SPA settings. The score
        // and both Firth fits retain the coded orientation, including above 50%.
        var value = model.test(gene.chr(), prediction, g, mac, false);
        if (adjust) {
            var family = families.computeIfAbsent(allele, k -> new ArrayList<>());
            if (value.reason() == null) family.add(new Entry(id, value.logP()));
            else failures.merge(allele, 1, Integer::sum);
        }
        if (value.reason() != null) return value.reason();
        // Report raw mask dosages before dominant/recessive recoding and imputation.
        int cases = 0;
        long caseTotal = 0;
        for (int i = 0; i < y.length; i++) if (raw[i] >= 0 && y[i] == 1) {
            cases++;
            caseTotal += raw[i];
        }
        int controls = observed - cases;
        if (cases == 0 || controls == 0) missingGroup++;
        double scale = 2.0*(sum ? sites : 1);
        out.printRecord(gene.chr(), gene.pos(), id, "ref", allele, frequency,
                cases == 0 ? "NA" : caseTotal/(scale*cases),
                controls == 0 ? "NA" : (total-caseTotal)/(scale*controls),
                observed, cases, controls, test, value.beta(), value.se(), value.chisq(),
                value.logP(), value.scoreLogP(), value.method());
        return null;
    }

    // Order by p ascending and traverse backwards to enforce monotonicity.
    // Keeping -log10(p) throughout avoids rounding extreme tails to zero.
    static double[] bh(List<Entry> entries) {
        entries.sort(Comparator.comparingDouble(Entry::logP).reversed());
        int n = entries.size();
        double[] adjusted = new double[n];
        double largest = 0;
        for (int i = n-1; i >= 0; i--) {
            double candidate = entries.get(i).logP() - Math.log10((double)n/(i+1));
            adjusted[i] = largest = Math.max(largest, candidate);
        }
        return adjusted;
    }

    void finish(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        model.finish(manifest, warnings);
        manifest.put("filtered_site_memberships", filtered);
        manifest.put("missing_frequency_groups", missingGroup);
        if (missingGroup > 0)
            warnings.add("MISSING GROUP. " + missingGroup + " masks lack observed cases or controls. "
                    + "Review NA frequencies and missingness before interpreting their scores.");
        if (!adjust) return;
        try (var table = VariantScoreAnalysis.output(dir, "bh.tsv", "ALLELE1", "ID", "TEST", "ATTEMPTED",
                     "FAILED", "LOG10P", "BH_LOG10P", "STATUS")) {
            for (var group : families.entrySet()) {
                var entries = group.getValue();
                int failed = failures.getOrDefault(group.getKey(), 0);
                double[] adjusted = failed == 0 ? bh(entries) : null;
                for (int j = 0; j < entries.size(); j++) {
                    var row = entries.get(j);
                    table.printRecord(group.getKey(), row.id(), test, entries.size()+failed,
                            failed, row.logP(), failed == 0 ? adjusted[j] : "NA",
                            failed == 0 ? "OK" : "INCOMPLETE");
                }
            }
        }
        manifest.put("bh_families_attempted", families.size());
        manifest.put("bh_families_incomplete", failures.size());
        if (!failures.isEmpty()) warnings.add("BH WITHHELD. " + failures.size()
                + " mask and bin families contain failed or degenerate tests. Check excluded.tsv and "
                + "resolve the missing scores before adjusting the complete family.");
    }
}
