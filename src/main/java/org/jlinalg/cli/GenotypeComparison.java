/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.stats.StatisticalTests;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Diploid deletion frequencies and unadjusted 2 x 3 genotype contrasts, as in P042 Fig. 2g. */
final class GenotypeComparison {
    private GenotypeComparison() {}
    private static final String WORKBOOK = "ade8a1ca6d097a05da45531caec534620cbb61b0d26201dfb63337136b1d4888";
    static final String[] GENOTYPES = {"wt", "hetero", "homo"};

    record Counts(int wt, int hetero, int homo) {
        Counts {
            if (wt < 0 || hetero < 0 || homo < 0 || (long) wt + hetero + homo > Integer.MAX_VALUE)
                throw new IllegalArgumentException("Supply nonnegative counts with at most 2147483647 individuals per cohort");
        }
        int total() { return wt + hetero + homo; }
        int carriers() { return hetero + homo; }
        long copies() { return hetero + 2L * homo; }
        long[] array() { return new long[]{wt, hetero, homo}; }
    }

    static final class Tally {
        private final int[] values = new int[3];

        void add(int genotype) {
            values[genotype] = Math.incrementExact(values[genotype]);
        }
        Counts counts() { return new Counts(values[0], values[1], values[2]); }
    }

    static int genotype(String text) throws IOException {
        return switch (text) {
            case "wt" -> 0;
            case "hetero" -> 1;
            case "homo" -> 2;
            default -> throw new IOException("Use wt, hetero or homo for every diploid genotype");
        };
    }

    static int count(String text, String name) throws IOException {
        if (text != null && text.matches("[0-9]{1,10}")) {
            long n = Long.parseLong(text);
            if (n <= Integer.MAX_VALUE) return (int) n;
        }
        throw new IOException("Supply a nonnegative integer up to 2147483647 for " + name);
    }

    private static void published(Pin pin, Map<String,Counts> groups, Path dir, Map<String,Object> meta,
                                  List<String> warnings) throws IOException {
        if (!WORKBOOK.equals(pin.sha256()))
            throw new IOException("Use the original P042 supplementary workbook MOESM3 or --source counts for another dataset");
        var subtypes = new TreeMap<String,Tally>();
        var all = new Tally();
        for (var record : CnaBurdenWorkbook.genotypes(pin.path())) {
            int call = genotype(record.get(1));
            all.add(call);
            subtypes.computeIfAbsent(record.get(0), k -> new Tally()).add(call);
        }
        groups.put("CUBRICS", all.counts());
        // Independent comparison cohorts from Fig. 2g. Only the first cohort comes from ST12.
        groups.put("Korean_reference", new Counts(810,694,150));
        groups.put("European_cases", new Counts(781,128,14));
        var strata = new TreeMap<String,Counts>();
        subtypes.forEach((name, tally) -> strata.put(name, tally.counts()));
        frequencies(dir, "pam50.tsv", "PAM50", strata);
        meta.put("study", "P042, DOI 10.1038/s41586-025-09812-3, ST12 and Figure 2g/i");
        meta.put("references", "Korean and European comparison counts transcribed from Figure 2g");
        warnings.add("P042. ST12 supplies only the CUBRICS cohort. The European comparison also consists of cases. "
                + "Keep the literal NA stratum in the total and confirm eligibility before comparing subgroups.");
        warnings.add("RECONSTRUCTED. Figure 2i reports 10% wild type in the top 30. The Fisher table uses 3 wild type "
                + "and 27 carriers. Full individual signature rankings were unavailable. Do not infer ranks from these counts.");
        GenotypeRanks.enrichment(dir, all.counts(), 3, 27, "PUBLISHED_PERCENTAGE", warnings);
    }

    private static void readCounts(Path file, Map<String,Counts> groups) throws IOException {
        try (var table = open(file, "cohort", "wt", "hetero", "homo")) {
            for (var row : table) {
                String name = field(row, "cohort");
                if (!name.matches("[A-Za-z0-9_][A-Za-z0-9_.:-]{0,127}") || groups.containsKey(name))
                    throw new IOException("Supply a unique simple cohort label at record " + row.getRecordNumber());
                Counts counts = new Counts(count(field(row,"wt"), "wt"), count(field(row,"hetero"), "hetero"),
                        count(field(row,"homo"), "homo"));
                if (counts.total() == 0) throw new IOException("Empty cohort at record " + row.getRecordNumber());
                groups.put(name, counts);
            }
        }
    }

    private static void frequencies(Path dir, String name, String key, Map<String,Counts> groups) throws IOException {
        try (var table = output(dir, name, key, "n", "wt", "hetero", "homo", "wt_fraction", "hetero_fraction",
                "homo_fraction", "carriers", "carrier_fraction", "deletion_copies", "alleles", "allele_frequency")) {
            for (var entry : groups.entrySet()) {
                Counts c = entry.getValue();
                int n = c.total();
                table.printRecord(entry.getKey(), n, c.wt, c.hetero, c.homo, (double)c.wt/n, (double)c.hetero/n,
                        (double)c.homo/n, c.carriers(), (double)c.carriers()/n, c.copies(), 2L*n, c.copies()/(2.0*n));
            }
        }
    }

    private static void contrast(Path dir, String index, Map<String,Counts> groups, List<String> warnings)
            throws IOException {
        try (var results = output(dir, "comparisons.tsv", "index", "comparison", "chi_square", "df", "p", "log_p",
                     "min_expected", "expected_below_5", "status");
             var cells = output(dir, "cells.tsv", "index", "comparison", "cohort", "genotype", "observed", "expected")) {
            Counts a = groups.get(index);
            for (var entry : groups.entrySet()) {
                String name = entry.getKey();
                if (name.equals(index)) continue;
                Counts b = entry.getValue();
                long[][] counts = {a.array(), b.array()};
                double min = Double.POSITIVE_INFINITY;
                int small = 0;
                for (int i = 0; i < 2; ++i) {
                    for (int j = 0; j < 3; ++j) {
                        double expected = (double)(i == 0 ? a.total() : b.total()) * (counts[0][j]+counts[1][j])
                                / ((long)a.total()+b.total());
                        min = Math.min(min, expected);
                        if (expected < 5) small++;
                        cells.printRecord(index, name, i == 0 ? index : name, GENOTYPES[j], counts[i][j], expected);
                    }
                }
                if (min == 0) {
                    results.printRecord(index, name, "NA", "NA", "NA", "NA", min, small, "ZERO_MARGIN");
                    warnings.add("ZERO_MARGIN for " + name + ". A genotype is absent from both cohorts. "
                            + "The three-category Pearson test is undefined. Review calls before choosing a different test.");
                    continue;
                }
                var test = StatisticalTests.chiSquareIndependence(counts);
                double chi = test.statistic();
                if (!Double.isFinite(chi) || chi < 0 || test.parameters().get("df") != 2.0)
                    throw new IOException("Invalid Pearson statistic for the three-category table");
                // For two degrees of freedom log survival is exactly -x/2, including extreme tails.
                double logP = -0.5 * chi;
                double p = Math.exp(logP);
                results.printRecord(index, name, chi, 2, p == 0 ? "NA" : p, logP, min, small,
                        small == 0 ? "TESTED" : "SPARSE");
                if (p == 0) warnings.add("UNDERFLOW for " + name + ". Use log_p for the unrounded tail.");
                if (small > 0) warnings.add("SPARSE for " + name + ". Inspect cells.tsv. Expected counts below five "
                        + "can invalidate the approximation. Consider study-stats fisher-table on the original counts.");
            }
        }
    }

    static void run(Pin pin, Path dir, Map<String,String> opts, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        var groups = new LinkedHashMap<String,Counts>();
        String source = opts.getOrDefault("source", "");
        String index;
        boolean top = opts.containsKey("top-wt") || opts.containsKey("top-carriers");
        if (!source.equals("counts") && (top || opts.containsKey("index")))
            throw new IOException("Only --source counts accepts --index, --top-wt and --top-carriers");
        if (!source.equals("signatures") && (opts.containsKey("scores") || opts.containsKey("bin-size")))
            throw new IOException("Use --source signatures for --scores and --bin-size");
        switch (source) {
            case "p042" -> {
                index = "CUBRICS";
                published(pin, groups, dir, meta, warnings);
            }
            case "counts" -> {
                index = FollowupSupport.required(opts, "index");
                readCounts(pin.path(), groups);
                if (!groups.containsKey(index)) throw new IOException("Match --index to one supplied cohort");
                if (top) GenotypeRanks.enrichment(dir, groups.get(index), count(opts.get("top-wt"), "--top-wt"),
                        count(opts.get("top-carriers"), "--top-carriers"), "SUPPLIED_COUNTS", warnings);
            }
            case "signatures" -> {
                index = "cases";
                GenotypeRanks.read(pin.path(), groups, dir, opts, meta, warnings);
            }
            default -> throw new IOException("Choose --source counts, signatures or p042");
        }
        if (groups.size() == 1) warnings.add("ONE COHORT. Only frequencies and requested within-cohort analyses are available.");
        frequencies(dir, "frequencies.tsv", "cohort", groups);
        GenotypePlot.write(dir, "frequencies.svg", "Genotype distribution by cohort", groups);
        contrast(dir, index, groups, warnings);
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input changed during analysis");
        meta.put("source", source);
        meta.put("index", index);
        meta.put("cohorts", groups.size());
        meta.put("method", "Pearson genotype independence, 2 x 3, unadjusted. Two-sided Fisher for top versus remainder when supplied.");
        warnings.add("Verify diploid calls and independent subjects across cohorts. Allele frequency counts two copies "
                + "per homozygote. Carrier frequency counts each carrier once. These unadjusted tests cannot establish disease risk.");
    }
}
