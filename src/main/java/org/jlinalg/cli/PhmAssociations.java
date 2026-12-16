/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;

/** Position join, Wakefield evidence and LD-corrected TSS-distance offsets from nf-fgwas. */
final class PhmAssociations {
    private PhmAssociations() {}
    static final Set<String> OPTIONS = Set.of("gwas","tss","ld","window","exclude-mhc","se-from-p","rounding","atac-columns","out");
    static final String HELP = """
            phm prepare-associations --gwas GWAS.tsv[.gz] --tss SITES.tsv[.gz] --ld REGIONAL_LD.tsv[.gz] --out NEW
              GWAS: chrom, pos, variant, beta, se. With --se-from-p true supply a two-sided p in place of se.
              Use one genome build. Sort GWAS by numeric chromosome and position and LD by TSS order.
              LD: feature, chrom, pos, variant, ld_score. Produce this table with phm ld-scores.
              --atac-columns A,B passes named binary GWAS accessibility columns into the fit.
              Defaults: --window 500000, --exclude-mhc true, --rounding workflow. Use full for double precision.
            """;
    record Effect(String id, double logBf, boolean[] annotations) {}

    private static final MathContext AWK_PRECISION = new MathContext(6, RoundingMode.HALF_EVEN);

    private static double rounded(double value, boolean workflow) {
        // C printf rounds the actual binary64 input with ties to even.
        return workflow && value != 0 ? new BigDecimal(value).round(AWK_PRECISION).doubleValue() : value;
    }

    private static Effect effect(CSVRecord row, boolean fromP, List<String> columns, boolean workflow) throws IOException {
        String id = PhmTables.field(row, "variant");
        double beta = PhmTables.number(row, "beta");
        double se;
        if (fromP) {
            double p = PhmTables.number(row, "p");
            if (!(p > 0 && p < 1) || beta == 0) throw new IOException("Cannot recover SE for " + id + ". Supply a reported SE or resolve the beta and P.");
            se = Math.abs(beta / jdistlib.Normal.quantile(Math.log(p) - Math.log(2), 0, 1, true, true));
        } else se = PhmTables.number(row, "se");
        if (!(se > 0) || !Double.isFinite(se)) throw new IOException("Require positive finite SE for " + id);
        double variance = se * se, z = beta / se;
        double r = 0.1 / (0.1 + variance);
        double logBf = (-Math.log1p(0.1 / variance) + z * z * r) / 2;
        if (!Double.isFinite(logBf)) throw new IOException("Unrepresentable log Bayes factor for " + id);
        boolean[] flags = new boolean[columns.size()];
        for (int i = 0; i < flags.length; i++) {
            String val = PhmTables.field(row, columns.get(i));
            if (!val.equals("0") && !val.equals("1")) throw new IOException("Require 0 or 1 for " + columns.get(i) + " on " + id);
            flags[i] = val.equals("1");
        }
        return new Effect(id, rounded(logBf, workflow), flags);
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var summary = PhmTables.input(opts, "gwas");
        var tss = PhmTables.input(opts, "tss");
        var ld = PhmTables.input(opts, "ld");
        var loci = PhmTables.loci(tss.path());
        var order = new HashMap<String,Integer>();
        for (int i = 0; i < loci.size(); i++) order.put(loci.get(i).feature(), i);
        int width = FollowupSupport.integer(opts, "window", 500000, 1, Integer.MAX_VALUE);
        boolean fromP = PhmTables.flag(opts, "se-from-p", false);
        boolean mhc = PhmTables.flag(opts, "exclude-mhc", true);
        String mode = opts.getOrDefault("rounding", "workflow");
        boolean workflow = mode.equals("workflow");
        if (!workflow && !mode.equals("full")) throw new IOException("--rounding requires workflow or full");
        List<String> atac = opts.containsKey("atac-columns") ? List.of(opts.get("atac-columns").split(",", -1)) : List.of();
        var header = new ArrayList<>(List.of("feature","log_bf","log_prior","variant","reference_variant","chrom","pos","gwas_variant"));
        for (String col : atac) {
            if (col.isBlank() || header.contains(col)) throw new IOException("Duplicate or blank accessibility column " + col);
            header.add(col);
        }
        long outputRows = 0, missing = 0, rejected = 0, noRows = 0, excluded = 0;
        try (var gwas = PhmTables.open(summary.path(), "chrom","pos","variant","beta", fromP ? "p" : "se");
             var scores = PhmTables.open(ld.path(), "feature","chrom","pos","variant","ld_score");
             var output = VariantScoreAnalysis.output(out, "associations.tsv", header.toArray(String[]::new));
             var audit = VariantScoreAnalysis.output(out, "coverage.tsv","feature","gwas_rows","reference_rows","below_ld_cutoff","joined_rows","selection")) {
            if (!gwas.getHeaderNames().containsAll(atac)) throw new IOException("Missing requested GWAS accessibility columns");
            var windows = new PhmWindows<>(gwas, row -> effect(row, fromP, atac, workflow));
            Iterator<CSVRecord> rows = scores.iterator();
            CSVRecord next = rows.hasNext() ? rows.next() : null;
            for (int i = 0; i < loci.size(); i++) {
                var site = loci.get(i);
                boolean omit = mhc && site.chrom() == 6 && site.tss() > 28510120 && site.tss() < 33480577;
                if (omit) excluded++;
                var variants = windows.at(site, width);
                var byPos = new HashMap<Integer,List<Effect>>();
                for (var v : variants) byPos.computeIfAbsent(v.pos(), k -> new ArrayList<>()).add(v.value());
                int reference = 0, low = 0, written = 0;
                var usedIds = new HashSet<String>();
                while (next != null) {
                    String feature = PhmTables.field(next, "feature");
                    Integer index = order.get(feature);
                    if (index == null || index < i) throw new IOException("LD has an unknown feature or TSS order at " + feature);
                    if (index > i) break;
                    int c = PhmTables.chrom(PhmTables.field(next,"chrom"));
                    int pos = PhmTables.positive(PhmTables.field(next, "pos"), "pos");
                    if (c != site.chrom() || Math.abs((long) pos - site.tss()) > width)
                        throw new IOException("LD row outside declared cis window at " + feature);
                    double score = PhmTables.number(next, "ld_score");
                    if (workflow) score = new BigDecimal(score).setScale(6, RoundingMode.HALF_EVEN).doubleValue();
                    String referenceId = PhmTables.field(next, "variant");
                    next = rows.hasNext() ? rows.next() : null;
                    reference++;
                    if (score <= 0.001) { low++; continue; }
                    if (omit) continue;
                    List<Effect> matches = byPos.get(pos);
                    if (matches == null) { missing++; continue; }
                    double distance = rounded(((double) Math.abs((long) pos - site.tss()) / width) * -22.91, workflow);
                    double prior = rounded(distance - Math.log(score), workflow);
                    for (Effect e : matches) {
                        Object[] values = new Object[header.size()];
                        String variantId = e.id();
                        int duplicate = 1;
                        while (!usedIds.add(variantId)) variantId = e.id() + "@" + pos + "#" + (++duplicate);
                        values[0] = feature; values[1] = e.logBf(); values[2] = prior; values[3] = variantId;
                        values[4] = referenceId; values[5] = c; values[6] = pos; values[7] = e.id();
                        for (int a = 0; a < atac.size(); a++) values[8 + a] = e.annotations()[a] ? 1 : 0;
                        output.printRecord(values);
                        written++;
                    }
                }
                if (written == 0 && !omit) noRows++;
                rejected += low;
                outputRows += written;
                audit.printRecord(site.feature(), variants.size(), reference, low, written, omit ? "MHC-excluded" : written == 0 ? "no-joined-rows" : "retained");
            }
            if (next != null) throw new IOException("LD includes a feature outside the supplied TSS table or out of order");
        }
        if (fromP) warnings.add("SEs were reconstructed from beta and two-sided P. Check rounded public estimates before interpreting the fit.");
        if (noRows > 0) warnings.add(noRows + " TSS windows had no joined rows. Check coverage.tsv, reference coverage and genome builds.");
        summary.check(); tss.check(); ld.check();
        manifest.put("gwas_sha256",summary.sha256()); manifest.put("tss_sha256",tss.sha256()); manifest.put("ld_sha256",ld.sha256());
        manifest.put("window_each_side_bp",width); manifest.put("prior_variance",0.1); manifest.put("exponential_coefficient",-22.91);
        manifest.put("rounding",mode); manifest.put("se_source",fromP ? "beta and two-sided p" : "supplied");
        manifest.put("exclude_mhc",mhc); manifest.put("excluded_mhc_features",excluded); manifest.put("no_match_ld_rows",missing);
        manifest.put("ld_cutoff_rejected_rows",rejected); manifest.put("output_rows",outputRows);
    }
}
