/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.special.Beta;
import org.apache.commons.math3.util.FastMath;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** ModelSegments single-case heterozygote selection and matched-normal evidence audit. */
final class GatkHets {
    private GatkHets() {}

    static final Set<String> OPTIONS = Set.of("method","out","tumor-counts","normal-counts","ratios",
            "gatk-version","minimum-total-allele-count-case","minimum-total-allele-count-normal",
            "genotyping-base-error-rate","genotyping-homozygous-log-ratio-threshold");

    record Settings(boolean legacy, int caseMin, int normalMin, double error, double threshold) {
        static Settings parse(Map<String,String> o) {
            String version = o.getOrDefault("gatk-version","4.7.0.0");
            boolean legacy = version.equals("4.1.9.0");
            if (!legacy && !version.equals("4.7.0.0"))
                throw new IllegalArgumentException("Choose --gatk-version 4.1.9.0 or 4.7.0.0");
            int c = integer(o,"minimum-total-allele-count-case",0,0,Integer.MAX_VALUE);
            int n = integer(o,"minimum-total-allele-count-normal",30,0,Integer.MAX_VALUE);
            if (!legacy && c > 0 && o.containsKey("normal-counts"))
                throw new IllegalArgumentException("GATK 4.7.0.0 requires a zero case minimum with a matched normal");
            if (!o.containsKey("normal-counts") && o.containsKey("minimum-total-allele-count-normal"))
                throw new IllegalArgumentException("The normal depth minimum requires --normal-counts");
            double e = number(o,"genotyping-base-error-rate",.05);
            if (e < 0 || e > 1) throw new IllegalArgumentException("Use a genotyping base error rate in [0,1]");
            return new Settings(legacy,c,n,e,number(o,"genotyping-homozygous-log-ratio-threshold",-10));
        }
    }

    /** Keep the original floating-point order, even when subtracting near-equal probabilities. */
    static double logRatio(int ref, int alt, double error, boolean legacy) {
        double a = ref + 1.0, b = alt + 1.0;
        double lo = Beta.regularizedBeta(error,a,b);
        double hi = Beta.regularizedBeta(1-error,a,b);
        double tails = (lo + 1.0) - hi, middle = hi - lo;
        return legacy ? FastMath.log(tails) - FastMath.log(middle) : Math.log(tails) - Math.log(middle);
    }

    private static int depth(String[] row) {
        return Integer.parseInt(row[2]) + Integer.parseInt(row[3]);
    }

    private static String fraction(String[] row) {
        if (row == null || depth(row) == 0) return "NA";
        return Double.toString(Double.parseDouble(row[3])/depth(row));
    }

    private static BufferedWriter open(Path dir, String name, GatkCopyTable source) throws IOException {
        var writer = Files.newBufferedWriter(dir.resolve(name));
        try {
            for (String line : source.metadata) writer.write(line+"\n");
            writer.write(GatkCopyTable.COUNTS+"\n");
            return writer;
        } catch (IOException e) {
            writer.close();
            throw e;
        }
    }

    private static void accept(String[] row, BufferedWriter sink, GatkCopyTable original) throws IOException {
        if (original == null) sink.write(String.join("\t",row)+"\n");
        else if (!Arrays.equals(row,original.next()))
            throw original.bad("Native and GATK site counts differ. Check inputs, release and genotyping settings");
    }

    /** Check the actual upstream selection in fitted runs, or emit new standalone GATK tables. */
    static void select(Map<String,String> o, Path dir, Path tumor, Path normal, Path ratios,
                       Map<String,Object> m, List<String> warnings, boolean verify) throws IOException {
        Settings s = Settings.parse(o);
        boolean paired = normal != null;
        String caseFile = "sample.hets.tsv", normalFile = "sample.hets.normal.tsv";
        m.put("genotype_source",paired ? "matched_normal" : "case");
        m.put("genotype_version",s.legacy ? "4.1.9.0" : "4.7.0.0");
        m.put("case_min_depth",s.caseMin);
        m.put("normal_min_depth",s.normalMin);
        m.put("genotyping_base_error_rate",s.error);
        m.put("genotyping_log_ratio_threshold",s.threshold);
        if (!paired && !verify) warnings.add("Tumor-only selection may miss inherited heterozygotes. "
                + "Supply the matched normal for allele-loss review.");
        if (s.error == 0 || s.error >= .5) warnings.add("Degenerate genotyping error rate. "
                + "Check --genotyping-base-error-rate before interpreting results.");
        var reasons = new LinkedHashMap<String,Integer>();
        int sites=0, intervals=0, selected=0, normalSelected=0, different=0, uncovered=0, nonfinite=0;
        try (var t = new GatkCopyTable(tumor,GatkCopyTable.COUNTS);
             var n = paired ? new GatkCopyTable(normal,GatkCopyTable.COUNTS) : null;
             var cr = ratios == null ? null : new GatkCopyTable(ratios,GatkCopyTable.RATIOS);
             var ot = verify ? new GatkCopyTable(dir.resolve(caseFile),GatkCopyTable.COUNTS) : null;
             var on = verify && paired ? new GatkCopyTable(dir.resolve(normalFile),GatkCopyTable.COUNTS) : null;
             var wt = verify ? null : open(dir,caseFile,t);
             var wn = verify || !paired ? null : open(dir,normalFile,n);
             var audit = output(dir,"site-review.tsv","contig","position","ref","case_alt","normal_alt",
                     "case_depth","normal_depth","case_alt_fraction","normal_alt_fraction","in_target",
                     "genotyped_sample","hom_log_ratio","normal_selected","case_selected","decision")) {
            if (cr != null) cr.match(t.contigs,t.sample);
            if (paired) {
                n.match(t.contigs,null);
                if (t.sample.equals(n.sample)) throw n.bad("Use a distinct matched-normal sample ID");
            }
            if (ot != null) ot.match(t.contigs,t.sample);
            if (on != null) on.match(n.contigs,n.sample);
            String[] span = cr == null ? null : cr.next();
            if (cr != null && span == null) throw cr.bad("No denoised ratios");
            for (String[] v; (v=t.next())!=null;) {
                sites++;
                String[] a = paired ? n.next() : null;
                if (paired) {
                    if (a == null || !v[0].equals(a[0]) || t.start != n.start || !v[4].equals(a[4]))
                        throw t.bad("Match tumor and normal positions and reference alleles in dictionary order");
                    if (!a[5].equals(v[5])) different++;
                }
                int rank = t.contigs.get(v[0]).rank();
                while (span != null && (cr.contigs.get(span[0]).rank() < rank ||
                        span[0].equals(v[0]) && cr.end < t.start)) {
                    intervals++;
                    span = cr.next();
                }
                boolean target = cr == null || span != null && span[0].equals(v[0]) && cr.start <= t.start;
                String[] source = paired ? a : v;
                String decision;
                Double score = null;
                boolean keepNormal = false, keepCase = false;
                if (!target) decision = "OUTSIDE_RATIOS";
                else if (depth(source) < (paired ? s.normalMin : s.caseMin))
                    decision = paired ? "NORMAL_DEPTH" : "CASE_DEPTH";
                else {
                    int ref = Integer.parseInt(source[2]), alt = Integer.parseInt(source[3]);
                    if (Math.max(ref,alt) == Integer.MAX_VALUE) throw t.bad("GATK beta shape overflows at this depth");
                    score = logRatio(ref,alt,s.error,s.legacy);
                    if (!Double.isFinite(score)) nonfinite++;
                    if (Double.isNaN(score)) decision = "UNDEFINED_LOG_RATIO";
                    else if (score >= s.threshold) decision = "NOT_HET";
                    else {
                        if (paired) {
                            accept(a,wn,on);
                            normalSelected++;
                            keepNormal = true;
                        }
                        if (depth(v) < s.caseMin) decision = "CASE_DEPTH";
                        else {
                            accept(v,wt,ot);
                            selected++;
                            keepCase = true;
                            if (depth(v) == 0) uncovered++;
                            decision = depth(v) == 0 ? "SELECTED_ZERO_DEPTH" : "SELECTED";
                        }
                    }
                }
                reasons.merge(decision,1,Integer::sum);
                audit.printRecord(v[0],t.start,v[4],v[5],paired ? a[5] : "NA",depth(v),
                        paired ? depth(a) : "NA",fraction(v),fraction(a),target,
                        paired ? "normal" : "case",score == null ? "NA" : score.toString(),
                        paired ? keepNormal : "NA",keepCase,decision);
            }
            if (sites == 0 || paired && n.next() != null) throw t.bad("Empty or unmatched count sites");
            if (ot != null && ot.next() != null || on != null && on.next() != null)
                throw new IOException("Extra sites in original GATK output. Check inputs and release");
            // Validate trailing intervals too, even when all remaining sites were filtered out.
            while (span != null) {
                intervals++;
                span = cr.next();
            }
        }
        m.put("input_count_sites",sites);
        m.put("input_intervals",intervals);
        m.put("different_observed_alt",different);
        m.put("verified_upstream_hets",verify);
        m.put("case_hets",selected);
        if (paired) m.put("normal_hets",normalSelected);
        m.put("site_decisions",reasons);
        try (var summary = output(dir,"site-summary.tsv","input_sites","case_selected","normal_selected",
                "zero_case_depth_selected","different_observed_alt","nonfinite_scores","status")) {
            summary.printRecord(sites,selected,paired ? normalSelected : "NA",uncovered,different,nonfinite,
                    selected == uncovered ? "NO_RESULT" : "OK");
        }
        if (different > 0 && !verify) warnings.add(different+" sites have different observed alternate bases. "
                + "Inspect both pileups. Fractions refer to each sample's own observed alternate base.");
        if (nonfinite > 0) warnings.add(nonfinite+" nonfinite log ratios. Check site-review.tsv for numerical "
                + "saturation and undefined values. The strict GATK comparison is preserved.");
        if (uncovered > 0) warnings.add(uncovered+" retained sites have zero case depth. "
                + "Missing allele fractions cannot show allele loss.");
        if (paired && normalSelected != selected) warnings.add("Case depth removed sites from the paired export. "
                + "Join counts by coordinate, never by row number.");
        if (selected == uncovered) warnings.add("NO_RESULT. No selected case sites have read support. "
                + "Review depth, targeted intervals and the matched normal.");
        warnings.add("Selected sites are evidence for review only. No LOH call is made. "
                + "Check coverage, matching, purity, ploidy and copy-ratio evidence.");
    }
}
