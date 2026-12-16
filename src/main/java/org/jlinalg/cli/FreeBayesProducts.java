/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.variantcontext.*;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.Collectors;

final class FreeBayesProducts {
    private FreeBayesProducts() {}

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        String usage = switch (op) {
            case "allele-table" -> "--vcf calls.vcf [--sample ID] [--panel phased.vcf --panel-sample ID] [--heterozygous all|call|panel]";
            case "baf" -> "--vcf calls.vcf --panel gnomad.vcf.gz --denominator allele-support|depth --bounds inclusive|exclusive [--sample ID]";
            default -> "--vcf calls.vcf --frequency-source read-support|called-alleles|info-af --bounds inclusive|exclusive";
        };
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println("freebayes " + op + " " + usage + " --out NEW_DIRECTORY");
            return 0;
        }
        try {
            var allowed = new HashSet<>(List.of("vcf", "out"));
            switch (op) {
                case "allele-table" -> allowed.addAll(List.of("sample", "panel", "panel-sample", "heterozygous"));
                case "baf" -> allowed.addAll(List.of("sample", "panel", "denominator", "bounds"));
                default -> allowed.addAll(List.of("frequency-source", "bounds"));
            }
            var options = FollowupSupport.options(args, allowed);
            return VariantScoreAnalysis.execute("FreeBayes", op, options, out, err, (dir, manifest, warnings) -> {
                try (var calls = new VCFFileReader(FreeBayesPanel.input(options, "vcf"), false)) {
                    if (op.equals("par-filter")) {
                        FreeBayesParFilter.filter(calls, options, dir, manifest, warnings);
                    } else {
                        samples(op, calls, options, dir, manifest, warnings);
                    }
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See freebayes " + op + " --help.");
            return 2;
        }
    }

    static String choice(Map<String,String> options, String key, String... choices) {
        String value = FollowupSupport.required(options, key);
        if (!Arrays.asList(choices).contains(value))
            throw new IllegalArgumentException("--" + key + " requires one of " + String.join(", ", choices));
        return value;
    }

    static boolean within(double value, double low, double high, boolean inclusive) {
        return inclusive ? value >= low && value <= high : value > low && value < high;
    }

    static Object present(double value) { return Double.isFinite(value) ? value : "."; }
    static Object present(long value) { return value >= 0 ? value : "."; }
    static double ratio(long numerator, long denominator) {
        return numerator < 0 || denominator <= 0 ? Double.NaN : (double)numerator / denominator;
    }

    static long count(Object raw) {
        if (raw == null || raw.toString().equals(".")) return -1;
        long value = Integer.parseInt(raw.toString());
        if (value < 0) throw new IllegalArgumentException("Negative VCF count " + value);
        return value;
    }

    private record Depths(long ro, long[] ao, long dp, long total) {
        static Depths read(VariantContext v, Genotype g) {
            int n = v.getAlternateAlleles().size();
            long[] ao = new long[n];
            Arrays.fill(ao, -1);
            Object raw = g.getExtendedAttribute("AO");
            if (raw != null && !raw.toString().equals(".") && n > 0) {
                List<?> fields = raw instanceof List<?> list ? list : Arrays.asList(raw.toString().split(",", -1));
                if (fields.size() != n) throw new IllegalArgumentException("FORMAT/AO cardinality at " + v.getContig() + ":" + v.getStart());
                for (int i=0; i<n; i++) ao[i] = count(fields.get(i));
            }
            long ro = count(g.getExtendedAttribute("RO"));
            long total = ro;
            for (long a : ao) total = total < 0 || a < 0 ? -1 : total + a;
            return new Depths(ro, ao, g.hasDP() ? g.getDP() : -1, total);
        }
    }

    private static String gt(VariantContext v, Genotype g) {
        if (g == null || g.getPloidy() == 0) return ".";
        return g.getAlleles().stream().map(a -> a.isNoCall() ? "." : Integer.toString(v.getAlleleIndex(a)))
                .collect(Collectors.joining(g.isPhased() ? "|" : "/"));
    }

    private static boolean het(Genotype g, Allele alt) {
        return g != null && g.isHet() && g.getAlleles().stream().noneMatch(Allele::isNoCall) && g.getAlleles().contains(alt);
    }

    private static void samples(String op, VCFFileReader calls, Map<String,String> opts, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws Exception {
        List<String> samples = calls.getFileHeader().getGenotypeSamples();
        String selected = opts.get("sample");
        if (selected != null && !samples.contains(selected))
            throw new IllegalArgumentException("Sample absent from call VCF: " + selected);
        if (selected != null) samples = List.of(selected);
        if (samples.isEmpty()) throw new IllegalArgumentException("Call VCF needs per-sample FORMAT columns");
        boolean baf = op.equals("baf");
        String denominator = baf ? choice(opts, "denominator", "depth", "allele-support") : "";
        boolean inclusive = baf && choice(opts, "bounds", "inclusive", "exclusive").equals("inclusive");
        String het = opts.containsKey("heterozygous") ? choice(opts, "heterozygous", "all", "call", "panel") : "all";
        String panelSample = opts.get("panel-sample");
        if ((het.equals("panel") || panelSample != null) && !opts.containsKey("panel"))
            throw new IllegalArgumentException("Panel genotype selection requires --panel");
        if (panelSample != null && samples.size() != 1)
            throw new IllegalArgumentException("Select one call --sample when overriding --panel-sample");
        if (baf) warnings.add("P202 prints homozygous reference for both frequency tails. The paper_band column preserves that wording. FreeBayes GT is reported independently. The BAF denominator and endpoint conventions are user-selected.");
        long records = 0, rows = 0, passed = 0, panelMatches = 0;
        try (var panel = baf || opts.containsKey("panel") ? new FreeBayesPanel(FreeBayesPanel.input(opts, "panel")) : null;
             var table = baf
                    ? VariantScoreAnalysis.output(dir, "baf.tsv", "CHROM","POS","REF","ALT","sample","GT","RO","AO","DP","BAF","paper_band","panel_match","decision")
                    : VariantScoreAnalysis.output(dir, "allele-table.tsv", "CHROM","POS","REF","ALT","alt_index","sample","GT","panel_GT","RO","AO","DP","AO_over_all_support","AO_over_pair_support","AO_over_DP");
             var it = calls.iterator()) {
            if (panel != null && !baf) for (String sample : samples) panel.requireSample(panelSample == null ? sample : panelSample);
            while (it.hasNext()) {
                VariantContext v = it.next();
                records++;
                VariantContext other = panel == null ? null : panel.match(v);
                if (other != null) panelMatches++;
                for (String sample : samples) {
                    Genotype g = v.getGenotype(sample);
                    Depths d = Depths.read(v, g);
                    if (baf) {
                        boolean biallelic = biallelicSnp(v);
                        long ao = biallelic ? d.ao[0] : -1;
                        double f = ratio(ao, denominator.equals("depth") ? d.dp : d.total);
                        if (f > 1) throw new IllegalArgumentException("AO exceeds denominator at " + v.getContig() + ":" + v.getStart());
                        String band = !Double.isFinite(f) ? "." : f < .05 || f > .95 ? "homozygous_reference"
                                : within(f,.2,.8,inclusive) ? "heterozygous" : "unspecified";
                        String decision;
                        if (!biallelic) decision = "not_biallelic_snp";
                        else if (!autosome(v.getContig())) decision = "not_autosomal";
                        else if (other == null) decision = "absent_from_panel";
                        else if (!panelBiallelic(other)) decision = "multiallelic_panel_site";
                        else if (d.dp < 0) decision = "missing_depth";
                        else if (d.dp <= 20) decision = "depth_at_most_20";
                        else if (!Double.isFinite(f)) decision = "missing_fraction";
                        else decision = within(f,.05,.95,inclusive) ? "pass" : "frequency_outside_range";
                        if (decision.equals("pass")) passed++;
                        table.printRecord(v.getContig(),v.getStart(),v.getReference().getDisplayString(),alts(v),sample,gt(v,g),
                                present(d.ro),present(ao),present(d.dp),present(f),band,other != null,decision);
                        rows++;
                    } else {
                        Genotype pg = other == null ? null : other.getGenotype(panelSample == null ? sample : panelSample);
                        for (int i=0; i<Math.max(1,d.ao.length); i++) {
                            Allele alt = d.ao.length == 0 ? Allele.NO_CALL : v.getAlternateAllele(i);
                            if ((het.equals("call") && !het(g, alt)) || (het.equals("panel") && !het(pg, alt))) continue;
                            long a = d.ao.length == 0 ? -1 : d.ao[i];
                            table.printRecord(v.getContig(),v.getStart(),v.getReference().getDisplayString(),alt.isNoCall() ? "." : alt.getDisplayString(),
                                    d.ao.length == 0 ? "." : i+1,sample,gt(v,g),gt(other,pg),present(d.ro),present(a),present(d.dp),
                                    present(ratio(a,d.total)),present(ratio(a,d.ro < 0 ? -1 : d.ro+a)),present(ratio(a,d.dp)));
                            rows++;
                        }
                    }
                }
            }
        }
        manifest.put("input_records", records);
        manifest.put("output_rows", rows);
        if (baf || opts.containsKey("panel")) manifest.put("exact_panel_records", panelMatches);
        if (baf) manifest.put("passing_sample_records", passed);
        if (rows == 0 || (baf && passed == 0)) warnings.add("No eligible sample observations. Check assembly, contig names, allele representation, sample selection and thresholds.");
    }

    static String alts(VariantContext v) {
        return v.getAlternateAlleles().isEmpty() ? "." : v.getAlternateAlleles().stream()
                .map(Allele::getDisplayString).collect(Collectors.joining(","));
    }

    private static boolean panelBiallelic(VariantContext v) {
        var counts = v.getAttributeAsList("n_alt_alleles");
        if (counts.isEmpty()) return true;  // Unsplit, biallelic sites-only VCF.
        return counts.size() == 1 && count(counts.get(0)) == 1;
    }

    static boolean biallelicSnp(VariantContext v) {
        return v.isBiallelic() && base(v.getReference()) && base(v.getAlternateAllele(0));
    }

    private static boolean base(Allele a) { return a.length() == 1 && "ACGT".indexOf(a.getDisplayString()) >= 0; }

    private static boolean autosome(String contig) {
        String c = contig.startsWith("chr") ? contig.substring(3) : contig;
        return c.matches("[1-9]|1[0-9]|2[0-2]");
    }
}
