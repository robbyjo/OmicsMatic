/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.IsafeInputs.*;

final class IsafeNative {
    private IsafeNative() {}
    static final Set<String> OPTIONS = Set.of("out","hap","vcf","region","chrom","center","control-vcf","case-samples",
            "control-samples","ancestral-fasta","control-rate","force-random","seed","mode","min-sites","min-span",
            "window","step","top-k","max-rank","max-freq","max-gap","ignore-gaps","output-psi","lead-ld","lead-pos");

    static void run(Map<String,String> o, Path dir, Map<String,Object> m, List<String> warnings) throws Exception {
        if (o.containsKey("hap") == o.containsKey("vcf")) throw new IOException("Supply exactly one --hap or --vcf");
        Region region = region(o);
        if (region != null) {
            m.put("chromosome",region.chromosome()); m.put("region_start",region.start()); m.put("region_end",region.end());
        }
        List<Site> input;
        if (o.containsKey("hap")) {
            for (String key : List.of("control-vcf","case-samples","control-samples","ancestral-fasta","control-rate","force-random","seed"))
                if (o.containsKey(key)) throw new IOException("--" + key + " requires VCF input");
            input = hap(input(o,"hap",m),region);
        } else {
            input = IsafeVcf.load(o,region,m,warnings);
        }
        if (input.isEmpty()) throw new IOException("No eligible markers. Check chromosome spelling, interval and case/control allele matching");
        int span = input.get(input.size() - 1).position() - input.get(0).position();
        if (span > 6_000_000) throw new IOException("Select a region spanning at most 6000000 bp");
        int window = positive(o.getOrDefault("window","300"),"window size");
        int step = positive(o.getOrDefault("step","150"),"step size");
        int minSites = positive(o.getOrDefault("min-sites","1000"),"minimum site count");
        int minSpan = Integer.parseInt(o.getOrDefault("min-span","200000"));
        int maxGap = Integer.parseInt(o.getOrDefault("max-gap","10000"));
        if (minSites < window || window < step || minSpan < 0 || maxGap < 0)
            throw new IOException("Require min-sites >= window >= step and nonnegative min-span and max-gap");
        int gaps = 0;
        for (int i = 1; i < input.size(); i++)
            if (input.get(i).position() - input.get(i - 1).position() > maxGap) gaps++;
        if (gaps > 0) {
            if (!flag(o,"ignore-gaps")) throw new IOException(gaps + " gaps exceed --max-gap. Review these gaps before setting --ignore-gaps true");
            warnings.add(gaps + " gaps exceeded " + maxGap + " bp and were explicitly allowed.");
        }
        List<Site> sites = input.stream().filter(s -> {
            int n = ones(s.alleles());
            return n > 0 && n < s.alleles().length;
        }).toList();
        m.put("input_records",input.size()); m.put("span_bp",span); m.put("gaps",gaps);
        m.put("polymorphic_records",sites.size()); m.put("haplotypes",input.get(0).alleles().length);
        if (sites.size() <= 1) throw new IOException("At least two polymorphic sites are required");
        if (sites.size() <= 100) warnings.add("Only " + sites.size() + " polymorphic variants were observed in this region.");
        String mode = o.getOrDefault("mode","isafe");
        byte[][] alleles = sites.stream().map(Site::alleles).toArray(byte[][]::new);
        var scored = new LinkedHashMap<Integer,Double>();
        switch (mode) {
            case "safe" -> {
                if (flag(o,"output-psi")) warnings.add("Whole-region SAFE writes scores only. Psi is available in integrated iSAFE mode.");
                try (var table = VariantScoreAnalysis.output(dir,"scores.tsv","POS","SAFE","DAF","phi","kappa")) {
                    for (var row : IsafeScore.safe(alleles)) {
                        scored.put(row.marker(),row.score());
                        table.printRecord(sites.get(row.marker()).position(),cell(row.score()),row.frequency(),row.phi(),row.kappa());
                    }
                }
            }
            case "isafe" -> {
                if (sites.size() < minSites || span < minSpan)
                    throw new IOException("Region has " + sites.size() + " polymorphic sites and spans " + span
                            + " bp. Use a larger region or request the whole-region SAFE method with --mode safe");
                int top = Integer.parseInt(o.getOrDefault("top-k","1"));
                int maxRank = Integer.parseInt(o.getOrDefault("max-rank","15"));
                double frequency = Double.parseDouble(o.getOrDefault("max-freq","0.95"));
                var result = IsafeScore.integrated(alleles,window,step,top,maxRank,frequency);
                try (var table = VariantScoreAnalysis.output(dir,"scores.tsv","POS","iSAFE","DAF")) {
                    for (var row : result.rows()) {
                        scored.put(row.marker(),row.score());
                        table.printRecord(sites.get(row.marker()).position(),cell(row.score()),row.frequency());
                    }
                }
                if (flag(o,"output-psi")) writePsi(dir,sites,result);
                if (result.zeroWeight()) warnings.add("The integrated window weights sum to zero. Undefined scores are blank.");
                m.put("windows",result.weights().length); m.put("leaders",result.leaders().length);
            }
            default -> throw new IOException("Use --mode isafe or --mode safe");
        }
        m.put("mode",mode); m.put("scored_records",scored.size());
        m.put("finite_scores",scored.values().stream().filter(Double::isFinite).count());
        if (o.containsKey("center")) {
            int center = Integer.parseInt(o.get("center"));
            m.put("center",center);
            m.put("center_in_input",input.stream().anyMatch(s -> s.position() == center));
            boolean ranked = scored.keySet().stream().anyMatch(i -> sites.get(i).position() == center);
            m.put("center_in_scores",ranked);
            if (!ranked) warnings.add("The centered region was scored. No candidate score was emitted at " + center + ".");
        }
        if (flag(o,"lead-ld") || o.containsKey("lead-pos")) writeLd(o,dir,sites,scored,m,warnings);
    }
    static Object cell(double value) { return Double.isNaN(value) ? "" : value; }

    private static void writePsi(Path dir,List<Site> sites,IsafeScore.Integrated result) throws IOException {
        String[] header = new String[result.weights().length + 1];
        header[0] = "#POS";
        for (int j = 1; j < header.length; j++) header[j] = "w" + j;
        try (var table = VariantScoreAnalysis.output(dir,"psi.tsv",header)) {
            for (int i = 0; i < result.leaders().length; i++) {
                Object[] fields = new Object[header.length];
                fields[0] = sites.get(result.leaders()[i]).position();
                for (int j = 1; j < fields.length; j++) fields[j] = cell(result.psi()[i][j - 1]);
                table.printRecord(fields);
            }
        }
    }
    private static void writeLd(Map<String,String> o, Path dir, List<Site> sites, Map<Integer,Double> scored,
                                Map<String,Object> manifest, List<String> warnings) throws IOException {
        int lead = -1;
        if (o.containsKey("lead-pos")) {
            int pos = positive(o.get("lead-pos"),"LD anchor");
            for (int i = 0; i < sites.size(); i++) {
                if (sites.get(i).position() != pos) continue;
                if (lead >= 0) throw new IOException("Multiple polymorphic records at --lead-pos " + pos + ". Select a unique anchor");
                lead = i;
            }
        } else {
            double best = Double.NEGATIVE_INFINITY;
            for (var e : scored.entrySet())
                if (Double.isFinite(e.getValue()) && (e.getValue() > best || (e.getValue() == best && e.getKey() < lead))) {
                    lead = e.getKey(); best = e.getValue();
                }
        }
        if (lead < 0) {
            warnings.add("LD skipped. Supply --lead-pos at a uniquely observed polymorphic marker.");
            return;
        }
        Site anchor = sites.get(lead);
        manifest.put("ld_anchor",anchor.position());
        try (var table = VariantScoreAnalysis.output(dir,"lead-ld.tsv","POS","DAF","r2","lead_pos")) {
            for (Site site : sites) {
                byte[] x = site.alleles(), y = anchor.alleles();
                double a = ones(x), b = ones(y), n = x.length, both = 0;
                for (int j = 0; j < x.length; j++) both += x[j] * y[j];
                double delta = n * both - a * b;
                table.printRecord(site.position(),a / n,delta * delta / (a * (n-a) * b * (n-b)),anchor.position());
            }
        }
    }
}
