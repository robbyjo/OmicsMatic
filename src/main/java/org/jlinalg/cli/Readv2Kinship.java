/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.plot.Readv2Plot;

final class Readv2Kinship {
    private Readv2Kinship() {}
    private record Pair(Readv2Panel.Sample first, Readv2Panel.Sample second, String key,
                        double raw, long overlap, int weight) {}
    private record Options(String method, double supplied, int window, boolean windowBased, boolean twoPow) {}

    private static Options settings(Map<String,String> opts, List<String> warnings) {
        String method = opts.getOrDefault("norm-method", "median");
        if (!Set.of("median","mean","max","value").contains(method)) {
            warnings.add("Unrecognized --norm-method. READv2 uses median normalization in this case.");
            method = "median";
        }
        double supplied = Double.parseDouble(opts.getOrDefault("norm-value", "0"));
        if (!Double.isFinite(supplied)) throw new IllegalArgumentException("Supply a finite --norm-value");
        if (supplied != 0) method = "value";
        if (method.equals("value") && supplied <= 0) throw new IllegalArgumentException("Value normalization requires a positive --norm-value");
        return new Options(method, supplied, FollowupSupport.integer(opts,"window-size",5000000,1,Integer.MAX_VALUE),
                FollowupSupport.bool(opts,"window-est",false), FollowupSupport.bool(opts,"2pow",false));
    }
    private static double normalization(Options options, List<Pair> pairs) {
        if (options.method.equals("value")) return options.supplied;
        var ordered = new ArrayList<>(pairs);
        ordered.sort(Comparator.comparingDouble(Pair::raw));
        if (options.method.equals("max")) return ordered.get(ordered.size()-1).raw;
        long weight = 0;
        for (Pair pair : ordered) weight += pair.weight;
        if (options.method.equals("mean")) {
            double sum = 0, correction = 0;
            for (Pair pair : ordered) {
                double y = pair.raw * pair.weight - correction, t = sum + y;
                correction = (t - sum) - y;
                sum = t;
            }
            return sum / weight;
        }
        long first = (weight - 1) / 2, second = weight / 2, count = 0;
        double low = Double.NaN;
        for (Pair pair : ordered) {
            count += pair.weight;
            if (count > first && Double.isNaN(low)) low = pair.raw;
            if (count > second) return (low + pair.raw) / 2;
        }
        throw new IllegalStateException("No eligible pair for normalization");
    }
    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Options options = settings(opts, warnings);
        String prefix = FollowupSupport.required(opts,"bfile");
        var input = new LinkedHashMap<String,Path>();
        for (String suffix : List.of("bed","bim","fam")) {
            Path path = Path.of(prefix + "." + suffix);
            if (!Files.isRegularFile(path)) throw new NoSuchFileException("Missing PLINK input " + path);
            input.put(suffix, path);
            manifest.put(suffix + "_sha256", FollowupSupport.hash(path));
        }
        var panel = Readv2Panel.open(input.get("bed"), input.get("bim"), input.get("fam"), warnings);
        var windows = panel.windows(options.window);
        var subtypeWindows = options.window == 20000000 ? windows : panel.windows(20000000);
        var pairs = new ArrayList<Pair>();
        var keys = new HashSet<String>();
        int absent = 0, heterozygous = 0, identical = 0;
        try (var notes = VariantScoreAnalysis.output(dir,"pair-diagnostics.tsv","PairIndividuals","observation")) {
            for (int i = 0; i < panel.samples.size(); i++) {
                var a = panel.samples.get(i);
                for (int j = i+1; j < panel.samples.size(); j++) {
                    var b = panel.samples.get(j);
                    String key = a.id + "," + b.id;
                    if (!keys.add(key)) throw new IOException("IID punctuation creates an ambiguous pair identifier: " + key);
                    if (a.hasHeterozygote || b.hasHeterozygote) {
                        heterozygous++;
                        notes.printRecord(key,"heterozygote_present");
                    }
                    long overlap;
                    double raw;
                    int weight = 1;
                    if (options.windowBased) {
                        var blocks = Readv2Statistics.blocks(a,b,windows);
                        overlap = blocks.overlap();
                        weight = blocks.p0().length;
                        raw = Readv2Statistics.mean(blocks.p0());
                    } else {
                        var counts = a.compare(b, 0, panel.positions.length);
                        overlap = counts.overlapping();
                        raw = counts.p0();
                    }
                    if (overlap == 0) {
                        absent++;
                        notes.printRecord(key,"no_overlapping_calls");
                        continue;
                    }
                    if (options.windowBased && weight < 2)
                        throw new IOException("Pair " + key + " has fewer than two covered windows. Window-based SE is undefined. Review the overlap or choose a smaller window");
                    if (raw == 0) {
                        identical++;
                        notes.printRecord(key,"zero_mismatch_check_duplicates");
                    }
                    pairs.add(new Pair(a,b,key,raw,overlap,weight));
                }
            }
        }
        if (pairs.isEmpty()) throw new IOException("No pair has overlapping genotypes. Check the panel before estimating relatedness");
        double norm = normalization(options, pairs);
        if (norm == 0) throw new IOException("Normalization value is zero. Check duplicate samples or supply an independently justified positive --norm-value");
        if (options.method.equals("median") && panel.famRows < 4)
            warnings.add("Median normalization can be unreliable with fewer than four individuals. Consider a comparable unrelated reference population.");
        if (absent > 0) warnings.add(absent + " pairs had no shared genotypes and were omitted. See pair-diagnostics.tsv.");
        if (heterozygous > 0) warnings.add(heterozygous + " pairs include heterozygous calls. Each shared site with a heterozygote counts as half a mismatch. See pair-diagnostics.tsv.");
        if (identical > 0) warnings.add(identical + " pairs have zero raw mismatch. Check sample identity in pair-diagnostics.tsv.");
        warnings.add("READ2.py 2.1.1 centers the column labelled KinshipCoefficient_95percCI[min,max] on normalized P0. For an interval on kinship, transform [low, high] to [1-high, 1-low].");
        pairs.sort(Comparator.comparing(Pair::key));
        var plot = new ArrayList<Readv2Plot.Point>();
        long possible = (long)panel.samples.size() * (panel.samples.size()-1) / 2;
        int zeroSe = 0;
        try (var means = VariantScoreAnalysis.output(dir, "meansP0_AncientDNA_normalized_READv2", "PairIndividuals","Norm2AlleleDiff",
                      "StError_2Allele_Norm","Nonnormalized_P0","Nonnormalized_P0_serr","OverlapNSNPs");
             var results = VariantScoreAnalysis.output(dir,"Read_Results.tsv","PairIndividuals","Rel","Zup","Zdown","P0_mean","Nonnormalized_P0",
                      "Nonnormalized_P0_serr","1st_Type","Perc_Win_1stdeg_P0","OverlapNSNPs","NSNPsXNorm","KinshipCoefficient","KinshipCoefficient_95percCI[min,max]")) {
            for (Pair pair : pairs) {
                var blocks = Readv2Statistics.blocks(pair.first,pair.second,windows);
                var scaled = Readv2Statistics.normalized(blocks.p0(),norm);
                double p0 = options.windowBased ? Readv2Statistics.mean(scaled) : pair.raw / norm;
                double se = options.windowBased ? Readv2Statistics.windowSe(scaled) : Readv2Statistics.jackknife(scaled);
                if (se == 0) zeroSe++;
                double[] subtype = windows == subtypeWindows ? blocks.p0() : Readv2Statistics.blocks(pair.first,pair.second,subtypeWindows).p0();
                var call = Readv2Subtype.classify(p0,se,pair.overlap,norm,subtype,options.twoPow);
                means.printRecord(pair.key,p0,se,pair.raw,se*norm,pair.overlap);
                results.printRecord(pair.key,call.relationship(),call.zUp(),call.zDown(),p0,pair.raw,se*norm,
                        call.subtype(),call.outside(),pair.overlap,call.effective(),call.kinship(),call.interval());
                if (possible <= 1000) plot.add(new Readv2Plot.Point(pair.key,pair.raw,se*norm));
            }
        }
        if (!plot.isEmpty()) Readv2Plot.save(dir.resolve("READ.pdf"),plot,Readv2Subtype.plotThresholds(norm,options.twoPow));
        if (zeroSe > 0) warnings.add(zeroSe + " pairs have zero standard error. Threshold Z scores can be infinite or undefined. Check the number and variation of covered windows.");
        manifest.put("source_release","READ2.py tag 2.1.1");
        manifest.put("samples",panel.samples.size());
        manifest.put("markers",panel.positions.length);
        manifest.put("pairs_tested",possible);
        manifest.put("pairs_reported",pairs.size());
        manifest.put("without_overlap",absent);
        manifest.put("normalization_method",options.method);
        manifest.put("normalization_value",norm);
        manifest.put("window_est",options.windowBased);
        manifest.put("window_size",options.window);
        manifest.put("window_count",windows.ends().length);
        manifest.put("subtype_window_count",subtypeWindows.ends().length);
        manifest.put("alternative_thresholds",options.twoPow);
        manifest.put("plot_written",!plot.isEmpty());
        for (var e : input.entrySet())
            if (!FollowupSupport.hash(e.getValue()).equals(manifest.get(e.getKey() + "_sha256")))
                throw new IOException("PLINK input changed during the analysis: " + e.getValue());
    }
}
