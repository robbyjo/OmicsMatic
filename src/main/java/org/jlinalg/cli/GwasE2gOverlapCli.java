/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import static org.jlinalg.cli.GwasE2gMetrics.*;

final class GwasE2gOverlapCli {
    private GwasE2gOverlapCli() { }

    static final String HELP = """
        gwas-e2g-benchmark overlap --variants MERGED.tsv --samples SAMPLES.tsv --background-count N --method NAME --out NEW_DIR
        gwas-e2g-benchmark curve   --variants MERGED.tsv --samples SAMPLES.tsv --background-count N --method NAME --thresholds SPAN.tsv --biosample NAME --out NEW_DIR
        gwas-e2g-benchmark pool    --type overlap|curve|link|baseline --input SELECTED_STRATA.tsv --out NEW_DIR
        Options: --alpha 0.05 (all modes); --trait-groups COMMA_SEPARATED_NAMES (overlap/curve).
        Variant input has chr,start,end,trait. Fixed samples list biosample,overlaps,bpEnhancers,nCommonVariantsOverlappingEnhancers,biosampleGroup.
        Curve samples list biosample,overlaps,backgroundOverlaps. Span has a threshold column. Use original thresholded intersections for overlap.
        Paths in samples are resolved relative to the manifest. Overlaps have varChr,varStart,varEnd,trait; curves also require predScore.
        Background overlaps for curves have varChr,varStart,varEnd,predScore. The denominator is the source background count.
        Pool takes per-stratum counts for one comparison. Include each intended observation with its original multiplicity.
        See docs/literature/gwas-e2g-benchmarking/WORKFLOW.md for schemas, grouping and source-data warnings.
        """;

    private record Site(String chr, long start, long end) { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        String mode = args[0];
        var allowed = new HashSet<>(Set.of("out", "alpha"));
        if (mode.equals("pool")) allowed.addAll(Set.of("input", "type"));
        else {
            allowed.addAll(Set.of("variants", "samples", "background-count", "method", "trait-groups"));
            if (mode.equals("curve")) allowed.addAll(Set.of("thresholds", "biosample"));
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            double alpha = FollowupSupport.number(opts, "alpha", 0.05);
            if (!(alpha > 0 && alpha < 1)) throw new IllegalArgumentException("--alpha must be between zero and one");
            double z = Normal.quantile(alpha / 2, 0, 1, false, false);
            int[] status = {0};
            FollowupSupport.transaction(opts, "gwas-e2g-" + mode, (stage, manifest) -> {
                manifest.put("upstream_commit", "c43bee694c6abfa1cf54477fc433ba8e370ded18");
                try {
                    Path target = stage.resolve("results.tsv");
                    if (mode.equals("pool")) GwasE2gPool.write(opts, z, target);
                    else calculate(opts, mode.equals("curve"), z, target);
                    manifest.put("analysis_status", "completed");
                } catch (IOException | IllegalArgumentException | ArithmeticException problem) {
                    Files.deleteIfExists(stage.resolve("results.tsv"));
                    boolean missing = problem instanceof NoSuchFileException || problem instanceof AccessDeniedException;
                    status[0] = missing ? 3 : 2;
                    String action = missing ? "SKIP3. Supply the missing or unreadable input"
                            : "FAIL2. Check the input columns, counts and command options";
                    String warning = action + ", then retry in a fresh output directory. " + problem.getMessage();
                    Files.writeString(stage.resolve("WARNINGS.md"), warning + "\n");
                    manifest.put("analysis_status", missing ? "skipped" : "failed");
                    err.println(warning);
                }
            });
            if (status[0] == 0) out.println("GWAS E2G " + mode + " results: " + opts.get("out"));
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". Check --help and choose a new writable output directory.");
            return 2;
        }
    }

    private static void calculate(Map<String,String> opts, boolean curve, double z, Path target) throws IOException {
        Path sampleFile = Path.of(FollowupSupport.required(opts, "samples")).toAbsolutePath();
        Path variantsFile = Path.of(FollowupSupport.required(opts, "variants"));
        String method = FollowupSupport.required(opts, "method");
        long background = count(FollowupSupport.required(opts, "background-count"), "background-count");
        if (background == 0) throw new IllegalArgumentException("Supply a positive background-count");
        Set<String> traitGroups = new HashSet<>(Arrays.asList(opts.getOrDefault("trait-groups", "").split(",")));
        Map<String,Set<Site>> variants = new HashMap<>();
        try (var t = new GwasE2gTsv(variantsFile, "trait", "chr", "start", "end")) {
            while (t.next()) variants.computeIfAbsent(t.get("trait"), unused -> new HashSet<>()).add(site(t, false));
        }
        var rows = new ArrayList<Map<String,String>>();
        var samplesSeen = new HashSet<String>();
        boolean observedIntersectionRow = false;
        var scores = new TreeMap<String,Map<Site,Double>>();
        var backgroundScores = new HashMap<Site,Double>();
        String[] columns = curve ? new String[]{"biosample","overlaps","backgroundOverlaps"}
                : new String[]{"biosample","overlaps","bpEnhancers",COMMON,"biosampleGroup"};
        try (var manifest = new GwasE2gTsv(sampleFile, columns)) {
            while (manifest.next()) {
                String sample = manifest.get("biosample");
                if (sample.isBlank() || !samplesSeen.add(sample)) throw new IllegalArgumentException("Repeated or empty biosample: " + sample);
                Path overlaps = sampleFile.resolveSibling(manifest.get("overlaps"));
                observedIntersectionRow |= readHits(overlaps, variants, scores, curve);
                if (curve) {
                    Path file = sampleFile.resolveSibling(manifest.get("backgroundOverlaps"));
                    try (var t = new GwasE2gTsv(file, "varChr","varStart","varEnd","predScore")) {
                        while (t.next()) {
                            double s = score(t.get("predScore"));
                            if (!Double.isNaN(s)) backgroundScores.merge(site(t, true), s, Math::max);
                        }
                    }
                } else {
                    long bp = count(manifest.get("bpEnhancers"), "bpEnhancers");
                    long common = count(manifest.get(COMMON), COMMON);
                    if (common > background) throw new IllegalArgumentException("Background overlap exceeds total for " + sample);
                    String isGroup = bool(manifest.get("biosampleGroup"));
                    for (var entry : scores.entrySet()) {
                        var r = row(entry.getKey(), sample, method, isGroup, traitGroups);
                        r.put("bpEnhancers", Long.toString(bp));
                        overlap(r, entry.getValue().size(), variants.get(entry.getKey()).size(), common, background, z);
                        rows.add(r);
                    }
                    scores.clear();
                }
            }
        }
        if (samplesSeen.isEmpty()) throw new IllegalArgumentException("The sample manifest contains no biosamples");
        // fread type-infers a header-only trait as logical; the original left_join then fails.
        if (!observedIntersectionRow && !variants.isEmpty()) {
            throw new IllegalArgumentException("All GWAS intersections are header-only for a nonempty merged variant table");
        }
        if (curve) {
            String label = FollowupSupport.required(opts, "biosample");
            Map<String,double[]> distributions = new TreeMap<>();
            scores.forEach((trait, sites) -> distributions.put(trait, sorted(sites)));
            double[] commonScores = sorted(backgroundScores);
            if (commonScores.length > background) throw new IllegalArgumentException("Distinct background overlaps exceed background-count");
            try (var t = new GwasE2gTsv(Path.of(FollowupSupport.required(opts, "thresholds")), "threshold")) {
                while (t.next()) {
                    double threshold = score(t.get("threshold"));
                    if (Double.isNaN(threshold)) throw new IllegalArgumentException("A threshold value is missing on line " + t.line());
                    long common = atLeast(commonScores, threshold);
                    for (var entry : distributions.entrySet()) {
                        long hits = atLeast(entry.getValue(), threshold);
                        if (hits == 0) continue; // dplyr's filtered group_by yields no row for this trait.
                        var r = row(entry.getKey(), label, method, samplesSeen.size() > 1 ? "TRUE" : "FALSE", traitGroups);
                        r.put("threshold", number(threshold));
                        overlap(r, hits, variants.get(entry.getKey()).size(), common, background, z);
                        rows.add(r);
                    }
                }
            }
        }
        bonferroni(rows);
        List<String> header = new ArrayList<>(curve
                ? List.of("trait",GWAS,COMMON,"threshold",ALL,BACKGROUND,"recall","enrichment","biosample","method")
                : List.of("trait",GWAS,"biosample",ALL,"bpEnhancers",COMMON,BACKGROUND,"recall","enrichment","method"));
        header.addAll(List.of("biosampleGroup","traitGroup"));
        header.addAll(OVERLAP_STATS.subList(2, OVERLAP_STATS.size()));
        writeTable(target, header, rows);
    }

    private static Map<String,String> row(String trait, String sample, String method, String group, Set<String> traitGroups) {
        var r = new LinkedHashMap<String,String>();
        r.put("trait", trait);
        r.put("biosample", sample);
        r.put("method", method);
        r.put("biosampleGroup", group);
        r.put("traitGroup", traitGroups.contains(trait) ? "TRUE" : "FALSE");
        return r;
    }

    private static boolean readHits(Path file, Map<String,Set<Site>> variants,
            Map<String,Map<Site,Double>> scores, boolean scored) throws IOException {
        String[] columns = scored ? new String[]{"varChr","varStart","varEnd","trait","predScore"}
                : new String[]{"varChr","varStart","varEnd","trait"};
        boolean observed = false;
        try (var t = new GwasE2gTsv(file, columns)) {
            while (t.next()) {
                observed = true;
                double value = scored ? score(t.get("predScore")) : 1;
                if (Double.isNaN(value)) continue;
                String trait = t.get("trait");
                Site site = site(t, true);
                if (!variants.getOrDefault(trait, Set.of()).contains(site)) {
                    throw new IllegalArgumentException(file + " line " + t.line() + ": no corresponding variant for trait " + trait + " at " + site);
                }
                scores.computeIfAbsent(trait, unused -> new HashMap<>()).merge(site, value, Math::max);
            }
        }
        return observed;
    }

    private static Site site(GwasE2gTsv t, boolean intersection) {
        String chr = t.get(intersection ? "varChr" : "chr");
        long start = count(t.get(intersection ? "varStart" : "start"), "start");
        long end = count(t.get(intersection ? "varEnd" : "end"), "end");
        if (chr.isBlank() || end < start) throw new IllegalArgumentException("Invalid genomic interval at line " + t.line());
        return new Site(chr, start, end);
    }

    static long count(String text, String name) {
        try {
            long value = Long.parseLong(text);
            if (value >= 0) return value;
        } catch (NumberFormatException ignored) { }
        throw new IllegalArgumentException("Expected a nonnegative integer for " + name + ", got " + text);
    }

    static double score(String value) {
        return switch (value) {
            case "NA", "NaN", "" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(value);
        };
    }

    static String bool(String value) {
        if (value.equalsIgnoreCase("true")) return "TRUE";
        if (value.equalsIgnoreCase("false")) return "FALSE";
        throw new IllegalArgumentException("Expected TRUE or FALSE, got " + value);
    }

    private static double[] sorted(Map<Site,Double> sites) {
        return sites.values().stream().mapToDouble(Double::doubleValue).sorted().toArray();
    }

    private static long atLeast(double[] sorted, double threshold) {
        int low = 0, high = sorted.length;
        while (low < high) {
            int mid = (low + high) >>> 1;
            if (sorted[mid] < threshold) low = mid + 1; else high = mid;
        }
        return sorted.length - low;
    }

    static void writeTable(Path target, List<String> header, List<Map<String,String>> rows) throws IOException {
        try (var out = Files.newBufferedWriter(target)) {
            FollowupSupport.row(out, header.toArray(String[]::new));
            for (var row : rows) FollowupSupport.row(out, header.stream().map(row::get).toArray(String[]::new));
        }
    }
}
