/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Portable scientific steps in the WARP ExomeGermlineSingleSample v3.0.0/v3.0.4 task graph. */
final class WarpExomeNative {
    static final String HELP = """
        warp-exome contamination-resources --targets TARGETS.interval_list --sites-bed SITES.bed
            --sites-ud SITES.UD --sites-mu SITES.mu --bait-set NAME --out NEW
        warp-exome contamination --self-sm SAMPLE.selfSM [--factor 0.75] --out NEW
        warp-exome scatter --intervals CALLING.interval_list --scatter-count N --break-bands BP --out NEW
        """;
    private WarpExomeNative() {}

    static Set<String> options(String operation) {
        return switch (operation) {
            case "contamination-resources" -> Set.of("targets","sites-bed","sites-ud","sites-mu","bait-set");
            case "contamination" -> Set.of("self-sm","factor");
            case "scatter" -> Set.of("intervals","scatter-count","break-bands");
            default -> throw new IllegalArgumentException("Unknown native WARP operation " + operation);
        };
    }

    static Map<String,Object> run(String operation, Map<String,String> options, Path products) throws IOException {
        return switch (operation) {
            case "contamination-resources" -> resources(options, products);
            case "contamination" -> contamination(options, products);
            case "scatter" -> WarpExomeNativeScatter.write(options, products);
            default -> throw new IllegalArgumentException("Unknown native WARP operation " + operation);
        };
    }

    static Path input(Map<String,String> options, String key) {
        return Path.of(FollowupSupport.required(options,key));
    }

    private static Map<String,Object> contamination(Map<String,String> options, Path out) throws IOException {
        Path input = input(options, "self-sm");
        double factor = FollowupSupport.number(options, "factor", .75);
        if (factor == 0) throw new IOException("The contamination underestimation factor must be nonzero.");
        CSVFormat format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        double lk0, lk1, mix;
        try (BufferedReader reader = FollowupSupport.textReader(input); CSVParser table = format.parse(reader)) {
            for (String field : List.of("FREELK0","FREELK1","FREEMIX")) {
                if (!table.getHeaderMap().containsKey(field)) throw new IOException("--self-sm is missing " + field);
            }
            var it = table.iterator();
            if (!it.hasNext()) throw new IOException("No data row in --self-sm. WARP requires one estimate per sample.");
            CSVRecord r = it.next();
            lk0 = numeric(r.get("FREELK0")); lk1 = numeric(r.get("FREELK1")); mix = numeric(r.get("FREEMIX"));
            if (lk0 == 0 && lk1 == 0) {
                throw new IOException("Both VerifyBamID likelihoods are zero. Check library depth and compatibility of the reference and sites.");
            }
            if (it.hasNext()) throw new IOException("Multiple estimates in --self-sm. Supply one sample's VerifyBamID result.");
        }
        double adjusted = mix / factor;
        List<String> warnings = new ArrayList<>();
        if (factor != .75) warnings.add("The requested factor differs from 0.75 used by both exome release workflows.");
        if (!Double.isFinite(adjusted)) warnings.add("The adjusted contamination estimate is nonfinite. Inspect FREEMIX before variant calling.");
        Files.writeString(out.resolve("contamination.txt"), Double.toString(adjusted) + "\n");
        Files.writeString(out.resolve("contamination.tsv"), "FREELK0\tFREELK1\tFREEMIX\tfactor\tcontamination\n"
                + lk0 + "\t" + lk1 + "\t" + mix + "\t" + factor + "\t" + adjusted + "\n");
        return Map.of("rows",1,"warnings",warnings);
    }

    private static double numeric(String value) throws IOException {
        String s = value.strip();
        if (s.equalsIgnoreCase("nan")) return Double.NaN;
        if (s.equalsIgnoreCase("inf") || s.equalsIgnoreCase("+inf") || s.equalsIgnoreCase("infinity")) return Double.POSITIVE_INFINITY;
        if (s.equalsIgnoreCase("-inf") || s.equalsIgnoreCase("-infinity")) return Double.NEGATIVE_INFINITY;
        try { return Double.parseDouble(s); }
        catch (NumberFormatException e) { throw new IOException("Invalid VerifyBamID numeric value: " + value, e); }
    }

    private record Span(int start, int end) {}

    /** A reference SNP can match more than one probe. Keep all target intervals including duplicates. */
    private record Bounds(int[] starts, int[] ends) {
        Bounds(List<Span> spans) {
            this(spans.stream().mapToInt(Span::start).sorted().toArray(), spans.stream().mapToInt(Span::end).sorted().toArray());
        }
        int overlaps(int start, int end) {
            return lowerBound(starts, end) - lowerBound(ends, (long) start + 1);
        }
        private static int lowerBound(int[] values, long key) {
            int lo = 0, hi = values.length;
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (values[mid] < key) lo = mid + 1;
                else hi = mid;
            }
            return lo;
        }
    }

    private record Targets(Map<String,Bounds> bounds, long records, long startsAtOne) {}

    private static Targets targets(Path file) throws IOException {
        long rows = 0, omitted = 0;
        var perContig = new HashMap<String,List<Span>>();
        try (var in = FollowupSupport.textReader(file)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.startsWith("@") || line.isBlank()) continue;
                String[] f = line.strip().split("\\s+", 4);
                if (f.length < 3 || f[0].isEmpty()) throw new IOException("Malformed target interval: " + line);
                int start = coordinate(f[1]), end = coordinate(f[2]);
                if (start < 1 || end < start) throw new IOException("Expected a nonempty 1-based target interval: " + line);
                rows++;
                // In the WDL's awk program the assignment $2=$2-1 is also the print predicate.
                if (start == 1) { omitted++; continue; }
                perContig.computeIfAbsent(f[0], unused -> new ArrayList<>()).add(new Span(start - 1, end));
            }
        }
        Map<String,Bounds> index = new HashMap<>();
        perContig.forEach((name,spans) -> index.put(name, new Bounds(spans)));
        return new Targets(index, rows, omitted);
    }

    private static int coordinate(String field) throws IOException {
        try { return Integer.parseInt(field); }
        catch (NumberFormatException e) { throw new IOException("Invalid interval coordinate: " + field, e); }
    }

    private static Map<String,Object> resources(Map<String,String> options, Path out) throws IOException {
        String bait = FollowupSupport.required(options, "bait-set");
        if (bait.equals(".") || bait.equals("..") || bait.indexOf('/') >= 0 || bait.indexOf('\\') >= 0 || bait.indexOf(':') >= 0) {
            throw new IOException("--bait-set must be a single filename component.");
        }
        Path bed = input(options, "sites-bed"), ud = input(options, "sites-ud"), mu = input(options, "sites-mu");
        String outBed = bait + "." + bed.getFileName(), outUd = bait + "." + ud.getFileName(), outMu = bait + "." + mu.getFileName();
        if (new HashSet<>(List.of(outBed,outUd,outMu,"target_overlap_counts.txt")).size() != 4) {
            throw new IOException("Choose distinct resource basenames so WARP can retain all three result files.");
        }
        Targets targets = targets(input(options,"targets"));
        long rows = 0, kept = 0, overlaps = 0;
        try (BufferedReader sites = FollowupSupport.textReader(bed);
             BufferedReader loadings = FollowupSupport.textReader(ud);
             BufferedReader means = FollowupSupport.textReader(mu);
             BufferedWriter counts = Files.newBufferedWriter(out.resolve("target_overlap_counts.txt"));
             BufferedWriter destBed = Files.newBufferedWriter(out.resolve(outBed));
             BufferedWriter destUd = Files.newBufferedWriter(out.resolve(outUd));
             BufferedWriter destMu = Files.newBufferedWriter(out.resolve(outMu))) {
            String locus;
            while ((locus = sites.readLine()) != null) {
                rows++;
                String loading = loadings.readLine(), mean = means.readLine();
                if (loading == null || mean == null) throw new IOException("Resource row counts differ at BED row " + rows
                        + ". Supply BED, UD and mu from the same VerifyBamID reference.");
                String[] f = locus.split("\t", -1);
                if (f.length != 5 || f[0].isEmpty()) throw new IOException("Expected the original five-column VerifyBamID BED at row " + rows);
                int start = coordinate(f[1]), end = coordinate(f[2]);
                if (start < 0 || end <= start) throw new IOException("Expected a nonempty BED interval at row " + rows);
                Bounds bounds = targets.bounds.get(f[0]);
                int hits = bounds == null ? 0 : bounds.overlaps(start,end);
                counts.write(hits + "\n");
                if (hits > 0) {
                    destBed.write(locus + "\n"); destUd.write(loading + "\n"); destMu.write(mean + "\n");
                    kept++;
                    overlaps += hits;
                }
            }
            if (loadings.readLine() != null || means.readLine() != null) throw new IOException("The BED has fewer rows than its paired UD or mu resource.");
        }
        if (kept == 0) throw new IOException("No VerifyBamID sites overlapped the eligible target intervals. Check coordinate build and chromosome names.");
        List<String> warnings = targets.startsAtOne == 0 ? List.of() : List.of("The WARP 3.0.0/3.0.4 awk condition omits "
                + targets.startsAtOne + " target interval(s) beginning at coordinate 1.");
        return Map.of("target_intervals",targets.records,"target_intervals_starting_at_one",targets.startsAtOne,
                "source_sites",rows,"retained_sites",kept,"overlap_count_sum",overlaps,"warnings",warnings);
    }
}
