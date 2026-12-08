/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import ibdseq.IbdScorer;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Per-marker evidence and r1206 cumulative segment detection for specified pairs. */
final class IbdseqScore {
    private IbdseqScore() {}

    private static float option(Map<String,String> options, String key, float fallback, float min, float max) {
        float f = Float.parseFloat(options.getOrDefault(key, Float.toString(fallback)));
        if (!Float.isFinite(f) || f < min || f > max)
            throw new IllegalArgumentException("--" + key + " is outside its supported range");
        return f;
    }
    private static Set<String> exclusions(Path path) throws IOException {
        var ids = new HashSet<String>();
        if (path != null) try (var in = GwasE2gTsv.open(path)) {
            String line;
            while ((line = in.readLine()) != null) {
                String identifier = line.strip();
                if (!identifier.isEmpty()) ids.add(identifier);
            }
        }
        return ids;
    }
    private static String reason(int a, int b, boolean hbd, boolean correlated) {
        if (a < 0 || b < 0) return "missing";
        if (!correlated) return "included";
        if (hbd ? a == 1 : Math.abs(a - b) == 2) return "discordant_at_ld_exclusion";
        return "ld_excluded";
    }

    private static int segment(IbdseqPanel.SamplePair pair, List<IbdseqPanel.Marker> sites,
                                double[] scores, int start, int end, float maxSum, float trim,
                                VariantScoreAnalysis.TableWriter writer) throws IOException {
        int originalStart = start, originalEnd = end;
        if (trim > 0) {
            float total = 0;
            int i = start;
            while (i <= end && total < trim) total = (float)(total + scores[i++]);
            start = i - 1;
            total = 0;
            i = end;
            while (i >= start && total < trim) total = (float)(total + scores[i--]);
            end = i + 1;
        }
        if (end <= start) return 0;
        var first = sites.get(start);
        writer.printRecord(pair.first(), pair.second(), pair.left() == pair.right() ? "HBD" : "IBD",
                first.chrom, first.position, sites.get(end).position, maxSum,
                sites.get(originalStart).position, sites.get(originalEnd).position, end - start + 1);
        return 1;
    }

    private static int trace(IbdseqPanel.SamplePair pair, List<IbdseqPanel.Marker> sites, IbdScorer scorer,
                              float threshold, float trim, VariantScoreAnalysis.TableWriter rows,
                              VariantScoreAnalysis.TableWriter segments) throws IOException {
        boolean hbd = pair.left() == pair.right();
        double[] scores = new double[sites.size()];
        int start = 0, end = 0, count = 0;
        float sum = 0, maxSum = 0;
        for (int i = 0; i < sites.size(); i++) {
            var site = sites.get(i);
            int a = site.doses[pair.left()], b = site.doses[pair.right()];
            String use = reason(a, b, hbd, site.correlated);
            double raw = hbd ? scorer.hbdScore(a, site.frequency) : scorer.ibdScore(a, b, site.frequency);
            scores[i] = use.equals("ld_excluded") || use.equals("missing") ? 0 : raw;
            // r1206 accumulates the double marker LOD into a float at every marker.
            sum = (float)(sum + scores[i]);
            rows.printRecord(pair.first(), pair.second(), hbd ? "HBD" : "IBD", site.chrom, site.position,
                    site.id, site.ref, site.alt, site.minorIndex, site.allele, site.copies, site.calledAlleles,
                    Float.toString(site.frequency), a, b, site.correlated, use, raw, scores[i], sum);
            if (sum > maxSum) {
                maxSum = sum;
                end = i;
            } else if (sum <= 0) {
                if (maxSum >= threshold) count += segment(pair, sites, scores, start, end, maxSum, trim, segments);
                start = end = i + 1;
                sum = maxSum = 0;
            }
        }
        if (maxSum >= threshold) count += segment(pair, sites, scores, start, end, maxSum, trim, segments);
        return count;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var paths = new LinkedHashMap<String,Path>();
        for (String key : List.of("vcf", "pairs", "exclude-samples", "exclude-markers"))
            if (key.equals("vcf") || key.equals("pairs") || opts.containsKey(key))
                paths.put(key, SpageCli.input(opts, key, manifest));
        int minCopies = FollowupSupport.integer(opts, "min-alleles", 2, 2, Integer.MAX_VALUE);
        int window = FollowupSupport.integer(opts, "r2-window", 500, 0, Integer.MAX_VALUE);
        float maxR2 = option(opts, "r2-max", 0.15f, 0, 1);
        float errorMax = option(opts, "error-max", 0.001f, 0, Math.nextDown(1f));
        float errorProp = option(opts, "error-prop", 0.25f, 0, Float.MAX_VALUE);
        float lod = option(opts, "ibd-lod", 3, Float.MIN_VALUE, Float.MAX_VALUE);
        float trim = option(opts, "ibd-trim", 0, 0, Float.MAX_VALUE);
        var panel = IbdseqPanel.read(paths.get("vcf"), IbdseqPanel.pairs(paths.get("pairs")),
                IbdseqPanel.Region.parse(opts.get("chrom")), exclusions(paths.get("exclude-samples")),
                exclusions(paths.get("exclude-markers")), minCopies, window, maxR2);
        var scorer = new IbdScorer(errorMax, errorProp);
        int ibd = 0, hbd = 0;
        try (var rows = VariantScoreAnalysis.output(dir, "markers.tsv", "sample1", "sample2", "mode",
                     "chrom", "pos", "id", "ref", "alt", "minor_index", "minor_allele", "minor_copies", "called_alleles",
                     "frequency", "dose1", "dose2", "ld_excluded", "evidence", "raw_lod", "used_lod", "running_lod");
             var segments = VariantScoreAnalysis.output(dir, "segments.tsv", "sample1", "sample2", "mode",
                     "chrom", "start", "end", "lod", "untrimmed_start", "untrimmed_end", "retained_markers");
             var filtered = VariantScoreAnalysis.output(dir, "ld-filtered.tsv", "chrom", "pos", "id", "ref", "alt")) {
            for (var site : panel.markers())
                if (site.correlated) filtered.printRecord(site.chrom, site.position, site.id, site.ref, site.alt);
            for (var pair : panel.pairs()) {
                int count = trace(pair, panel.markers(), scorer, lod, trim, rows, segments);
                if (pair.left() == pair.right()) hbd += count;
                else ibd += count;
            }
        }
        manifest.put("ibd_segments", ibd);
        manifest.put("hbd_segments", hbd);
        manifest.put("release", "IBDseq r1206");
        manifest.put("chromosome", panel.chromosome());
        manifest.put("included_samples", panel.panelSamples());
        manifest.put("requested_pairs", panel.pairs().size());
        manifest.put("below_minor_copy_threshold", panel.belowFrequency());
        manifest.put("eligible_markers", panel.markers().size());
        manifest.put("ld_excluded_markers", panel.correlated());
        manifest.put("score_settings", Map.of("min_alleles", minCopies, "r2_window", window, "r2_max", maxR2,
                "error_max", errorMax, "error_prop", errorProp, "ibd_lod", lod, "ibd_trim", trim));
        if (panel.markers().isEmpty())
            warnings.add("No eligible markers. Check chromosome naming, the interval and minor-allele copy counts.");
        else if (ibd == 0 && hbd == 0)
            warnings.add("No selected pair passed the segment criteria. Review the marker evidence, interval, LOD threshold and endpoint trimming.");
        if (errorMax == 0 || errorProp == 0)
            warnings.add("The zero-error model can produce negative infinite LOD for discordant observations. Original values are retained.");
        for (var in : paths.entrySet())
            if (!Objects.equals(manifest.get(in.getKey() + "_sha256"), FollowupSupport.hash(in.getValue())))
                throw new IOException("Input changed during analysis: --" + in.getKey());
    }
}
