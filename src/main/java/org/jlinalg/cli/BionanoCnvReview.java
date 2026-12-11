/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Review source CNV calls and measure label-level evidence in the reported closed intervals. */
final class BionanoCnvReview {
    private BionanoCnvReview() { }
    static final String HELP = """
            bionano cnv-review --input cnv_calls_exp.txt [--labels cnv_rcmap_exp.txt] --out NEW
              [--min-confidence 0..1] [--max-mask-fraction 0..1] [--exclude-masked true|false]
            calls.tsv retains original columns and call types, plus filter decisions and label summaries.
            All calls are retained in source order. No cutoffs are applied unless supplied.
            Label means use finite, observed sites of nonzero channel in each inclusive interval.
            """;

    private static final String[] ADDED = {"review","reasons","labels","raw_coverage_n","raw_coverage_mean",
            "normalized_coverage_n","normalized_coverage_mean","fractional_cn_n","fractional_cn_mean"};

    private static final class Mean {
        long n;
        double mean;
        void add(double value) { if (!Double.isNaN(value)) mean += (value - mean) / ++n; }
        String formatted() { return n == 0 ? "NA" : Double.toString(mean); }
    }

    private static final class Call {
        final String[] source;
        final long start, end;
        final String decision, reason;
        final Mean raw = new Mean(), normalized = new Mean(), fractional = new Mean();
        long labelCount;

        Call(String[] source, long start, long end, String decision, String reason) {
            this.source = source;
            this.start = start;
            this.end = end;
            this.decision = decision;
            this.reason = reason;
        }
        void add(double a, double b, double c) {
            labelCount++;
            raw.add(a); normalized.add(b); fractional.add(c);
        }
    }

    /** Prefix end maxima preserve overlapping and nested intervals, including calls from different algorithms. */
    private static final class Intervals {
        final List<Call> sorted;
        final long[] maxEnd;
        Intervals(List<Call> calls) {
            sorted = calls.stream().sorted(Comparator.comparingLong(c -> c.start)).toList();
            maxEnd = new long[sorted.size()];
            long high = 0;
            for (int i = 0; i < sorted.size(); i++) maxEnd[i] = high = Math.max(high, sorted.get(i).end);
        }
        void observe(double position, double raw, double normalized, double fractional) {
            int lo = 0, hi = sorted.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (sorted.get(mid).start <= position) lo = mid + 1; else hi = mid;
            }
            for (int i = lo - 1; i >= 0 && maxEnd[i] >= position; i--) {
                Call c = sorted.get(i);
                if (c.end >= position) c.add(raw, normalized, fractional);
            }
        }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        boolean cutConfidence = options.containsKey("min-confidence"), cutMask = options.containsKey("max-mask-fraction");
        double min = probability(options,"min-confidence",0), max = probability(options,"max-mask-fraction",1);
        boolean excludeMasked = FollowupSupport.bool(options,"exclude-masked",false);
        List<Call> calls = new ArrayList<>();
        Map<String,List<Call>> byChromosome = new HashMap<>();
        List<String> header;
        long unknown = 0;
        try (var table = new BionanoTable(Path.of(FollowupSupport.required(options,"input")), "Id",
                "Chromosome","Start","End","Width","Type","fractionalCopyNumber","CopyNumber","Confidence")) {
            header = new ArrayList<>(table.header);
            for (String name : ADDED) if (header.contains(name)) throw table.error("output column collision " + name);
            header.addAll(List.of(ADDED));
            if (cutMask && !table.has("Mask_overlap_fract")) throw table.error("mask filter requires Mask_overlap_fract");
            while (table.next()) {
                long start = table.integer("Start"), end = table.integer("End");
                if (start < 0 || end < start || table.integer("Width") != end - start + 1)
                    throw table.error("expected inclusive Start, End and Width");
                String chrom = table.value("Chromosome"), type = table.value("Type");
                if (chrom.isBlank() || type.isBlank() || table.value("Id").isBlank()) throw table.error("missing call identity or type");
                double confidence = fraction(table,"Confidence");
                double mask = table.has("Mask_overlap_fract") ? fraction(table,"Mask_overlap_fract") : Double.NaN;
                List<String> reasons = new ArrayList<>();
                boolean unavailable = (cutConfidence && Double.isNaN(confidence)) || (cutMask && Double.isNaN(mask));
                if (cutConfidence && confidence < min) reasons.add("low-confidence");
                if (cutMask && mask > max) reasons.add("mask-overlap");
                if (excludeMasked && type.endsWith("_masked")) reasons.add("masked-call");
                boolean rejected = !reasons.isEmpty();
                if (unavailable) reasons.add("missing-filter-value");
                String decision = rejected ? "filtered" : unavailable ? "unassessable" : "retained";
                if (unavailable) unknown++;
                Call call = new Call(table.fields(),start,end,decision,String.join(",",reasons));
                calls.add(call);
                byChromosome.computeIfAbsent(chrom,k -> new ArrayList<>()).add(call);
            }
        }
        boolean labels = options.containsKey("labels");
        if (labels) {
            var index = new HashMap<String,Intervals>();
            byChromosome.forEach((chrom,items) -> index.put(chrom,new Intervals(items)));
            Path input = Path.of(options.get("labels"));
            manifest.put("labels_sha256",FollowupSupport.hash(input));
            long sites = 0;
            try (var table = new BionanoTable(input,"CMapId","LabelChannel","Position","Coverage","NormalizedCoverage","fractionalCopyNumber")) {
                while (table.next()) {
                    if (table.integer("LabelChannel") == 0) continue;
                    double position = table.nonnegative("Position");
                    if (!Double.isFinite(position)) throw table.error("missing label position");
                    sites++;
                    Intervals targets = index.get(table.value("CMapId"));
                    if (targets != null) targets.observe(position,table.nonnegative("Coverage"),
                            table.nonnegative("NormalizedCoverage"),table.nonnegative("fractionalCopyNumber"));
                }
            }
            manifest.put("label_sites_read",sites);
            long empty = calls.stream().filter(c -> c.labelCount == 0).count();
            if (empty > 0) warnings.add(empty + " call intervals contain no labels. Check the reference build and chromosome identifiers.");
        }
        try (var out = VariantScoreAnalysis.output(dir,"calls.tsv",header.toArray(String[]::new))) {
            for (Call c : calls) {
                List<Object> fields = new ArrayList<>(Arrays.asList(c.source));
                fields.addAll(List.of(c.decision,c.reason,labels ? c.labelCount : "NA",
                        labels ? c.raw.n : "NA",c.raw.formatted(),labels ? c.normalized.n : "NA",c.normalized.formatted(),
                        labels ? c.fractional.n : "NA",c.fractional.formatted()));
                out.printRecord(fields.toArray());
            }
        }
        manifest.put("source_calls",calls.size());
        if (unknown > 0) warnings.add(unknown + " calls lack a requested filter value. Inspect reasons in calls.tsv before selecting candidates.");
    }

    private static double probability(Map<String,String> options, String key, double fallback) {
        double value = FollowupSupport.number(options,key,fallback);
        if (value < 0 || value > 1) throw new IllegalArgumentException("--" + key + " must be in [0,1]");
        return value;
    }

    private static double fraction(BionanoTable table, String name) throws IOException {
        double value = table.number(name);
        if (value < 0 || value > 1) throw table.error(name + " must be in [0,1] or missing");
        return value;
    }
}
