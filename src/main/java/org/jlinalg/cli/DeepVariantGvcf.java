/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.CloseableIterator;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/** Audits reference confidence and explicit call records in one DeepVariant sample. */
final class DeepVariantGvcf {
    private DeepVariantGvcf() {}

    enum Kind { REFERENCE_BLOCK, NO_CALL_BLOCK, VARIANT_RECORD, GAP }
    record Region(String contig, int start, int end) {
        static Region parse(String text) throws IOException {
            int colon = text.lastIndexOf(':');
            int dash = text.indexOf('-', colon + 1);
            if (colon < 1 || dash <= colon + 1) throw new IOException("Use a 1-based inclusive region CONTIG:START-END");
            int start = Integer.parseInt(text.substring(colon + 1, dash));
            int end = Integer.parseInt(text.substring(dash + 1));
            if (start < 1 || end < start) throw new IOException("Region must have 1 <= START <= END");
            return new Region(text.substring(0, colon), start, end);
        }
    }
    record Span(long start, long end, Kind kind) {}
    record Confidence(String ref, String gt, Integer gq, String minDepth) {}
    record Audit(String sample, int contigLength, String contigMd5, List<Span> coverage, Map<Span,Confidence> blocks) {}

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Region region = Region.parse(FollowupSupport.required(options, "region"));
        Audit first;
        Audit second = null;
        try (var table = VariantScoreAnalysis.output(out, "records.tsv", "input", "contig", "record_start",
                "record_end", "interval_start", "interval_end", "classification", "GT", "GQ", "MIN_DP", "FILTER")) {
            first = read("gvcf", options, region, manifest, table);
            if (options.containsKey("comparison")) {
                second = read("comparison", options, region, manifest, table);
                if (!first.sample.equals(second.sample)) throw new IOException("The two gVCFs name different samples");
                if (first.contigLength > 0 && second.contigLength > 0 && first.contigLength != second.contigLength)
                    throw new IOException("The contig lengths differ between gVCFs");
                if (first.contigMd5 != null && second.contigMd5 != null && !first.contigMd5.equalsIgnoreCase(second.contigMd5))
                    throw new IOException("The contig checksums differ between gVCFs");
            }
        }
        manifest.put("region_1_based_inclusive", options.get("region"));
        manifest.put("sample", first.sample);
        try (var table = VariantScoreAnalysis.output(out, "coverage.tsv", "input", "classification", "bases")) {
            coverage("gvcf", first, table, warnings);
            if (second != null) coverage("comparison", second, table, warnings);
        }
        if (second != null) compare(first, second, out);
    }

    private static Audit read(String key, Map<String,String> options, Region region, Map<String,Object> manifest,
                              VariantScoreAnalysis.TableWriter table) throws IOException {
        Path path = Path.of(FollowupSupport.required(options, key));
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply the "+key+" file at "+path);
        var initial = Files.readAttributes(path, java.nio.file.attribute.BasicFileAttributes.class);
        manifest.put(key+"_sha256", FollowupSupport.hash(path));
        List<Span> coverage = new ArrayList<>();
        Map<Span,Confidence> blocks = new HashMap<>();
        try (var reader = new VCFFileReader(path, false)) {
            var header = reader.getFileHeader();
            var callerVersion = header.getOtherHeaderLine("DeepVariant_version");
            if (callerVersion != null) manifest.put(key+"_deepvariant_version", callerVersion.getValue());
            var samples = header.getGenotypeSamples();
            if (samples.size() != 1) throw new IOException(key+" must contain exactly one sample");
            var contig = header.getContigLines().stream().filter(c -> c.getID().equals(region.contig)).findFirst()
                    .orElseThrow(() -> new IOException(key+" does not declare contig "+region.contig));
            int length = contig.getSAMSequenceRecord().getSequenceLength();
            var attributes = contig.getGenericFields();
            String md5 = attributes.getOrDefault("md5", attributes.get("M5"));
            if (md5 != null && !md5.matches("[0-9a-fA-F]{32}")) throw new IOException("Invalid contig MD5 in "+key);
            if (length > 0 && region.end > length) throw new IOException("Region exceeds the declared contig length");
            long next = region.start;
            int previousStart = 0;
            try (CloseableIterator<VariantContext> it = reader.isQueryable()
                    ? reader.query(region.contig, region.start, region.end) : reader.iterator()) {
                while (it.hasNext()) {
                    VariantContext row = it.next();
                    if (!row.getContig().equals(region.contig) || row.getEnd() < region.start || row.getStart() > region.end) continue;
                    if (row.getStart() < previousStart) throw new IOException("Out-of-order gVCF at "+region.contig+":"+row.getStart());
                    previousStart = row.getStart();
                    if (length > 0 && row.getEnd() > length) throw new IOException("Record extends beyond the declared contig length");
                    Genotype gt = row.getGenotype(0);
                    Kind kind = classify(row, gt);
                    long start = Math.max(row.getStart(), region.start);
                    long end = Math.min(row.getEnd(), region.end);
                    if (end < start) throw new IOException("Invalid gVCF record end");
                    String filter = row.filtersWereApplied() ? "PASS" : ".";
                    if (row.isFiltered()) filter = String.join(";", new java.util.TreeSet<>(row.getFilters()));
                    table.printRecord(key, region.contig, row.getStart(), row.getEnd(), start, end, kind,
                            genotype(row, gt), gt.hasGQ() ? gt.getGQ() : ".", gt.getExtendedAttribute("MIN_DP", "."), filter);
                    if (options.containsKey("comparison") && kind != Kind.VARIANT_RECORD) {
                        var confidence = new Confidence(row.getReference().getDisplayString(), genotype(row, gt),
                                gt.hasGQ() ? gt.getGQ() : null, String.valueOf(gt.getExtendedAttribute("MIN_DP", ".")));
                        blocks.put(new Span(row.getStart(), row.getEnd(), kind), confidence);
                    }
                    if (start < next) {
                        Span prior = coverage.get(coverage.size() - 1);
                        if (kind != Kind.VARIANT_RECORD || prior.kind != Kind.VARIANT_RECORD)
                            throw new IOException("Reference block overlaps another record at "+region.contig+":"+start);
                    } else if (start > next) {
                        coverage.add(new Span(next, start - 1, Kind.GAP));
                    }
                    if (end >= next) append(coverage, new Span(Math.max(next, start), end, kind));
                    next = Math.max(next, end + 1);
                }
            }
            if (next <= region.end) coverage.add(new Span(next, region.end, Kind.GAP));
            var current = Files.readAttributes(path, java.nio.file.attribute.BasicFileAttributes.class);
            if (initial.size() != current.size() || !initial.lastModifiedTime().equals(current.lastModifiedTime()) ||
                    !Objects.equals(initial.fileKey(), current.fileKey()))
                throw new IOException("Input changed during the audit. Retry with a stable file");
            return new Audit(samples.get(0), length, md5, coverage, blocks);
        }
    }

    private static boolean placeholder(Allele allele) {
        return allele.getDisplayString().equals("<*>") || allele.getDisplayString().equals("<NON_REF>");
    }

    private static Kind classify(VariantContext row, Genotype gt) throws IOException {
        String where = row.getContig()+":"+row.getStart();
        if (gt == null || gt.getPloidy() == 0) throw new IOException("Missing GT at "+where);
        var alts = row.getAlternateAlleles();
        if (alts.stream().filter(DeepVariantGvcf::placeholder).count() != 1)
            throw new IOException("Expected one gVCF placeholder allele at "+where);
        if (gt.getAlleles().stream().anyMatch(DeepVariantGvcf::placeholder))
            throw new IOException("GT names an unspecified alternate allele at "+where);
        if (alts.size() > 1) return Kind.VARIANT_RECORD;
        if (row.getReference().length() != 1) throw new IOException("Expected a single reference anchor at "+where);
        if (gt.isHomRef()) return Kind.REFERENCE_BLOCK;
        if (gt.isNoCall()) return Kind.NO_CALL_BLOCK;
        throw new IOException("Invalid reference-block genotype at "+where);
    }

    private static String genotype(VariantContext row, Genotype gt) {
        var indices = new ArrayList<String>(gt.getPloidy());
        for (Allele allele : gt.getAlleles()) indices.add(allele.isNoCall() ? "." : String.valueOf(row.getAlleleIndex(allele)));
        return String.join(gt.isPhased() ? "|" : "/", indices);
    }

    private static void append(List<Span> spans, Span current) {
        if (!spans.isEmpty()) {
            int last = spans.size() - 1;
            Span previous = spans.get(last);
            if (previous.kind == current.kind && previous.end + 1 == current.start) {
                spans.set(last, new Span(previous.start, current.end, current.kind));
                return;
            }
        }
        spans.add(current);
    }

    private static void coverage(String name, Audit audit, VariantScoreAnalysis.TableWriter table, List<String> warnings) throws IOException {
        var totals = new EnumMap<Kind,Long>(Kind.class);
        for (Span span : audit.coverage) totals.merge(span.kind, span.end - span.start + 1, Long::sum);
        for (Kind kind : Kind.values()) table.printRecord(name, kind, totals.getOrDefault(kind, 0L));
        long missing = totals.getOrDefault(Kind.GAP, 0L);
        if (missing > 0) warnings.add(name+" has "+missing+(missing == 1 ? " base" : " bases")+" without a record. Verify the requested interval and capture targets before interpreting coverage.");
    }

    private static void compare(Audit left, Audit right, Path out) throws IOException {
        long[][] matrix = new long[Kind.values().length][Kind.values().length];
        int i = 0, j = 0;
        while (i < left.coverage.size() && j < right.coverage.size()) {
            Span a = left.coverage.get(i), b = right.coverage.get(j);
            long width = Math.min(a.end,b.end) - Math.max(a.start,b.start) + 1;
            matrix[a.kind.ordinal()][b.kind.ordinal()] += width;
            if (a.end <= b.end) i++;
            if (b.end <= a.end) j++;
        }
        try (var table = VariantScoreAnalysis.output(out, "base-comparison.tsv", "gvcf", "comparison", "bases")) {
            for (Kind a : Kind.values()) for (Kind b : Kind.values()) table.printRecord(a,b,matrix[a.ordinal()][b.ordinal()]);
        }
        try (var table = VariantScoreAnalysis.output(out, "block-comparison.tsv", "classification", "gvcf_blocks",
                "comparison_blocks", "identical_start_end_and_class",
                "shared_blocks_same_REF_GT", "shared_blocks_compared_GQ", "shared_blocks_same_GQ",
                "shared_blocks_compared_MIN_DP", "shared_blocks_same_MIN_DP")) {
            for (Kind kind : List.of(Kind.REFERENCE_BLOCK, Kind.NO_CALL_BLOCK)) {
                long n = left.blocks.keySet().stream().filter(b -> b.kind == kind).count();
                long m = right.blocks.keySet().stream().filter(b -> b.kind == kind).count();
                long shared = 0, sameCall = 0, comparedGq = 0, sameGq = 0, comparedDepth = 0, sameDepth = 0;
                for (var entry : left.blocks.entrySet()) {
                    if (entry.getKey().kind != kind) continue;
                    Confidence a = entry.getValue(), b = right.blocks.get(entry.getKey());
                    if (b == null) continue;
                    shared++;
                    if (a.ref.equals(b.ref) && a.gt.equals(b.gt)) sameCall++;
                    if (a.gq != null && b.gq != null) {
                        comparedGq++;
                        if (Objects.equals(a.gq, b.gq)) sameGq++;
                    }
                    if (!a.minDepth.equals(".") && !b.minDepth.equals(".")) {
                        comparedDepth++;
                        if (a.minDepth.equals(b.minDepth)) sameDepth++;
                    }
                }
                table.printRecord(kind,n,m,shared,sameCall,comparedGq,sameGq,comparedDepth,sameDepth);
            }
        }
    }
}
