/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.OverlapDetector;
import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;

/** Deterministic alignment counts and first-contig read-bundle metrics in the 3.5.5 efficiency workflow. */
final class NanoSeqEfficiency {
    private static final int EXCLUDED = 2828;
    private static final int PROPER = 2;
    private static final MathContext R_PRINT_DIGITS = new MathContext(7, RoundingMode.HALF_EVEN);

    private NanoSeqEfficiency() {}

    static Map<String, Object> write(Map<String, String> options, Path products) throws IOException {
        Path fai = Path.of(FollowupSupport.required(options, "reference-index"));
        String region = firstReference(fai);
        OverlapDetector<Boolean> panel = options.containsKey("panel") ? panel(Path.of(options.get("panel"))) : null;
        Map<String, long[]> bundles = new TreeMap<>();
        Reads sequenced = reads(options, "duplex", region, panel, bundles);
        Reads deduplicated = reads(options, "dedup", region, panel, null);
        if (sequenced.total == 0 || sequenced.selected == 0) {
            throw new IOException("No eligible sequenced alignments after the original flags and panel. Check --duplex and --panel.");
        }
        if (bundles.isEmpty()) {
            throw new IOException("No eligible reverse-mate RB:Z tags on the first reference contig " + region
                    + ". Check --reference-index, library tags and panel.");
        }
        long oriented = 0, capped = 0, ok = 0;
        long[] observed = new long[11], duplex = new long[11];
        try (BufferedWriter out = Files.newBufferedWriter(products.resolve("bundles.tsv"))) {
            for (var entry : bundles.entrySet()) {
                long[] pair = entry.getValue();
                long size = Math.addExact(pair[0], pair[1]);
                oriented = Math.addExact(oriented, size);
                capped += Math.min(pair[0], 10) + Math.min(pair[1], 10);
                if (pair[0] >= 2 && pair[1] >= 2) ok++;
                int bin = (int) Math.min(10, size);
                observed[bin]++;
                if (pair[0] > 0 && pair[1] > 0) duplex[bin]++;
                out.write("RB:Z:" + entry.getKey() + "\t" + pair[0] + "\t" + pair[1] + "\n");
            }
        }
        long count4 = 0;
        double excessOrphans = 0;
        for (int size = 4; size <= 10; size++) {
            if (observed[size] == 0) continue;
            double orphanFraction = 1.0 - duplex[size] / (double) observed[size];
            excessOrphans += (orphanFraction - Math.scalb(1.0, 1 - size)) * observed[size];
            count4 += observed[size];
        }
        long rawBundleReads = Math.multiplyExact(oriented, 2);
        double reportedReads = rCountAsDouble(rawBundleReads);
        List<String> warnings = new ArrayList<>();
        if (count4 == 0) warnings.add("No read bundles reached combined size four. F-EFF is undefined.");
        if (deduplicated.selected > sequenced.selected) {
            warnings.add("More eligible alignments occur in --dedup than --duplex. The source formula gives a negative duplicate rate; verify the matched BAMs.");
        }
        try (BufferedWriter out = Files.newBufferedWriter(products.resolve("efficiency.tsv"))) {
            out.write("# Whole-genome metrics:\n");
            item(out, "NUM_READS_SEQUENCED", sequenced.total);
            if (panel == null) {
                item(out, "NUM_UNIQUE_READS", deduplicated.selected);
            } else {
                item(out, "ON+NEAR_FRACTION", sequenced.selected / (double) sequenced.total);
                item(out, "ON+NEAR_UNIQUE_READS", deduplicated.selected);
                item(out, "ON+NEAR_SEQUENCED_READS", sequenced.selected);
            }
            item(out, "DUPLICATE_RATE", (sequenced.selected - deduplicated.selected) / (double) sequenced.selected);
            out.write("# RB metrics are reported for chr/contig " + region + " only:\n");
            item(out, "TOTAL_RBS", bundles.size());
            item(out, "TOTAL_READS_IN_RBS", reportedReads);
            item(out, "OK_RBS(2+2)", ok);
            item(out, "READS_PER_RB", rPrinted(capped / (double) bundles.size()));
            item(out, "F-EFF", rPrinted(excessOrphans / count4));
            item(out, "EFFICIENCY", (ok * 300.0) / (reportedReads * 150.0));
        }
        return Map.of("first_reference_contig", region, "read_bundles", bundles.size(), "aligned_sequenced_reads",
                sequenced.total, "raw_bundle_reads", rawBundleReads, "warnings", warnings);
    }

    private static String firstReference(Path file) throws IOException {
        try (BufferedReader reader = FollowupSupport.textReader(file)) {
            String line = reader.readLine();
            if (line != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length >= 2 && !fields[0].isBlank()) return fields[0];
            }
            throw new IOException("Provide a FASTA index with the intended contig on its first line in --reference-index.");
        }
    }

    private record Reads(long total, long selected) {}

    private static Reads reads(Map<String, String> options, String option, String contig,
                              OverlapDetector<Boolean> panel, Map<String, long[]> bundles) throws IOException {
        Path bam = Path.of(FollowupSupport.required(options, option));
        if (bam.toString().toLowerCase(Locale.ROOT).endsWith(".cram")) {
            throw new IOException("Convert --" + option + " to BAM using its matching reference before the native efficiency stage.");
        }
        long total = 0, selected = 0;
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        try (var reader = factory.open(bam)) {
            if (bundles != null && reader.getFileHeader().getSequence(contig) == null) {
                throw new IOException("First reference-index contig " + contig + " is absent from --duplex.");
            }
            for (SAMRecord record : reader) {
                int flags = record.getFlags();
                if ((flags & PROPER) == 0 || (flags & EXCLUDED) != 0) continue;
                total++;
                if (panel != null && !overlaps(panel, record)) continue;
                selected++;
                if (bundles != null && contig.equals(record.getReferenceName()) && (flags & 16) != 0) {
                    // Perl runs two independent samtools view operations with inclusion flags 146 and 82.
                    Object tag = record.getAttribute("RB");
                    if (!(tag instanceof String id) || (flags & (64 | 128)) == 0) continue;
                    long[] pair = bundles.computeIfAbsent(id, ignored -> new long[2]);
                    if ((flags & 128) != 0) pair[0]++;
                    if ((flags & 64) != 0) pair[1]++;
                }
            }
        }
        return new Reads(total, selected);
    }

    private static boolean overlaps(OverlapDetector<Boolean> panel, SAMRecord record) {
        int start = record.getAlignmentStart();
        int end = record.getAlignmentEnd();
        if (start <= 0) return false;
        // BAM reports one reference base for a mapped, zero-reference-length CIGAR when testing end overlap.
        return end >= start ? panel.overlapsAny(record) : panel.overlapsAny(new Interval(record.getReferenceName(), start, start));
    }

    private static OverlapDetector<Boolean> panel(Path bed) throws IOException {
        var intervals = new OverlapDetector<Boolean>(0, 0);
        try (BufferedReader input = FollowupSupport.textReader(bed)) {
            String line;
            while ((line = input.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] fields = line.strip().split("\\s+", 4);
                try {
                    if (fields.length < 3) throw new NumberFormatException();
                    int start = Integer.parseInt(fields[1]), end = Integer.parseInt(fields[2]);
                    if (start < 0 || end <= start) throw new NumberFormatException();
                    intervals.addLhs(Boolean.TRUE, new Interval(fields[0], start + 1, end));
                } catch (NumberFormatException e) {
                    throw new IOException("Use nonempty, zero-based half-open BED intervals in --panel. Invalid row: " + line, e);
                }
            }
        }
        return intervals;
    }

    private static double rPrinted(double x) {
        return Double.isFinite(x) ? new BigDecimal(x).round(R_PRINT_DIGITS).doubleValue() : x;
    }

    // Perl reads R's cat(TOTAL_READS) instead of the internal number. For a large integral double R
    // chooses either the exact fixed-point integer or a shorter rounded scientific representation.
    static double rCountAsDouble(long count) {
        if (count < 10_000_000L) return count;
        BigDecimal rounded = BigDecimal.valueOf(count).round(R_PRINT_DIGITS).stripTrailingZeros();
        int mantissaWidth = rounded.precision() == 1 ? 1 : rounded.precision() + 1;
        return mantissaWidth + 4 < Long.toString(count).length() ? rounded.doubleValue() : (double) count;
    }

    private static void item(BufferedWriter out, String key, long value) throws IOException {
        out.write(key + '\t' + value + '\n');
    }

    private static void item(BufferedWriter out, String key, double value) throws IOException {
        out.write(key + '\t' + (Double.isNaN(value) ? "NaN" : Double.toString(value)) + '\n');
    }
}
