/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Fragment coverage and flank normalization used by Parker Lab ataqv 1.0.0. */
final class AtaqvTss {
    private AtaqvTss() {}
    private record Window(long left, long right, boolean reverse, int queryStart, int queryEnd) {}
    private record Active(Window window, Set<String> seen) {}

    static double calculate(Path bam, Path bed, List<Path> exclusions, Set<String> autosomes,
                            int extension, Path out, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        if (extension < 50) throw new IOException("Use --tss-extension of at least 50 bp so each 100-position flank exists");
        int width = Math.toIntExact(2L * extension + 1);
        int size = Math.addExact(width, 2);
        if (8L * size > Runtime.getRuntime().maxMemory() / 2)
            throw new IOException("TSS profile exceeds the Java heap budget. Reduce --tss-extension or increase -Xmx");
        long[] depth = new long[size];
        var blocked = AtaqvBed.exclusions(exclusions);
        int retained = 0, nearOrigin = 0, absent = 0, excluded = 0, nonautosomal = 0;
        var windows = new TreeMap<Integer,List<Window>>();
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
        try (var reader = factory.open(bam)) {
            if (!reader.hasIndex()) throw new VariantScoreAnalysis.Unavailable("TSS enrichment needs a coordinate-sorted BAM and its matching index. Run samtools index on the sorted BAM");
            var dict = reader.getFileHeader().getSequenceDictionary();
            for (var site : AtaqvBed.read(bed)) {
                if (!autosomes.contains(site.chrom())) { nonautosomal++; continue; }
                if (blocked.overlaps(site.chrom(), site.start(), site.end())) { excluded++; continue; }
                retained++;
                int ref = dict.getSequenceIndex(site.chrom());
                if (ref < 0) { absent++; continue; }
                long left = site.start() - extension;
                if (left < 0) { nearOrigin++; continue; } // Unsigned window start wraps in the release.
                long right = Math.addExact(site.end(), extension);
                long queryStart = Math.max(1, left - 2L * extension);
                long queryEnd = Math.min(Integer.MAX_VALUE, Math.addExact(right, 2L * extension));
                if (queryStart > dict.getSequence(ref).getSequenceLength()) continue;
                windows.computeIfAbsent(ref, k -> new ArrayList<>()).add(
                        new Window(left, right, site.strand().equals("-"), (int) queryStart, (int) queryEnd));
            }
            for (var entry : windows.entrySet()) scan(reader, entry.getKey(), entry.getValue(), depth, autosomes);
        }
        manifest.put("tss_retained", retained);
        manifest.put("tss_nonautosomal", nonautosomal);
        manifest.put("tss_excluded_by_bed", excluded);
        manifest.put("tss_absent_reference", absent);
        manifest.put("tss_window_starts_before_zero", nearOrigin);
        manifest.put("tss_extension_bp", extension);
        if (absent > 0) warnings.add(absent + " retained TSS annotations use references absent from the BAM. Check the assembly and reference names. These sites contribute zero coverage.");
        if (nearOrigin > 0) warnings.add(nearOrigin + " retained TSS windows start before the chromosome origin. These sites contribute zero coverage in ataqv 1.0.0.");
        return writeProfile(depth, width, retained, extension, out, warnings);
    }

    private static void scan(SamReader reader, int reference, List<Window> windows, long[] depth,
                             Set<String> autosomes) {
        windows.sort(Comparator.comparingInt(Window::queryStart));
        var queries = windows.stream().map(w -> new QueryInterval(reference, w.queryStart(), w.queryEnd()))
                .toArray(QueryInterval[]::new);
        var active = new ArrayList<Active>();
        int next = 0;
        // Merged queries preserve BAM order. Remember each name independently per site.
        try (var it = reader.query(QueryInterval.optimizeIntervals(queries), false)) {
            while (it.hasNext()) {
                var read = it.next();
                if (!AtaqvMetrics.isHqaa(read, autosomes)) continue;
                int start = read.getAlignmentStart();
                int end = Math.max(start, read.getAlignmentEnd());
                active.removeIf(a -> a.window().queryEnd() < start);
                while (next < windows.size() && windows.get(next).queryStart() <= end) {
                    var window = windows.get(next++);
                    if (window.queryEnd() >= start) active.add(new Active(window, new HashSet<>()));
                }
                for (var a : active) {
                    if (a.window().queryStart() <= end && a.seen().add(read.getReadName()))
                        addFragment(read, a.window(), depth);
                }
            }
        }
    }

    private static void addFragment(SAMRecord read, Window w, long[] depth) {
        long start = Math.min(read.getAlignmentStart(), read.getMateAlignmentStart()) - 1L;
        if (start < 0) return;
        long end = start + Math.abs((long) read.getInferredInsertSize());
        if (start >= w.right() || end < w.left() || (end == w.left() && start < end)) return;
        long lo = Math.max(start, w.left()), hi = Math.min(end, w.right());
        long first = Math.max(1, w.reverse() ? w.right() - hi : lo - w.left());
        long last = Math.min(depth.length - 2L, w.reverse() ? w.right() - lo : hi - w.left());
        if (first <= last) {
            depth[(int) first]++;
            depth[(int) last + 1]--;
        }
    }

    private static double writeProfile(long[] depth, int width, int count, int extension, Path out,
                                       List<String> warnings) throws IOException {
        try (var table = VariantScoreAnalysis.output(out, "tss-profile.tsv", "profile_position", "relative_position",
                "fragment_coverage", "normalized_coverage")) {
            if (count == 0) {
                warnings.add("No autosomal TSS passed the annotation filters. The release returns enrichment 0 and an empty profile. Check --autosomes, --tss and --exclude.");
                return 0;
            }
            for (int i = 1; i <= width; i++) depth[i] += depth[i - 1];
            double up = 0, down = 0;
            for (int i = 0; i < 100; i++) {
                up += (double) depth[i + 1] / count;
                down += (double) depth[width - i] / count;
            }
            double flank = (up / 100 + down / 100) / 2;
            double scale = 1 / flank;
            if (flank == 0) warnings.add("TSS flank coverage is zero. Normalized coverage and enrichment are NA. Check sequencing depth and the TSS assembly.");
            double enrichment = Double.NaN;
            for (int i = 1; i <= width; i++) {
                double value = ((double) depth[i] / count * scale) / (flank * scale);
                if (i == extension + 1) enrichment = value;
                table.printRecord(i, i - extension - 1, depth[i], Double.isFinite(value) ? Double.toString(value) : "NA");
            }
            return enrichment;
        }
    }
}
