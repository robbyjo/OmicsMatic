/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import static org.jlinalg.cli.AtaqvReadCounts.Field.*;

final class AtaqvMetrics {
    private AtaqvMetrics() {}

    static Set<String> autosomes(String organism, Path override) throws IOException {
        Set<String> names = new HashSet<>();
        if (override != null) {
            try (var input = CellectGeneMap.open(override)) {
                String line;
                while ((line = input.readLine()) != null) {
                    if (!line.isBlank()) names.addAll(List.of(line.strip().split("\\s+")));
                }
            }
            if (names.isEmpty()) throw new IOException("No autosomes in " + override + ". Supply one reference name per line.");
        } else {
            List<String> basic = new ArrayList<>();
            String[] roman = "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI".split(" ");
            switch (organism) {
                case "human", "mouse", "rat" -> {
                    int last = organism.equals("human") ? 22 : organism.equals("mouse") ? 19 : 20;
                    for (int i = 1; i <= last; i++) basic.add(Integer.toString(i));
                }
                case "fly" -> basic.addAll(List.of("2L", "2R", "3L", "3R", "4"));
                case "worm" -> basic.addAll(List.of(roman).subList(0, 5));
                case "yeast" -> basic.addAll(List.of(roman));
                default -> throw new IOException("Unknown organism " + organism + ". Supply --autosomal-reference-file or choose human, mouse, rat, fly, worm or yeast.");
            }
            for (String chrom : basic) {
                names.add(chrom);
                names.add("chr" + chrom);
            }
        }
        return Set.copyOf(names);
    }

    /** The separate 1.0.0 indexed TSS scan uses this predicate before any read diagnoses. */
    static boolean isHqaa(SAMRecord read, Set<String> autosomes) {
        int flags = read.getFlags();
        int disqualifying = 0x4 | 0x8 | 0x100 | 0x400 | 0x800;
        return (flags & 3) == 3 && (flags & disqualifying) == 0 && read.getMappingQuality() >= 30
                && read.getReferenceIndex() >= 0 && autosomes.contains(read.getReferenceName());
    }

    static Result collect(Path bam, Path peaksFile, List<Path> exclusions, Set<String> autosomes,
                          String mitochondrial, String name, boolean ignoreReadGroups) throws IOException {
        var warnings = new ArrayList<String>();
        var peaks = new AtaqvPeaks(peaksFile, autosomes, AtaqvBed.exclusions(exclusions));
        String fallback = name == null || name.isEmpty() ? bam.getFileName().toString() : name;
        checkGroup(fallback);
        Map<String, AtaqvReadCounts> groups = new TreeMap<>(AtaqvPeaks::natural);
        Set<String> declared = new HashSet<>();
        // htslib reads anomalous flags and undefined RG tags, which are themselves QC inputs.
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
        try (var reader = factory.open(bam)) {
            if (!ignoreReadGroups) reader.getFileHeader().getReadGroups().forEach(rg -> declared.add(rg.getId()));
            boolean fallbackDeclared = declared.isEmpty() || declared.contains(fallback);
            for (var read : reader) {
                String id = ignoreReadGroups ? null : read.getStringAttribute("RG");
                boolean noTag = id == null;
                if (noTag) id = fallback;
                else checkGroup(id);
                var counts = groups.get(id);
                if (counts == null) {
                    if (noTag && !fallbackDeclared) {
                        throw new IOException("Untagged BAM record with @RG declarations and no group named " + fallback
                                + ". Use --ignore-read-groups to pool records or repair RG tags before a grouped analysis.");
                    }
                    counts = new AtaqvReadCounts(peaks.ordered.size());
                    groups.put(id, counts);
                    if (!noTag && !declared.contains(id)) warnings.add("Read group " + id + " occurs in records but lacks an @RG header. Its metrics are reported separately.");
                }
                counts.accept(read, autosomes, mitochondrial, peaks);
            }
        }
        for (String id : declared.stream().sorted().toList()) {
            if (!groups.containsKey(id)) warnings.add("Header read group " + id + " has no records and was omitted.");
        }
        if (groups.isEmpty()) warnings.add("The BAM contains no records. Supply a populated BAM for reportable metrics.");
        if (peaksFile != null && peaks.ordered.isEmpty()) warnings.add("No peaks remain after autosome and exclusion filters. Check reference names and BED coordinates.");
        for (var entry : groups.entrySet()) {
            var g = entry.getValue();
            g.finish();
            if (g.get(HQAA) == 0) warnings.add("Group " + entry.getKey() + " has zero HQAA. Check pairing, duplicate flags, MAPQ and autosome names.");
            if (g.get(HQAA_IN_PEAKS) > g.get(HQAA)) warnings.add("Overlapping peaks yield multiple assignments per alignment for group " + entry.getKey() + ". Its ataqv peak fraction exceeds one.");
        }
        return new Result(groups, peaks, warnings, peaksFile != null);
    }

    private static void checkGroup(String group) throws IOException {
        if (group.isBlank() || group.chars().anyMatch(Character::isISOControl)) {
            throw new IOException("Read group and sample identifiers must be nonempty single-line TSV values.");
        }
    }

    private static String number(double value) { return Double.isFinite(value) ? Double.toString(value) : "NA"; }
    private static double ratio(double a, double b) { return b == 0 ? Double.NaN : a / b; }

    static final class Result {
        private final Map<String, AtaqvReadCounts> counts;
        private final AtaqvPeaks peaks;
        private final List<String> warnings;
        private final boolean peaksRequested;

        Result(Map<String, AtaqvReadCounts> counts, AtaqvPeaks peaks, List<String> warnings, boolean peaksRequested) {
            this.counts = counts;
            this.peaks = peaks;
            this.warnings = List.copyOf(warnings);
            this.peaksRequested = peaksRequested;
        }

        Set<String> groups() { return java.util.Collections.unmodifiableSet(counts.keySet()); }
        List<String> warnings() { return warnings; }
        void write(Path dir) throws IOException { write(dir, null); }

        void write(Path dir, Double tssEnrichment) throws IOException {
            try (var metrics = Files.newBufferedWriter(dir.resolve("metrics.tsv"));
                 var fragments = Files.newBufferedWriter(dir.resolve("fragment-lengths.tsv"));
                 var mapq = Files.newBufferedWriter(dir.resolve("mapq.tsv"));
                 var sites = Files.newBufferedWriter(dir.resolve("peaks.tsv"))) {
                var fields = AtaqvReadCounts.Field.values();
                metrics.write("group");
                for (var field : fields) metrics.write("\t" + field.name().toLowerCase(Locale.ROOT));
                metrics.write("\tmean_mapq\tmedian_mapq\tshort_mononucleosomal_ratio\ttotal_peaks\ttotal_peak_territory"
                        + "\tduplicate_fraction_in_peaks\tduplicate_fraction_not_in_peaks\tpeak_duplicate_ratio"
                        + "\thqaa_overlapping_peaks_percent\tfrip");
                if (tssEnrichment != null) metrics.write("\ttss_enrichment");
                metrics.write("\n");
                fragments.write("group\tfragment_length\tread_count\tfraction_of_all_reads\n");
                mapq.write("group\tmapq\tread_count\n");
                sites.write("group\tchrom\tstart\tend\tname\toverlapping_hqaa\tterritory\n");
                for (var group : counts.entrySet()) {
                    String id = group.getKey();
                    var g = group.getValue();
                    metrics.write(id);
                    for (var field : fields) metrics.write("\t" + g.get(field));
                    double in = ratio(g.get(DUPLICATES_IN_PEAKS), g.get(PPM_IN_PEAKS));
                    double outside = ratio(g.get(DUPLICATES_NOT_IN_PEAKS), g.get(PPM_NOT_IN_PEAKS));
                    double f = ratio(g.get(HQAA_IN_PEAKS), g.get(HQAA));
                    metrics.write("\t" + number(g.meanMapq()) + "\t" + number(g.medianMapq())
                            + "\t" + number(ratio(g.get(HQAA_TF_COUNT), g.get(HQAA_MONONUCLEOSOMAL_COUNT)))
                            + "\t" + peaks.ordered.size() + "\t" + peaks.territory
                            + "\t" + number(in) + "\t" + number(outside) + "\t" + number(ratio(outside, in))
                            + "\t" + number(100 * f) + "\t" + (peaksRequested ? number(f) : "NA"));
                    if (tssEnrichment != null) metrics.write("\t" + number(tssEnrichment));
                    metrics.write("\n");
                    writeDistributions(fragments, mapq, sites, id, g);
                }
            }
        }

        private void writeDistributions(BufferedWriter fragments, BufferedWriter mapq, BufferedWriter sites,
                                        String id, AtaqvReadCounts g) throws IOException {
            for (int length = 0; length < g.fragments.length; length++) {
                long count = g.fragments[length];
                fragments.write(id + "\t" + length + "\t" + count + "\t" + number(ratio(count, g.get(TOTAL_READS))) + "\n");
            }
            for (int q = 0; q < g.mapq.length; q++) {
                if (g.mapq[q] > 0) mapq.write(id + "\t" + q + "\t" + g.mapq[q] + "\n");
            }
            // At identical coordinates the source orders by final count, then natural name.
            int first = 0;
            while (first < peaks.ordered.size()) {
                int end = first + 1;
                var region = peaks.ordered.get(first).region();
                while (end < peaks.ordered.size()) {
                    var next = peaks.ordered.get(end).region();
                    if (!next.chrom().equals(region.chrom()) || next.start() != region.start() || next.end() != region.end()) break;
                    end++;
                }
                var block = peaks.ordered.subList(first, end);
                if (end > first + 1) {
                    block = new ArrayList<>(block);
                    block.sort(Comparator.comparingLong((AtaqvPeaks.Entry peak) -> g.peakHits[peak.index()])
                            .thenComparing(peak -> peak.region().name(), AtaqvPeaks::natural));
                }
                for (var peak : block) {
                    var r = peak.region();
                    sites.write(id + "\t" + r.chrom() + "\t" + r.start() + "\t" + r.end() + "\t" + r.name()
                            + "\t" + g.peakHits[peak.index()] + "\t" + (r.end() - r.start()) + "\n");
                }
                first = end;
            }
        }
    }
}
