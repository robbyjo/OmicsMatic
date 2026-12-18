/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** P027 gene-body windows in zero-based, half-open genomic coordinates. */
final class ClapCoverage {
    private static final int WIDTH = 100;
    private static final int SHIFT = 10;

    private ClapCoverage() {}

    private static final class Gene {
        final String chrom;
        final String id;
        final int start;
        final int end;
        final long[] counts;
        long lastRecord;
        int lastWindow;

        Gene(String chrom, String id, int start, int end) {
            this.chrom = chrom;
            this.id = id;
            this.start = start;
            this.end = end;
            this.counts = new long[(end - start - 1) / WIDTH + 1];
        }

        // Alignment blocks within a single record arrive in increasing reference order.
        // A splice, deletion or insertion can leave several blocks in the same window.
        int count(long record, int from, int to) {
            if (from >= end || to <= start) return 0;
            int first = (Math.max(start, from) - start) / WIDTH;
            int last = (Math.min(end, to) - 1 - start) / WIDTH;
            if (lastRecord == record) first = Math.max(first, lastWindow + 1);
            if (first > last) return 0;
            for (int i = first; i <= last; i++) counts[i]++;
            lastWindow = last;
            lastRecord = record;
            return last - first + 1;
        }
    }

    /** Only occupied 1,024-base genomic bins receive a list. No per-base or per-read storage. */
    private static final class Index {
        final List<Gene> ordered = new ArrayList<>();
        final Map<String, Map<Integer, List<Gene>>> bins = new HashMap<>();

        void add(Gene gene) {
            ordered.add(gene);
            var contig = bins.computeIfAbsent(gene.chrom, key -> new HashMap<>());
            for (int i = gene.start >>> SHIFT; i <= ((gene.end - 1) >>> SHIFT); i++)
                contig.computeIfAbsent(i, key -> new ArrayList<>()).add(gene);
        }

        long count(String chrom, long record, int from, int to) {
            var contig = bins.get(chrom);
            if (contig == null) return 0;
            long hits = 0;
            int first = from >>> SHIFT;
            for (int i = first; i <= ((to - 1) >>> SHIFT); i++) {
                var entries = contig.get(i);
                if (entries == null) continue;
                for (Gene gene : entries) {
                    // Visit the entire block only in its first bin shared with this gene.
                    if (i == first || i == (gene.start >>> SHIFT)) hits += gene.count(record, from, to);
                }
            }
            return hits;
        }
    }

    private static int coordinate(String field, int line) throws IOException {
        if (!field.isEmpty() && field.chars().allMatch(c -> c >= '0' && c <= '9')) {
            try {
                return Integer.parseInt(field);
            } catch (NumberFormatException ex) {
                throw new IOException("BED coordinate exceeds supported range on line " + line, ex);
            }
        }
        throw new IOException("Use unsigned integer BED coordinates on line " + line);
    }

    private static Index readGenes(Path bed, SAMSequenceDictionary dict) throws IOException {
        var index = new Index();
        var ids = new HashSet<String>();
        try (var reader = FollowupSupport.textReader(bed)) {
            String line;
            int n = 0;
            while ((line = reader.readLine()) != null) {
                n++;
                String[] f = line.split("\t", -1);
                if (f.length != 4 || f[3].isBlank() || !f[3].equals(f[3].strip())
                        || f[3].indexOf('\0') >= 0 || f[3].indexOf('\uFFFD') >= 0)
                    throw new IOException("Expected BED4 chromosome, start, end and gene ID on line " + n);
                var sequence = dict.getSequence(f[0]);
                if (sequence == null || !f[0].equals(sequence.getSequenceName()))
                    throw new IOException("BED chromosome on line " + n + " must match a BAM @SQ name exactly");
                int start = coordinate(f[1], n);
                int end = coordinate(f[2], n);
                if (start >= end || end > sequence.getSequenceLength())
                    throw new IOException("BED line " + n + " must satisfy 0 <= start < end <= contig length");
                if (!ids.add(f[3])) throw new IOException("Duplicate gene ID on line " + n + ". Provide one body per gene");
                index.add(new Gene(f[0], f[3], start, end));
            }
        }
        if (index.ordered.isEmpty()) throw new IOException("Provide at least one gene body in a headerless BED4 file");
        return index;
    }

    private static long write(Index index, Path path) throws IOException {
        long windows = 0;
        try (var out = Files.newBufferedWriter(path, StandardOpenOption.CREATE_NEW)) {
            out.write("chrom\tstart\tend\tgene\treads\n");
            for (Gene gene : index.ordered) {
                long start = gene.start;
                for (long reads : gene.counts) {
                    long end = Math.min(gene.end, start + WIDTH);
                    out.write(gene.chrom + "\t" + start + "\t" + end + "\t" + gene.id + "\t" + reads + "\n");
                    start = end;
                    windows++;
                }
            }
        }
        return windows;
    }

    static Map<String, Long> run(Path bam, Path genes, Path dest, List<String> warnings) throws IOException {
        long records = 0, mapped = 0, nonprimary = 0, duplicates = 0, eligible = 0, overlapping = 0, hits = 0;
        Index index;
        try {
            if (BlockCompressedInputStream.checkTermination(bam)
                    != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
                throw new IOException("BAM lacks its complete BGZF terminator. Restore the original file");
            var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                    .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
            try (var stream = Files.newInputStream(bam); var reader = factory.open(SamInputResource.of(stream))) {
                if (reader.type() != SamReader.Type.BAM_TYPE) throw new IOException("Expected binary BAM input");
                var dict = reader.getFileHeader().getSequenceDictionary();
                if (dict.isEmpty()) throw new IOException("BAM needs an @SQ sequence dictionary");
                index = readGenes(genes, dict);
                for (var read : reader) {
                    records++;
                    if (read.getReadUnmappedFlag()) continue;
                    mapped++;
                    if (read.isSecondaryOrSupplementary()) { nonprimary++; continue; }
                    if (read.getDuplicateReadFlag()) { duplicates++; continue; }
                    eligible++;
                    int length = dict.getSequence(read.getReferenceIndex()).getSequenceLength();
                    int start = read.getAlignmentStart();
                    if (start < 1 || read.getAlignmentEnd() < start || read.getAlignmentEnd() > length
                            || read.getAlignmentBlocks().isEmpty())
                        throw new IOException("Missing aligned bases or out-of-bounds position on BAM record " + records);
                    long touched = 0;
                    for (var block : read.getAlignmentBlocks()) {
                        int from = block.getReferenceStart() - 1;
                        int to = Math.addExact(from, block.getLength());
                        if (from < 0 || to > length || to <= from)
                            throw new IOException("Invalid aligned block on BAM record " + records);
                        touched += index.count(read.getReferenceName(), records, from, to);
                    }
                    if (touched > 0) overlapping++;
                    hits = Math.addExact(hits, touched);
                }
            }
        } catch (RuntimeException ex) {
            throw new IOException("Invalid BAM data near record " + (records + 1) + ". Check the header and alignments", ex);
        }
        warnings.add("WARNING. Counts assume unstranded primary mapped nonduplicate reads. Mates count separately. "
                + "Only aligned bases count. Each record contributes once per overlapping gene window. "
                + "Do not normalize by the sum of these counts.");
        if (overlapping == 0)
            warnings.add("WARNING. No eligible reads overlapped gene windows. Check the BAM, gene bodies and assembly "
                    + "before interpreting the zero counts.");
        var totals = new LinkedHashMap<String, Long>();
        totals.put("input_records", records);
        totals.put("mapped_records", mapped);
        totals.put("nonprimary_mapped_records", nonprimary);
        totals.put("duplicate_primary_mapped_records", duplicates);
        totals.put("eligible_reads", eligible);
        totals.put("reads_overlapping_windows", overlapping);
        totals.put("window_overlaps", hits);
        totals.put("genes", (long) index.ordered.size());
        totals.put("output_rows", write(index, dest.resolve("windows.tsv")));
        return totals;
    }
}
