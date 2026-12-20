/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

import static htsjdk.samtools.util.BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK;
import static java.nio.file.StandardOpenOption.CREATE_NEW;

/** Independent implementation of the first thirteen BamQC per-read-group scalars. */
final class BamQcCounts {
    private BamQcCounts() {}

    record Lane(String sample, String lane, Map<String, Long> counts) {
        Lane {
            counts = Collections.unmodifiableMap(new LinkedHashMap<>(counts));
        }
    }

    private static final class Counts {
        long primary, first, bases, supplementary, duplicate, failed, secondary;
        long bothUnmapped, firstUnmapped, secondUnmapped, mapped, sameStrand, proper, mainProper;

        void add(SAMRecord read, boolean main) throws IOException {
            // Both flags can be present. Neither class contributes bases, duplicates or QC failures.
            if (read.getSupplementaryAlignmentFlag()) {
                supplementary++;
                return;
            }
            if (read.isSecondaryAlignment()) {
                secondary++;
                return;
            }
            if (!read.getReadPairedFlag() || read.getFirstOfPairFlag() == read.getSecondOfPairFlag())
                throw new IOException("Supply paired-end primary BAM records with exactly one of the R1/R2 flags.");
            if (read.getReadLength() == 0)
                throw new IOException("Supply sequence bases for every primary BAM record.");

            primary++;
            bases = Math.addExact(bases, read.getReadLength());
            if (read.getDuplicateReadFlag()) duplicate++;
            if (read.getReadFailsVendorQualityCheckFlag()) failed++;
            if (read.getSecondOfPairFlag()) {
                if (read.getReadUnmappedFlag()) secondUnmapped++;
                return;
            }
            first++;
            if (read.getReadUnmappedFlag()) {
                firstUnmapped++;
                if (read.getMateUnmappedFlag()) bothUnmapped++;
            }
            if (read.getProperPairFlag()) {
                proper++;
                if (read.getReadNegativeStrandFlag() == read.getMateNegativeStrandFlag()) sameStrand++;
            }
            // BamQC uses the current R1 reference even when R1 is unmapped but placed.
            if (main && !read.getDuplicateReadFlag()) {
                if (!read.getReadUnmappedFlag() || !read.getMateUnmappedFlag()) mapped++;
                if (read.getProperPairFlag()) mainProper++;
            }
        }

        Map<String, Long> values() {
            var result = new LinkedHashMap<String, Long>();
            result.put("total_read_pairs", primary / 2);
            result.put("total_bps", bases);
            result.put("supplementary_alignments", supplementary);
            result.put("marked_duplicate", duplicate);
            result.put("QC_failed", failed);
            result.put("not_primary_alignment", secondary);
            result.put("both_reads_unmapped", bothUnmapped);
            result.put("first_read_unmapped", firstUnmapped);
            result.put("second_read_unmapped", secondUnmapped);
            result.put("first_and_or_second_read_mapped", mapped);
            result.put("FF_RR_oriented_pairs", sameStrand);
            result.put("total_proper_pairs", proper);
            result.put("total_proper_pairs_autosome", mainProper);
            return result;
        }
    }

    private static final List<String> KEYS = List.copyOf(new Counts().values().keySet());

    static List<Lane> count(Path bam, List<String> chromosomes, List<String> warnings) throws IOException {
        return scan(bam, chromosomes, warnings, null);
    }

    /** The four-argument form also checks suitability for the original executable's default options. */
    static List<Lane> count(Path bam, List<String> chromosomes, List<String> warnings, Path reference)
            throws IOException {
        if (reference == null) throw new IOException("Supply the matching uncompressed reference FASTA for BamQC.");
        return scan(bam, chromosomes, warnings, reference);
    }

    private static List<Lane> scan(Path bam, List<String> chromosomes, List<String> warnings, Path reference)
            throws IOException {
        long records = 0;
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
        try {
            if (BlockCompressedInputStream.checkTermination(bam) != HAS_TERMINATOR_BLOCK)
                throw new IOException("Supply a complete BAM including its final BGZF EOF block.");
            try (SamReader reader = factory.open(bam)) {
                if (reader.type() != SamReader.Type.BAM_TYPE && reader.type() != SamReader.Type.BAM_CSI_TYPE)
                    throw new IOException("Supply a BAM file for lane counting.");
                SAMFileHeader header = reader.getFileHeader();
                var lanes = new TreeMap<String, Counts>();
                String sample = null;
                for (SAMReadGroupRecord group : header.getReadGroups()) {
                    if (!validLabel(group.getId()) || !validLabel(group.getSample()))
                        throw new IOException("Supply nonblank printable ASCII @RG ID and SM values without padding.");
                    if (sample != null && !sample.equals(group.getSample()))
                        throw new IOException("Mixed samples in @RG headers. Supply one sample per BAM.");
                    sample = group.getSample();
                    if (lanes.put(group.getId(), new Counts()) != null)
                        throw new IOException("Supply unique @RG ID values for every lane.");
                }
                if (lanes.isEmpty()) throw new IOException("Supply a BAM with @RG ID and SM headers.");
                BitSet selected = select(header, chromosomes, warnings);
                var check = reference == null ? null : new BamQcPreflight(header, reference);
                for (SAMRecord read : reader) {
                    records++;
                    if (!(read.getAttribute("RG") instanceof String id) || !lanes.containsKey(id))
                        throw new IOException("Every record must have an RG:Z tag matching a declared @RG ID.");
                    int ref = read.getReferenceIndex();
                    boolean main = ref >= 0 && selected.get(ref);
                    lanes.get(id).add(read, main);
                    if (check != null) check.validate(read, id, main);
                }
                return finish(sample, lanes, warnings, check != null);
            }
        } catch (RuntimeException e) {
            // HTSJDK exceptions can include complete records, tags, sample IDs and source paths.
            throw new IOException("Cannot decode BAM after " + records
                    + " records. Check BAM integrity, header, @RG and RG:Z tags, flags, coordinates and CIGAR.");
        }
    }

    private static boolean validLabel(String value) {
        return value != null && !value.isBlank() && value.equals(value.strip())
                && value.chars().allMatch(c -> c >= 32 && c <= 126);
    }

    private static BitSet select(SAMFileHeader header, List<String> chromosomes, List<String> warnings)
            throws IOException {
        Set<String> names = new HashSet<>();
        if (chromosomes.isEmpty()) {
            for (int i = 1; i <= 22; i++) names.add("chr" + i);
        } else {
            for (String name : chromosomes) {
                if (!validLabel(name) || name.contains(" ") || name.contains(",") || !names.add(name))
                    throw new IOException("Supply distinct chromosome names without commas or whitespace.");
            }
        }
        BitSet result = new BitSet();
        for (SAMSequenceRecord seq : header.getSequenceDictionary().getSequences())
            if (names.contains(seq.getSequenceName())) result.set(seq.getSequenceIndex());
        if (result.isEmpty())
            warnings.add("No selected chromosomes match the BAM dictionary. Check exact names (default chr1 to chr22). "
                    + "Both main-chromosome counts are zero.");
        else if (!chromosomes.isEmpty() && result.cardinality() < names.size())
            warnings.add("Some selected chromosomes are absent from the BAM dictionary. Check exact names.");
        return result;
    }

    private static List<Lane> finish(String sample, Map<String, Counts> lanes, List<String> warnings,
                                     boolean run) throws IOException {
        var result = new ArrayList<Lane>();
        int empty = 0, unbalanced = 0;
        for (var entry : lanes.entrySet()) {
            Counts c = entry.getValue();
            if (Math.max(c.primary, Math.max(c.secondary, c.supplementary)) > 0xffff_ffffL)
                throw new IOException("Lane exceeds BamQC's unsigned 32-bit record counters. Split the BAM by lane subset.");
            if (c.primary == 0) empty++;
            if (c.first != c.primary - c.first) unbalanced++;
            result.add(new Lane(sample, entry.getKey(), c.values()));
        }
        if (run && (empty > 0 || unbalanced > 0))
            throw new IOException("For upstream BamQC supply both primary mates in equal numbers in every lane.");
        if (empty > 0)
            warnings.add(empty + " declared lane(s) have no primary reads. Check the RG tags and input selection.");
        if (unbalanced > 0)
            warnings.add(unbalanced + " lane(s) have unequal primary R1/R2 counts. Check for omitted mates. "
                    + "BamQC reports primary records divided by two, rounded down.");
        return List.copyOf(result);
    }

    static void write(List<Lane> lanes, Path tsv) throws IOException {
        boolean created = false;
        try (var out = Files.newBufferedWriter(tsv, CREATE_NEW)) {
            created = true;
            out.write("sample_id\tlane\t" + String.join("\t", KEYS) + "\n");
            for (Lane lane : lanes) {
                if (!validLabel(lane.sample()) || !validLabel(lane.lane()) || !lane.counts().keySet().equals(Set.copyOf(KEYS)))
                    throw new IOException("Invalid BamQC lane or counter names.");
                out.write(lane.sample() + "\t" + lane.lane());
                for (String key : KEYS) {
                    Long value = lane.counts().get(key);
                    if (value == null || value < 0) throw new IOException("Invalid BamQC scalar value.");
                    out.write("\t" + value);
                }
                out.write('\n');
            }
        } catch (IOException | RuntimeException error) {
            if (created) {
                try {
                    Files.deleteIfExists(tsv);
                } catch (IOException cleanup) {
                    error.addSuppressed(cleanup);
                }
            }
            throw error;
        }
    }
}
