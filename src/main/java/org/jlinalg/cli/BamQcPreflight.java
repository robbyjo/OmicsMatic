/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;

/**
 * Bounds checks for a private BamQC run with its default triplet filters.
 * The native scalars do not require these histogram and reference prerequisites.
 */
final class BamQcPreflight {
    private final SAMSequenceDictionary dictionary;
    private final Map<String, Window> coverage = new HashMap<>();
    private int previousContig = -1, previousStart;

    BamQcPreflight(SAMFileHeader header, Path reference) throws IOException {
        dictionary = header.getSequenceDictionary();
        if (dictionary.isEmpty()) throw new IOException("Upstream BamQC requires @SQ names and lengths.");
        checkFasta(reference);
    }

    // The executable advances through the FASTA once. Compare names literally, including any chr prefix.
    private void checkFasta(Path reference) throws IOException {
        int contig = -1;
        long length = 0;
        try (var in = Files.newBufferedReader(reference, StandardCharsets.US_ASCII)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.startsWith(">")) {
                    if (contig >= 0) checkLength(contig, length);
                    int end = 1;
                    while (end < line.length() && line.charAt(end) != ' ' && line.charAt(end) != '\t') end++;
                    contig++;
                    if (contig >= dictionary.size() || !dictionary.getSequence(contig).getSequenceName()
                            .equals(line.substring(1, end)))
                        throw new IOException("Supply a FASTA with the same contig names and order as the BAM @SQ lines.");
                    length = 0;
                } else {
                    if (contig < 0 || line.isEmpty())
                        throw new IOException("Supply an uncompressed FASTA starting with > and without blank lines.");
                    for (int i = 0; i < line.length(); i++)
                        if (!base(line.charAt(i)))
                            throw new IOException("Use an uncompressed reference FASTA with A/C/G/T/N bases only.");
                    length += line.length();
                }
            }
        } catch (java.nio.charset.CharacterCodingException e) {
            throw new IOException("Use an uncompressed ASCII reference FASTA.");
        }
        if (contig + 1 != dictionary.size())
            throw new IOException("Supply all BAM @SQ contigs in the reference FASTA.");
        checkLength(contig, length);
    }

    private void checkLength(int contig, long length) throws IOException {
        if (length == 0 || length != dictionary.getSequence(contig).getSequenceLength())
            throw new IOException("Supply a FASTA whose contig lengths match the BAM @SQ lines.");
    }

    private static boolean base(int b) {
        return switch (b) {
            case 'A', 'C', 'G', 'T', 'N', 'a', 'c', 'g', 't', 'n' -> true;
            default -> false;
        };
    }

    void validate(SAMRecord read, String id, boolean main) throws IOException {
        if (!read.getReadPairedFlag() || read.getFirstOfPairFlag() == read.getSecondOfPairFlag()
                || (read.getFlags() & ~0xfff) != 0
                || (read.getProperPairFlag() && (read.getReadUnmappedFlag() || read.getMateUnmappedFlag())))
            throw new IOException("For upstream BamQC supply consistent paired-end SAM flags.");
        int contig = read.getReferenceIndex();
        int start = read.getAlignmentStart();
        checkPosition(contig, start, read.getReadUnmappedFlag());
        checkPosition(read.getMateReferenceIndex(), read.getMateAlignmentStart(), read.getMateUnmappedFlag());
        int order = contig < 0 ? dictionary.size() : contig;
        if (order < previousContig || (order == previousContig && start < previousStart))
            throw new IOException("Coordinate-sort the BAM in @SQ order, with unplaced records last.");
        previousContig = order;
        previousStart = start;

        // The executable skips all histograms for these records, which may lack bases/qualities.
        if (read.isSecondaryAlignment() || read.getSupplementaryAlignmentFlag()) return;
        int length = read.getReadLength();
        if (length < 8 || length > 1000 || read.getBaseQualities().length != length)
            throw new IOException("Upstream BamQC requires 8 to 1000 bases and full qualities on each primary read.");
        for (byte b : read.getReadBases())
            if (!base(b)) throw new IOException("Supply A/C/G/T/N primary read sequences for upstream BamQC.");
        for (byte quality : read.getBaseQualities())
            if (quality < 0 || quality > 93)
                throw new IOException("Supply Phred base qualities from 0 to 93 on every primary read.");
        if (read.getReadUnmappedFlag()) {
            if (!read.getCigar().isEmpty())
                throw new IOException("For upstream BamQC supply unmapped primary reads with CIGAR *.");
            return;
        }
        if (read.getInferredInsertSize() == Integer.MIN_VALUE)
            throw new IOException("TLEN exceeds BamQC's signed absolute-value range.");

        // The default triplet filter reads AS before excluding clipped reads, on every chromosome.
        if (read.getProperPairFlag() && !read.getDuplicateReadFlag()
                && !read.getReadFailsVendorQualityCheckFlag() && read.getMappingQuality() >= 60)
            integerTag(read, "AS", 0, Integer.MAX_VALUE);
        int span = checkCigar(read, main);
        if (main && !read.getDuplicateReadFlag())
            coverage.computeIfAbsent(id, ignored -> new Window()).check(contig, start, span);
    }

    private void checkPosition(int contig, int pos, boolean unmapped) throws IOException {
        if (unmapped && contig == -1 && pos == 0) return;
        if (contig < 0 || contig >= dictionary.size() || pos <= 0
                || pos > dictionary.getSequence(contig).getSequenceLength())
            throw new IOException("Check read and mate coordinates against the BAM @SQ lengths.");
    }

    private static void integerTag(SAMRecord read, String tag, int min, int max) throws IOException {
        Object value = read.getAttribute(tag);
        if (!(value instanceof Integer || value instanceof Short || value instanceof Byte || value instanceof Long)
                || ((Number) value).longValue() < min || ((Number) value).longValue() > max)
            throw new IOException("For upstream BamQC supply integer " + tag + " within [" + min + ", " + max
                    + "] on eligible primary records.");
    }

    /**
     * Require an M at each aligned end. This leaves a flanking reference base on either side
     * of every internal query base inspected by the executable's unclipped triplet iterator.
     */
    private int checkCigar(SAMRecord read, boolean main) throws IOException {
        var elements = read.getCigar().getCigarElements();
        int left = 0, right = elements.size();
        if (left < right && elements.get(left).getOperator() == CigarOperator.H) left++;
        if (left < right && elements.get(right - 1).getOperator() == CigarOperator.H) right--;
        int leading = 0, trailing = 0;
        if (left < right && elements.get(left).getOperator() == CigarOperator.S)
            leading = elements.get(left++).getLength();
        if (left < right && elements.get(right - 1).getOperator() == CigarOperator.S)
            trailing = elements.get(--right).getLength();
        if (left >= right || elements.get(left).getOperator() != CigarOperator.M
                || elements.get(right - 1).getOperator() != CigarOperator.M)
            throw new IOException("Upstream BamQC requires a CIGAR beginning and ending in M after terminal clips.");

        int match = 0, inserted = 0, deleted = 0;
        for (int i = left; i < right; i++) {
            CigarElement element = elements.get(i);
            int n = element.getLength();
            if (n <= 0 || n > 1000) throw new IOException("Supply short-read CIGAR operations of 1 to 1000 bases.");
            switch (element.getOperator()) {
                case M -> match += n;
                case I -> inserted += n;
                case D -> deleted += n;
                default -> throw new IOException("Use M with internal I/D and optional terminal S/H in BamQC CIGARs.");
            }
        }
        int span = match + deleted;
        if (leading + match + inserted + trailing != read.getReadLength()
                || (long) read.getAlignmentStart() + span - 1 >
                dictionary.getSequence(read.getReferenceIndex()).getSequenceLength())
            throw new IOException("Check CIGAR read length and alignment span against the reference.");
        if (main && read.getAttribute("NM") != null)
            integerTag(read, "NM", inserted + deleted, inserted + deleted + match);
        // Reverse-strand CIGARs are reversed before coverage. Soft clips advance its cursor, insertions do not.
        return span + (read.getReadNegativeStrandFlag() ? trailing : leading);
    }

    /** Verify indices used by the upstream two-window coverage histogram separately for each lane. */
    private static final class Window {
        private int contig = -1, origin;

        void check(int ref, int start, int span) throws IOException {
            if (ref != contig || start - origin > 2000) {
                contig = ref;
                origin = start;
            } else if (start - origin > 1000 && start - origin < 2000) {
                origin += 1000;
            }
            // At exactly 2000 the executable neither resets nor advances, and would index past its buffer.
            if ((long) start - origin + span > 2000)
                throw new IOException("Alignment exceeds BamQC's two coverage windows. Use native scalar counts only.");
        }
    }
}
