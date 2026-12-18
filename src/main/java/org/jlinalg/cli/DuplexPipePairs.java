/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.nio.file.*;
import java.util.HashMap;
import java.util.Map;

/** P036 DuplexPipe filter_second_align.py, revision e7bbb9e48c41ddec2a87db557f1d937bfd6d5042. */
final class DuplexPipePairs {
    private DuplexPipePairs() { }

    /**
     * Emit R1 then R2 as each eligible template completes. As in the Python program the
     * original header is retained, even though the file now needs sorting before indexing.
     */
    static Map<String,Long> filter(Path input, Path output) throws IOException {
        if (Files.exists(output, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(output.toString());
        if (BlockCompressedInputStream.checkTermination(input)
                != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Restore the complete clipped BAM with its BGZF terminator");
        Path staged = Files.createTempFile(output.toAbsolutePath().getParent(), ".duplex-pairs-", ".bam");
        try {
            Map<String,Long> counts;
            try (SamReader reader = SamReaderFactory.makeDefault()
                    .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS)
                    .validationStringency(ValidationStringency.SILENT).open(input)) {
                if (reader.type() != SamReader.Type.BAM_TYPE && reader.type() != SamReader.Type.BAM_CSI_TYPE)
                    throw new IOException("Supply the coordinate-sorted clipped BAM");
                SAMFileHeader header = reader.getFileHeader();
                if (header.getSortOrder() != SAMFileHeader.SortOrder.coordinate || header.getSequenceDictionary().isEmpty())
                    throw new IOException("Supply a coordinate-sorted BAM with a sequence dictionary");
                try (var writer = new HornetRemapBamWriter(staged, header)) {
                    counts = select(reader, writer);
                }
            } catch (RuntimeException e) {
                throw new IOException("Check clipped BAM, tags and output permissions. " + e.getMessage(), e);
            }
            Files.move(staged, output);
            return counts;
        } finally {
            Files.deleteIfExists(staged);
        }
    }

    private static Map<String,Long> select(SamReader reader, SAMFileWriter writer) throws IOException {
        var waiting = new HashMap<String,SAMRecord>();
        long records = 0, unplaced = 0, excluded = 0, mismatch = 0, lowScore = 0, kept = 0;
        int lastRef = -1, lastStart = 0;
        for (SAMRecord rec : reader) {
            records++;
            // fetch() walks indexed reference sequences, omitting the no-coordinate tail.
            int ref = rec.getReferenceIndex(), start = rec.getAlignmentStart();
            if (ref == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX) {
                unplaced++;
                continue;
            }
            if (unplaced != 0 || ref < lastRef || (ref == lastRef && start < lastStart))
                throw new IOException("Coordinate order violated at record " + records + ". Sort the clipped BAM");
            lastRef = ref;
            lastStart = start;

            if ((rec.getFlags() & 0x2) == 0 || rec.isSecondaryOrSupplementary()) {
                excluded++;
                continue;
            }
            // Only the query name is used for pairing. MI is compared after the pair is formed.
            String name = rec.getReadName();
            SAMRecord mate = waiting.remove(name);
            if (mate == null) {
                waiting.put(name, rec);
                continue;
            }
            if (((mate.getFlags() ^ rec.getFlags()) & 0x40) == 0)
                throw new IOException("Repeated primary mate for " + name + ". Check clipped BAM read names and flags");
            boolean first = (rec.getFlags() & 0x40) != 0;
            SAMRecord r1 = first ? rec : mate, r2 = first ? mate : rec;
            if (!molecule(r1).equals(molecule(r2))) {
                mismatch++;
                continue;
            }
            // Evaluate both before testing either score, including missing-tag errors.
            double minimum = Math.min(difference(r1), difference(r2));
            if (minimum <= 50) {
                lowScore++;
                continue;
            }
            writer.addAlignment(r1);
            writer.addAlignment(r2);
            kept++;
        }
        return Map.of("input_records", records, "unplaced_records", unplaced,
                "excluded_flag_records", excluded, "orphan_records", (long) waiting.size(),
                "matched_pairs", kept + mismatch + lowScore, "mi_mismatch_pairs", mismatch,
                "score_rejected_pairs", lowScore, "kept_pairs", kept, "output_records", 2 * kept);
    }

    private static Object molecule(SAMRecord read) throws IOException {
        Object value = read.getAttribute("MI");
        if (value instanceof String || value instanceof Character) return value.toString();
        if (value instanceof Number n && Double.isFinite(n.doubleValue())) return n.doubleValue();
        throw new IOException("Missing or invalid MI for " + read.getReadName() + ". Supply molecularly tagged reads");
    }

    private static double difference(SAMRecord read) throws IOException {
        return score(read, "AS") - score(read, "XS");
    }

    private static double score(SAMRecord read, String tag) throws IOException {
        Object value = read.getAttribute(tag);
        if (value == null && tag.equals("XS")) return 0;
        if (value instanceof Number n && Double.isFinite(n.doubleValue())) return n.doubleValue();
        throw new IOException("Missing or invalid " + tag + " for " + read.getReadName()
                + ". Check alignment score tags in the clipped BAM");
    }
}
