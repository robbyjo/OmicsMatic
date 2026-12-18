/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.jlinalg.sequence.FastaIndexes;

/** Validate a single-sample alignment, both supplied indexes and optional repeat intervals. */
final class PbsvInput {
    private PbsvInput() {}

    static String validate(Path bam, Path index, Path fasta, Path fai, Path bed) throws IOException {
        return validateSingleSample(bam, index, fasta, fai, bed, true);
    }

    static String validateSingleSample(Path bam, Path index, Path fasta, Path fai, Path bed,
                                       boolean requireReadGroups) throws IOException {
        Map<String, Integer> reference = reference(fasta, fai);
        if (bed != null) intervals(bed, reference);
        try {
            if (BlockCompressedInputStream.checkTermination(bam)
                    != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
                throw new IOException("Incomplete BAM. Restore the complete file including its BGZF terminator");
            checkIndex(index);
            // HTSJDK requires SM even when a caller gets its sample name separately. In that
            // case inspect accumulated header errors and explicitly validate every record below.
            var mode = requireReadGroups ? ValidationStringency.STRICT : ValidationStringency.SILENT;
            var factory = SamReaderFactory.makeDefault().validationStringency(mode)
                    .setUseAsyncIo(false).enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS,
                            SamReaderFactory.Option.INCLUDE_SOURCE_IN_RECORDS,
                            SamReaderFactory.Option.DONT_MEMORY_MAP_INDEX);
            // The strict header parser can throw before returning a reader. Own the streams
            // separately so a rejected header cannot leave either input locked on Windows.
            try (var data = new htsjdk.samtools.seekablestream.SeekableFileStream(bam.toFile());
                 var offsets = new htsjdk.samtools.seekablestream.SeekableFileStream(index.toFile());
                 var reader = factory.open(SamInputResource.of(data).index(offsets))) {
                if ((reader.type() != SamReader.Type.BAM_TYPE && reader.type() != SamReader.Type.BAM_CSI_TYPE)
                        || !reader.hasIndex())
                    throw new IOException("Supply a BAM and the matching .bai or .csi index");
                SAMFileHeader header = reader.getFileHeader();
                if (!requireReadGroups) {
                    for (var error : header.getValidationErrors()) {
                        if (error.getType() != SAMValidationError.Type.HEADER_RECORD_MISSING_REQUIRED_TAG
                                || !error.getMessage().startsWith("Error parsing SAM header. @RG line missing SM tag."))
                            throw new IOException("Invalid BAM header. Check " + error.getType());
                    }
                }
                if (header.getSortOrder() != SAMFileHeader.SortOrder.coordinate)
                    throw new IOException("Coordinate-sort the BAM and rebuild its index");
                var sequences = header.getSequenceDictionary();
                if (sequences.size() != reference.size()) throw new IOException("BAM and FASTA contig counts differ");
                int i = 0;
                for (var entry : reference.entrySet()) {
                    var seq = sequences.getSequence(i++);
                    if (!seq.getSequenceName().equals(entry.getKey()) || seq.getSequenceLength() != entry.getValue())
                        throw new IOException("BAM and FASTA contig names, order or lengths differ at " + entry.getKey());
                }
                String sample = null;
                var ids = new HashSet<String>();
                for (SAMReadGroupRecord group : header.getReadGroups()) {
                    String id = group.getId(), sm = group.getSample();
                    if (id == null || id.isBlank() || !ids.add(id))
                        throw new IOException("BAM @RG IDs must be nonempty and unique");
                    if (!requireReadGroups && sm == null) continue;
                    if (sm == null || sm.isBlank() || !sm.equals(sm.strip()) || sm.chars().anyMatch(Character::isISOControl)
                            || (sample != null && !sample.equals(sm)))
                        throw new IOException(requireReadGroups ? "All BAM @RG lines must name the same nonempty SM sample"
                                : "All supplied BAM SM fields must name the same nonempty sample");
                    sample = sm;
                }
                if (requireReadGroups && sample == null) throw new IOException("Supply BAM @RG lines with ID and SM fields");
                checkRecords(reader, ids, sequences, requireReadGroups);
                return sample;
            }
        } catch (RuntimeException ex) {
            throw new IOException("Invalid BAM or index. Check record integrity, read groups and index correspondence. "
                    + ex.getMessage(), ex);
        }
    }

    private static Map<String, Integer> reference(Path fasta, Path fai) throws IOException {
        var result = new LinkedHashMap<String, Integer>();
        try (var in = Files.newBufferedReader(fai)) {
            for (var seq : FastaIndexes.build(fasta)) {
                String expected = seq.getContig() + "\t" + seq.getSize() + "\t" + seq.getLocation()
                        + "\t" + seq.getBasesPerLine() + "\t" + seq.getBytesPerLine();
                if (!expected.equals(in.readLine()))
                    throw new IOException("Rebuild the .fai for this uncompressed FASTA. Index differs at " + seq.getContig());
                result.put(seq.getContig(), Math.toIntExact(seq.getSize()));
            }
            if (in.readLine() != null) throw new IOException("Unexpected extra FASTA index rows");
        } catch (RuntimeException ex) {
            throw new IOException("Invalid reference FASTA or unsupported contig length", ex);
        }
        return result;
    }

    private static void intervals(Path bed, Map<String, Integer> reference) throws IOException {
        try (var in = FollowupSupport.textReader(bed)) {
            long row = 0;
            boolean found = false;
            for (String s; (s = in.readLine()) != null;) {
                row++;
                if (s.isBlank() || s.startsWith("#")) continue;
                String[] fields = s.split("\t", 4);
                Integer length = reference.get(fields[0]);
                if (fields.length < 3 || length == null || !fields[1].matches("[0-9]+") || !fields[2].matches("[0-9]+"))
                    throw new IOException("Check BED contig and tab-separated start and end on line " + row);
                try {
                    int start = Integer.parseInt(fields[1]), end = Integer.parseInt(fields[2]);
                    if (end <= start || end > length) throw new IOException("Invalid half-open BED interval on line " + row);
                } catch (NumberFormatException e) {
                    throw new IOException("BED coordinate exceeds capacity on line " + row, e);
                }
                found = true;
            }
            if (!found) throw new IOException("No repeat intervals in BED. Omit this option or provide a populated file");
        }
    }

    private static void checkIndex(Path file) throws IOException {
        String name = file.getFileName().toString().toLowerCase(Locale.ROOT);
        boolean csi = name.endsWith(".csi");
        if (!csi && !name.endsWith(".bai")) throw new IOException("Choose a .bai or .csi BAM index");
        try (var raw = new BufferedInputStream(Files.newInputStream(file))) {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            try (InputStream in = gzip ? new GZIPInputStream(raw) : raw) {
                byte[] magic = csi ? new byte[]{'C','S','I',1} : new byte[]{'B','A','I',1};
                if (!Arrays.equals(magic, in.readNBytes(4)))
                    throw new IOException("Invalid BAM index format. Rebuild the matching .bai or .csi");
            }
        }
    }

    // Compare the ordered BGZF virtual offsets for every mapped record, avoiding a copy of the reads.
    private static final class Offsets {
        private final MessageDigest hash;
        private long count;
        Offsets() {
            try { hash = MessageDigest.getInstance("SHA-256"); }
            catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
        }
        void add(SAMRecord record) {
            long offset = ((BAMFileSpan) record.getFileSource().getFilePointer()).getFirstOffset();
            for (int i = 0; i < 8; i++, offset >>>= 8) hash.update((byte) offset);
            count++;
        }
    }

    private static void checkRecords(SamReader reader, Set<String> ids, SAMSequenceDictionary dictionary,
                                     boolean requireReadGroups) throws IOException {
        var order = new SAMRecordCoordinateComparator();
        SAMRecord prev = null;
        var byContig = new HashMap<Integer, Offsets>();
        try (var it = reader.iterator()) {
            while (it.hasNext()) {
                SAMRecord record = it.next();
                if (!requireReadGroups) {
                    record.setValidationStringency(ValidationStringency.STRICT);
                    var errors = record.isValid(true);
                    if (errors != null && !errors.isEmpty())
                        throw new IOException("Invalid BAM record. Check " + errors.get(0).getType());
                }
                if (prev != null && order.fileOrderCompare(prev, record) > 0)
                    throw new IOException("Actual BAM coordinates decrease. Coordinate-sort the records and rebuild the index");
                prev = record;
                String group = record.getStringAttribute("RG");
                if (group != null && !ids.contains(group)) throw new IOException("Unknown BAM read group");
                if (record.getReadUnmappedFlag()) continue;
                if (requireReadGroups && group == null) throw new IOException("Mapped BAM record lacks an RG tag");
                int ref = record.getReferenceIndex(), start = record.getAlignmentStart(), end = record.getAlignmentEnd();
                if (ref < 0 || ref >= dictionary.size() || start < 1 || end < start
                        || end > dictionary.getSequence(ref).getSequenceLength())
                    throw new IOException("Mapped alignment outside the declared BAM contig");
                byContig.computeIfAbsent(ref, k -> new Offsets()).add(record);
            }
        }
        if (byContig.isEmpty()) throw new IOException("BAM has no mapped alignments. Check the input sample and reference");
        for (var seq : dictionary.getSequences()) {
            var expected = byContig.get(seq.getSequenceIndex());
            var observed = new Offsets();
            try (var it = reader.queryOverlapping(seq.getSequenceName(), 1, seq.getSequenceLength())) {
                while (it.hasNext()) {
                    var record = it.next();
                    if (!record.getReadUnmappedFlag()) observed.add(record);
                }
            }
            if (expected == null ? observed.count != 0 : expected.count != observed.count
                    || !Arrays.equals(expected.hash.digest(), observed.hash.digest()))
                throw new IOException("BAM index does not reproduce mapped records for " + seq.getSequenceName()
                        + ". Rebuild the index for this exact alignment");
        }
    }
}
