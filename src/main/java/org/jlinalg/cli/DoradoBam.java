/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BAMFileSpan;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

/** Validate aligned Dorado 0.7.2 SUP / 6mA output and count each primary sequence once. */
final class DoradoBam {
    record Stats(long records, long primary, long mappedPrimary, long primaryBases,
                 long adenines, long calls, long mlSum) {}

    private final Set<String> groups = new HashSet<>();
    private final long[] tagRecord = new long[1 << 16];
    private long records, primary, mappedPrimary, primaryBases, adenines, calls, mlSum;

    private DoradoBam() {}

    static Stats inspect(Path bam) throws IOException {
        return inspect(bam, null);
    }

    /** When supplied, reference entries are in FASTA order. */
    static Stats inspect(Path bam, Map<String, Integer> reference) throws IOException {
        try {
            if (BlockCompressedInputStream.checkTermination(bam)
                    != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
                throw new IOException("Missing BAM EOF marker. Restore the complete Dorado output.");
            var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                    .setUseAsyncIo(false).enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
            try (SamReader reader = factory.open(bam.toFile())) {
                if (reader.type() != SamReader.Type.BAM_TYPE)
                    throw new IOException("Expected a BGZF-compressed Dorado BAM.");
                verifyHeaderBlocks(bam, reader);
                var audit = new DoradoBam();
                audit.header(reader.getFileHeader(), reference);
                for (var read : reader) audit.record(read);
                if (audit.records > 0 && audit.primary == 0)
                    throw new IOException("Missing primary alignments. Check the complete Dorado output.");
                return new Stats(audit.records, audit.primary, audit.mappedPrimary, audit.primaryBases,
                        audit.adenines, audit.calls, audit.mlSum);
            }
        } catch (RuntimeException malformed) {
            // HTSJDK diagnostics may contain read names, sample identifiers or sequences.
            throw new IOException("Cannot decode Dorado BAM. Check BGZF integrity, header, records and tags.");
        }
    }

    // SamReaderFactory enables CRC checking after it has parsed the initial header blocks.
    private static void verifyHeaderBlocks(Path bam, SamReader reader) throws IOException {
        long end = ((BAMFileSpan) reader.indexing().getFilePointerSpanningReads()).getFirstOffset();
        try (var input = new BlockCompressedInputStream(bam)) {
            input.setCheckCrcs(true);
            byte[] buffer = new byte[65536];
            do {
                if (input.read(buffer) < 1) throw new IOException("Truncated Dorado BAM header.");
            } while (input.getFilePointer() < end);
        }
    }

    private void header(SAMFileHeader header, Map<String, Integer> reference) throws IOException {
        var dictionary = header.getSequenceDictionary();
        if (dictionary.size() == 0) throw new IOException("Missing @SQ dictionary. Supply a reference FASTA.");
        var expected = reference == null ? null : reference.entrySet().iterator();
        for (var seq : dictionary.getSequences()) {
            if (seq.getSequenceLength() < 1) throw new IOException("Invalid @SQ length.");
            if (expected != null) {
                if (!expected.hasNext()) throw wrongReference();
                var entry = expected.next();
                if (!seq.getSequenceName().equals(entry.getKey()) || seq.getSequenceLength() != entry.getValue())
                    throw wrongReference();
            }
        }
        if (expected != null && expected.hasNext()) throw wrongReference();

        boolean found = false;
        for (var pg : header.getProgramRecords()) {
            String name = pg.getProgramName();
            if (!"dorado".equalsIgnoreCase(name == null ? pg.getProgramGroupId() : name)) continue;
            String version = pg.getProgramVersion();
            if (version == null || !version.matches("0\\.7\\.2(?:\\+[A-Za-z0-9._-]+)?"))
                throw new IOException("Expected Dorado 0.7.2 in the BAM program header.");
            found = true;
        }
        if (!found) throw new IOException("Missing Dorado @PG program and version.");

        for (var group : header.getReadGroups()) {
            if (group.getId().isBlank() || !groups.add(group.getId()))
                throw new IOException("Expected unique, nonempty @RG IDs.");
            if (!"ONT".equals(group.getPlatform()))
                throw new IOException("Expected ONT read groups.");
            String ds = group.getDescription();
            if (ds == null) throw new IOException("Missing Dorado model description in @RG.");
            boolean base = false, mod = false;
            for (String part : ds.split("\\s+")) {
                if (part.startsWith("basecall_model=")) {
                    if (base || !part.equals("basecall_model=" + DoradoModels.BASE))
                        throw new IOException("Unexpected Dorado basecall_model in @RG.");
                    base = true;
                } else if (part.startsWith("modbase_models=")) {
                    if (mod || !part.equals("modbase_models=" + DoradoModels.MOD))
                        throw new IOException("Unexpected Dorado modbase_models in @RG.");
                    mod = true;
                }
            }
            if (!base || !mod) throw new IOException("Expected both basecall_model and modbase_models in @RG.");
        }
        if (groups.isEmpty()) throw new IOException("Missing Dorado @RG header.");
    }

    private static IOException wrongReference() {
        return new IOException("BAM @SQ dictionary differs from FASTA. Check contig names, order and lengths.");
    }

    private IOException invalid(String problem) {
        return new IOException("Dorado BAM record " + records + ". " + problem);
    }

    // Validate tag boundaries before HTSJDK decodes them. Its attribute map can mask duplicate keys.
    private void checkTags(SAMRecord read) throws IOException {
        byte[] bytes = read.getVariableBinaryRepresentation();
        int size = read.getAttributesBinarySize();
        if (bytes == null || size < 0 || size > bytes.length)
            throw invalid("Cannot verify the BAM auxiliary fields.");
        var buf = ByteBuffer.wrap(bytes, bytes.length - size, size).order(ByteOrder.LITTLE_ENDIAN);
        while (buf.hasRemaining()) {
            int key = Short.toUnsignedInt(buf.getShort());
            if (tagRecord[key] == records) throw invalid("Duplicate BAM tag.");
            tagRecord[key] = records;
            int type = buf.get();
            if (type == 'Z' || type == 'H') {
                while (buf.get() != 0) { /* NUL-terminated field */ }
            } else {
                int count = 1;
                if (type == 'B') {
                    type = buf.get();
                    count = buf.getInt();
                    if (count < 0 || type == 'A') throw invalid("Invalid BAM auxiliary array.");
                }
                int width = switch (type) {
                    case 'A', 'c', 'C' -> 1;
                    case 's', 'S' -> 2;
                    case 'i', 'I', 'f' -> 4;
                    case 'd' -> 8;
                    default -> throw invalid("Invalid BAM auxiliary field type.");
                };
                if (count > buf.remaining() / width) throw invalid("Truncated BAM auxiliary field.");
                buf.position(buf.position() + count * width);
            }
        }
    }

    private void record(SAMRecord read) throws IOException {
        records++;
        checkTags(read);
        if (read.isSecondaryOrSupplementary()) return;
        primary++;
        if (!(read.getAttribute("RG") instanceof String rg) || !groups.contains(rg))
            throw invalid("Expected an RG:Z tag matching the header.");
        byte[] bases = read.getReadBases();
        if (bases.length == 0) throw invalid("Missing primary sequence.");
        primaryBases += bases.length;
        if (!read.getReadUnmappedFlag()) {
            var contig = read.getHeader().getSequence(read.getReferenceIndex());
            if (contig == null || read.getAlignmentStart() <= 0 || read.getCigar().getReferenceLength() <= 0
                    || read.getCigar().getReadLength() != bases.length
                    || (long) read.getAlignmentStart() + read.getCigar().getReferenceLength() - 1 > contig.getSequenceLength())
                throw invalid("Check primary alignment coordinates, reference dictionary and CIGAR.");
            mappedPrimary++;
        }
        if (read.hasAttribute("MN")) {
            Object mn = read.getAttribute("MN");
            if (!(mn instanceof Integer || mn instanceof Short || mn instanceof Byte || mn instanceof Long)
                    || ((Number) mn).longValue() != bases.length)
                throw invalid("MN must match the primary sequence length.");
        }
        if (read.hasAttribute("Mm") || read.hasAttribute("Ml"))
            throw invalid("Expected Dorado MM and ML tags without legacy aliases.");
        if (!(read.getAttribute("MM") instanceof String mm))
            throw invalid("Missing MM:Z modification annotation.");
        if (!(read.getAttribute("ML") instanceof byte[] ml) || !read.isUnsignedArrayAttribute("ML"))
            throw invalid("Expected ML:B:C unsigned probabilities.");

        // MM deltas refer to the original molecule. On reverse alignments the stored
        // sequence is reverse-complemented. Only the count of eligible sites is needed.
        int canonical = read.getReadNegativeStrandFlag() ? 'T' : 'A';
        int available = 0;
        for (byte base : bases) if (base == canonical) available++;
        adenines += available;
        int n = events(mm, available);
        if (n != ml.length) throw invalid("MM and ML event counts disagree.");
        calls += n;
        for (byte value : ml) mlSum += Byte.toUnsignedInt(value);
    }

    private int events(String mm, int available) throws IOException {
        if (!mm.startsWith("A+a") || !mm.endsWith(";"))
            throw invalid("Expected one complete A+a MM group.");
        int i = 3, end = mm.length() - 1, n = 0;
        if (mm.charAt(i) == '?' || mm.charAt(i) == '.') i++;
        while (i < end) {
            if (mm.charAt(i++) != ',' || i == end) throw invalid("Malformed MM group.");
            int start = i;
            long delta = 0;
            while (i < end && mm.charAt(i) != ',') {
                int digit = mm.charAt(i++) - '0';
                if (digit < 0 || digit > 9) throw invalid("Expected nonnegative MM deltas.");
                delta = 10 * delta + digit;
                if (delta >= available) throw invalid("MM offset exceeds available adenines.");
            }
            if (i == start) throw invalid("Empty MM delta.");
            available -= (int) delta + 1;
            n++;
        }
        return n;
    }
}
