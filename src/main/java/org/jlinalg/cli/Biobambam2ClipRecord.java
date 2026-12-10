/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BAMRecord;
import htsjdk.samtools.BAMRecordCodec;
import htsjdk.samtools.DefaultSAMRecordFactory;
import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;

/** Apply an existing 3' clipping call while preserving the original BAM auxiliary fields. */
final class Biobambam2ClipRecord {
    private static final String BIN_KEY = "org.jlinalg.biobambam2.originalBin";

    // HTSJDK normally derives a fresh bin from the edited interval. The historical tool retains the field.
    static final DefaultSAMRecordFactory RECORD_FACTORY = new DefaultSAMRecordFactory() {
        @Override public BAMRecord createBAMRecord(SAMFileHeader header, int reference, int start, short nameLength,
                short mapq, int bin, int cigarCount, int flags, int readLength, int mateReference,
                int mateStart, int insertSize, byte[] variableBlock) {
            BAMRecord read = super.createBAMRecord(header, reference, start, nameLength, mapq, bin,
                    cigarCount, flags, readLength, mateReference, mateStart, insertSize, variableBlock);
            read.setTransientAttribute(BIN_KEY, bin);
            return read;
        }
    };

    private static final class Encoded extends ByteArrayOutputStream {
        void restoreBin(BAMRecord original) {
            int bin = (int) original.getTransientAttribute(BIN_KEY);
            buf[14] = (byte) bin;
            buf[15] = (byte) (bin >>> 8);
        }

        void writePayload(OutputStream destination) throws IOException {
            destination.write(buf, 4, count - 4);
        }
    }

    private final OutputStream out;
    private final BAMRecordCodec codec;
    private final Encoded encoded = new Encoded();
    long records, listMarks, overlapMarks, dualMarks, clipped, removedBases, reverseClipped;
    long unchangedShort, priorSavedTags, repeatedLengths, missingQuality, mappedClipped, staleAux;

    Biobambam2ClipRecord(SAMFileHeader header, OutputStream out) {
        this.out = out;
        this.codec = new BAMRecordCodec(header);
    }

    void write(BAMRecord original) throws IOException {
        var tags = Biobambam2ClipTags.read(original);
        records++;
        if (tags.listSeen) listMarks++;
        if (tags.overlapSeen) overlapMarks++;
        if (tags.listSeen && tags.overlapSeen) dualMarks++;
        if (tags.repeatedLength) repeatedLengths++;
        int clip = Math.max(tags.listLength, tags.overlapLength);
        int length = original.getReadLength();
        int kept = length - clip;
        if (clip == 0 || kept < 2) {
            if (clip > 0) unchangedShort++;
            encoded.reset();
            codec.setOutputStream(encoded);
            codec.encode(original);
            encoded.restoreBin(original);
            encoded.writeTo(out);
            return;
        }
        if (tags.longCigar)
            throw new IOException("Cannot clip the CG long-CIGAR extension on " + original.getReadName()
                    + ". Run the original clipping program and inspect its CIGAR");
        var output = new SAMRecord(original.getHeader());
        output.setReadName(original.getReadName());
        output.setFlags(original.getFlags());
        output.setReferenceIndex(original.getReferenceIndex());
        output.setAlignmentStart(original.getAlignmentStart());
        output.setMappingQuality(original.getMappingQuality());
        output.setMateReferenceIndex(original.getMateReferenceIndex());
        output.setMateAlignmentStart(original.getMateAlignmentStart());
        output.setInferredInsertSize(original.getInferredInsertSize());
        boolean reverse = original.getReadNegativeStrandFlag();
        Cigar cigar = original.getCigar();
        if (original.getReadUnmappedFlag()) {
            output.setCigar(cigar);
        } else {
            if (cigar.isEmpty() || cigar.getReadLength() != length)
                throw new IOException("Mapped input has absent or length-inconsistent CIGAR on " + original.getReadName());
            var edit = clipCigar(cigar, reverse, clip);
            output.setCigar(edit.cigar());
            output.setAlignmentStart(Math.addExact(original.getAlignmentStart(), edit.advance()));
            mappedClipped++;
            if (tags.alignmentTags) staleAux++;
        }
        int retainedStart = reverse ? clip : 0;
        int removedStart = reverse ? 0 : kept;
        byte[] bases = original.getReadBases();
        output.setReadBases(Arrays.copyOfRange(bases, retainedStart, retainedStart + kept));
        byte[] qualities = original.getBaseQualities();
        byte[] removedQual = new byte[clip];
        if (qualities.length == 0) {
            missingQuality++;
            output.setBaseQualities(SAMRecord.NULL_QUALS);
            // libmaus2 decodes BAM's 0xff missing sentinel into ASCII space.
            Arrays.fill(removedQual, (byte) ' ');
        } else {
            if (qualities.length != length) throw new IOException("Quality length mismatch on " + original.getReadName());
            output.setBaseQualities(Arrays.copyOfRange(qualities, retainedStart, retainedStart + kept));
            for (int i = 0; i < clip; i++) {
                int q = Byte.toUnsignedInt(qualities[removedStart + i]);
                if (q > 93) throw new IOException("Clipped quality outside printable Phred+33 range on " + original.getReadName());
                removedQual[i] = (byte) (q + 33);
            }
        }
        encoded.reset();
        codec.setOutputStream(encoded);
        codec.encode(output);
        encoded.restoreBin(original);
        int auxLength = tags.bytes.length - tags.start;
        int blockLength = Math.toIntExact((long) encoded.size() - 4 + auxLength + 8 + 2L * clip);
        for (int shift = 0; shift < 32; shift += 8) out.write(blockLength >>> shift);
        encoded.writePayload(out);
        out.write(tags.bytes, tags.start, auxLength);
        // The original appends fields, even if earlier qs/qq records are present.
        stringTag('s', bases, removedStart, clip);
        stringTag('q', removedQual, 0, clip);
        if (tags.savedClip) priorSavedTags++;
        if (reverse) reverseClipped++;
        clipped++;
        removedBases += clip;
    }

    private void stringTag(int second, byte[] bytes, int start, int length) throws IOException {
        out.write('q');
        out.write(second);
        out.write('Z');
        out.write(bytes, start, length);
        out.write(0);
    }

    record CigarEdit(Cigar cigar, int advance) {}

    static CigarEdit clipCigar(Cigar cigar, boolean reverse, int toRemove) throws IOException {
        var ops = new ArrayList<>(cigar.getCigarElements());
        if (reverse) Collections.reverse(ops);
        int remaining = toRemove, hard = toRemove, refRemoved = 0;
        while (!ops.isEmpty()) {
            var last = ops.remove(ops.size() - 1);
            var op = last.getOperator();
            int length = last.getLength();
            if (op.consumesReadBases()) {
                int cut = Math.min(remaining, length);
                if (op.consumesReferenceBases()) refRemoved = Math.addExact(refRemoved, cut);
                remaining -= cut;
                if (length > cut) ops.add(new CigarElement(length - cut, op));
                if (remaining == 0) break;
            } else if (op.consumesReferenceBases()) {
                refRemoved = Math.addExact(refRemoved, length);
            } else {
                // The 2.0.79 algorithm counts terminal padding and prior hard clips in the new H.
                hard = Math.addExact(hard, length);
            }
        }
        if (remaining != 0 || ops.isEmpty()) throw new IOException("CIGAR does not contain enough query bases");
        if (hard > 0x0fffffff) throw new IOException("Hard clip exceeds BAM's 28-bit CIGAR operation limit");
        ops.add(new CigarElement(hard, CigarOperator.H));
        if (reverse) Collections.reverse(ops);
        return new CigarEdit(new Cigar(ops), reverse ? refRemoved : 0);
    }
}
