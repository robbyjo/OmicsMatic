/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BAMRecord;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;

/** Walk the original BAM fields without coalescing repeated tags or changing integer/array subtypes. */
final class Biobambam2ClipTags {
    final byte[] bytes;
    final int start;
    int listLength;
    int overlapLength;
    boolean listSeen;
    boolean overlapSeen;
    boolean savedClip;
    boolean alignmentTags;
    boolean longCigar;
    boolean repeatedLength;

    private Biobambam2ClipTags(byte[] bytes, int start) {
        this.bytes = bytes;
        this.start = start;
    }

    static Biobambam2ClipTags read(BAMRecord record) throws IOException {
        byte[] bytes = record.getVariableBinaryRepresentation();
        int size = record.getAttributesBinarySize();
        if (bytes == null || size < 0 || size > bytes.length)
            throw new IOException("Expected original binary BAM fields for " + record.getReadName());
        var tags = new Biobambam2ClipTags(bytes, bytes.length - size);
        var data = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
        for (int i = tags.start; i < bytes.length; ) {
            if (bytes.length - i < 3) throw new IOException("Truncated BAM tag header");
            int a = bytes[i], b = bytes[i+1], type = bytes[i+2];
            int pos = i + 3;
            int end = endOf(data, pos, type);
            if (a == 'a' && (b == 's' || b == '3')) {
                boolean seen = b == 's' ? tags.listSeen : tags.overlapSeen;
                if (seen) {
                    tags.repeatedLength = true;
                } else {
                    int length = clipLength(data, pos, type, record);
                    if (b == 's') {
                        tags.listLength = length;
                        tags.listSeen = true;
                    } else {
                        tags.overlapLength = length;
                        tags.overlapSeen = true;
                    }
                }
            }
            tags.savedClip |= a == 'q' && (b == 's' || b == 'q');
            tags.alignmentTags |= a == 'M' && (b == 'D' || b == 'C') || a == 'N' && b == 'M'
                    || a == 'A' && b == 'S' || a == 'S' && b == 'A';
            tags.longCigar |= a == 'C' && b == 'G' && type == 'B';
            i = end;
        }
        return tags;
    }

    private static int endOf(ByteBuffer data, int pos, int type) throws IOException {
        int remaining = data.limit() - pos;
        if (type == 'Z' || type == 'H') {
            for (int end = pos; end < data.limit(); end++)
                if (data.get(end) == 0) return end + 1;
            throw new IOException("Unterminated BAM string tag");
        }
        long size;
        if (type == 'B') {
            if (remaining < 5) throw new IOException("Truncated BAM array header");
            int width = width(data.get(pos));
            int count = data.getInt(pos + 1);
            if (count < 0 || width == 0) throw new IOException("Invalid BAM array length or subtype");
            size = 5L + (long) width * count;
        } else {
            size = width(type);
            if (size == 0) throw new IOException("Unknown BAM auxiliary field type " + (char) type);
        }
        if (size > remaining) throw new IOException("Truncated BAM auxiliary field");
        return pos + (int) size;
    }

    private static int width(int type) {
        return switch (type) {
            case 'A', 'c', 'C' -> 1;
            case 's', 'S' -> 2;
            case 'i', 'I', 'f' -> 4;
            case 'd' -> 8;
            default -> 0;
        };
    }

    private static int clipLength(ByteBuffer data, int pos, int type, BAMRecord record) throws IOException {
        double value = switch (type) {
            case 'c' -> data.get(pos);
            case 'C', 'A' -> Byte.toUnsignedInt(data.get(pos));
            case 's' -> data.getShort(pos);
            case 'S' -> Short.toUnsignedInt(data.getShort(pos));
            case 'i' -> data.getInt(pos);
            case 'I' -> Integer.toUnsignedLong(data.getInt(pos));
            case 'f' -> data.getFloat(pos);
            default -> throw new IOException("Expected numeric as/a3 from bamadapterfind on " + record.getReadName());
        };
        double truncated = value < 0 ? Math.ceil(value) : Math.floor(value);
        if (!Double.isFinite(truncated) || truncated < 0 || truncated > record.getReadLength())
            throw new IOException("Invalid as/a3 clip length " + value + " for " + record.getReadName()
                    + " with " + record.getReadLength() + " bases. Restore the original find-tagged BAM");
        return (int) truncated;
    }
}
