/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.api.Dataset;
import java.io.BufferedOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;

/** Uncompressed monochrome TIFF with a directory and one strip per Z plane. */
final class ImarisImageTiff {
    private static final int TAGS = 13;
    private static final int BLOCK = 262144;
    private ImarisImageTiff() {}

    record Layout(boolean big, int header, int directoryBytes, long firstPixel,
                  long planeBytes, long planeStride, long fileBytes) {
        static Layout forImage(int x, int y, int z, int bytes) {
            return forImage(x, y, z, bytes, 0);
        }

        static Layout forImage(int x, int y, int z, int bytes, int descriptionBytes) {
            int tags = TAGS + (descriptionBytes == 0 ? 0 : 1);
            long plane = Math.multiplyExact(Math.multiplyExact((long)x, y), bytes);
            long stride = aligned(plane, 2);
            int dir = 6 + 12 * tags;
            // Two resolution tags reference one shared eight-byte rational.
            long start = 16L + (long)z * dir + aligned(descriptionBytes, 2);
            long length = Math.addExact(start, Math.multiplyExact(stride, z));
            if (length <= 0xffff_ffffL)
                return new Layout(false, 8, dir, start, plane, stride, length);
            dir = (int)aligned(16 + 20 * tags, 8);
            start = 16L + (long)z * dir + aligned(descriptionBytes, 8);
            stride = aligned(plane, 8);
            return new Layout(true, 16, dir, start, plane, stride,
                    Math.addExact(start, Math.multiplyExact(stride, z)));
        }
    }

    static Layout write(Path path, Dataset data, int x, int y, int z, int bytes, boolean floating, boolean maximum)
            throws IOException {
        int outputZ = maximum ? 1 : z;
        Layout layout = Layout.forImage(x, y, outputZ, bytes);
        try (var out = new BufferedOutputStream(Files.newOutputStream(path), 1 << 17)) {
            directories(out, layout, x, y, outputZ, bytes * 8, floating);
            ByteBuffer buffer = little(BLOCK * bytes);
            ByteBuffer maxima = maximum ? little(BLOCK * bytes) : null;
            int rowsPerBlock = Math.max(1, BLOCK / x);
            for (int plane = 0; plane < outputZ; plane++) {
                for (int row = 0; row < y;) {
                    int rows = Math.min(y - row, rowsPerBlock);
                    for (int column = 0; column < x;) {
                        int columns = Math.min(BLOCK, x - column);
                        int size = rows * columns * bytes;
                        for (int sourceZ = plane; sourceZ < (maximum ? z : plane + 1); sourceZ++) {
                            Object part = data.getDataFlat(new long[]{sourceZ,row,column}, new int[]{1,rows,columns});
                            buffer.clear();
                            encode(part, bytes, buffer);
                            if (buffer.position() != size) throw new IOException("HDF5 returned the wrong number of pixel bytes");
                            if (maximum) {
                                buffer.flip();
                                if (sourceZ == 0) System.arraycopy(buffer.array(),0,maxima.array(),0,size);
                                else combine(maxima,buffer,bytes,floating);
                            }
                        }
                        out.write(maximum ? maxima.array() : buffer.array(), 0, size);
                        column += columns;
                    }
                    row += rows;
                }
                for (long pad = layout.planeBytes; pad < layout.planeStride; pad++) out.write(0);
            }
        }
        if (Files.size(path) != layout.fileBytes) throw new IOException("Incomplete TIFF output");
        return layout;
    }

    private static void combine(ByteBuffer maxima, ByteBuffer sample, int bytes, boolean floating) {
        if (floating) {
            for (int i = 0; i < sample.limit(); i += 4)
                maxima.putFloat(i, Math.max(maxima.getFloat(i), sample.getFloat(i)));
        } else if (bytes == 4) {
            for (int i = 0; i < sample.limit(); i += 4)
                if (Integer.compareUnsigned(sample.getInt(i), maxima.getInt(i)) > 0) maxima.putInt(i,sample.getInt(i));
        } else if (bytes == 2) {
            for (int i = 0; i < sample.limit(); i += 2)
                if (Short.compareUnsigned(sample.getShort(i), maxima.getShort(i)) > 0) maxima.putShort(i,sample.getShort(i));
        } else {
            for (int i = 0; i < sample.limit(); i++)
                if (Byte.compareUnsigned(sample.get(i), maxima.get(i)) > 0) maxima.put(i,sample.get(i));
        }
    }

    private static void encode(Object part, int bytes, ByteBuffer buffer) throws IOException {
        if (part instanceof byte[] values && bytes == 1) {
            buffer.put(values);
        } else if (part instanceof short[] values && bytes == 1) {
            for (short v : values) buffer.put((byte)v);
        } else if (part instanceof int[] values && bytes == 1) {
            for (int v : values) buffer.put((byte)v);
        } else if (part instanceof int[] values && bytes == 2) {
            for (int v : values) buffer.putShort((short)v);
        } else if (part instanceof short[] values && bytes == 2) {
            for (short v : values) buffer.putShort(v);
        } else if (part instanceof long[] values && bytes == 4) {
            for (long v : values) buffer.putInt((int)v);
        } else if (part instanceof int[] values && bytes == 4) {
            for (int v : values) buffer.putInt(v);
        } else if (part instanceof float[] values && bytes == 4) {
            for (float v : values) buffer.putInt(Float.floatToRawIntBits(v));
        } else throw new IOException("Unsupported HDF5 pixel representation " + part.getClass().getName());
    }

    private static long aligned(long value, int alignment) {
        return Math.addExact(value, (-value) & (alignment - 1L));
    }

    private static ByteBuffer little(int size) {
        return ByteBuffer.allocate(size).order(ByteOrder.LITTLE_ENDIAN);
    }

    static void directories(OutputStream out, Layout l, int x, int y, int z, int bits,
                                    boolean floating) throws IOException {
        directories(out, l, x, y, z, bits, floating, new byte[0]);
    }

    static void directories(OutputStream out, Layout l, int x, int y, int z, int bits,
                            boolean floating, byte[] description) throws IOException {
        long descriptionOffset = l.header + (long)z * l.directoryBytes;
        ByteBuffer header = little(l.header);
        header.putShort((short)0x4949).putShort((short)(l.big ? 43 : 42));
        if (l.big) header.putShort((short)8).putShort((short)0).putLong(l.header);
        else header.putInt(l.header);
        out.write(header.array());
        ByteBuffer dir = little(l.directoryBytes);
        for (int p = 0; p < z; p++) {
            dir.clear();
            boolean describe = p == 0 && description.length > 0;
            int tagCount = TAGS + (describe ? 1 : 0);
            if (l.big) dir.putLong(tagCount); else dir.putShort((short)tagCount);
            entry(dir,l.big,256,4,x);
            entry(dir,l.big,257,4,y);
            entry(dir,l.big,258,3,bits);
            entry(dir,l.big,259,3,1); // uncompressed
            entry(dir,l.big,262,3,1); // black is zero
            if (describe) {
                dir.putShort((short)270).putShort((short)2); // ImageDescription, ASCII including NUL
                if (l.big) dir.putLong(description.length).putLong(descriptionOffset);
                else dir.putInt(description.length).putInt((int)descriptionOffset);
            }
            entry(dir,l.big,273,l.big ? 16 : 4,l.firstPixel + l.planeStride * p);
            entry(dir,l.big,277,3,1);
            entry(dir,l.big,278,4,y);
            entry(dir,l.big,279,l.big ? 16 : 4,l.planeBytes);
            long resolution = l.big ? 0x0000000100000001L : l.firstPixel - 8;
            entry(dir,l.big,282,5,resolution);
            entry(dir,l.big,283,5,resolution);
            entry(dir,l.big,296,3,1); // unitless; calibrated extents are in the sidecar
            entry(dir,l.big,339,3,floating ? 3 : 1);
            long next = p == z - 1 ? 0 : l.header + (p + 1L) * l.directoryBytes;
            if (l.big) dir.putLong(next); else dir.putInt((int)next);
            out.write(dir.array());
        }
        out.write(description);
        for (long i = description.length; i < aligned(description.length, l.big ? 8 : 2); i++) out.write(0);
        if (!l.big) out.write(little(8).putInt(1).putInt(1).array());
    }

    private static void entry(ByteBuffer buf, boolean big, int tag, int type, long value) {
        buf.putShort((short)tag).putShort((short)type);
        if (big) buf.putLong(1).putLong(value); else buf.putInt(1).putInt((int)value);
    }
}
