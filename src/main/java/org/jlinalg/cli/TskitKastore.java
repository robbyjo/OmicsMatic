/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.EOFException;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;

/** Selective reader of the little-endian, aligned arrays in a kastore v1 file. */
final class TskitKastore implements AutoCloseable {
    private static final byte[] MAGIC = {(byte) 0x89, 'K', 'A', 'S', 13, 10, 26, 10};
    private static final int[] WIDTH = {1, 1, 2, 2, 4, 4, 8, 8, 4, 8};
    private static final int BLOCK = 65536;
    private final FileChannel channel;
    private final Map<String, Column> columns = new HashMap<>();
    private final ByteBuffer scratch = ByteBuffer.allocate(BLOCK).order(ByteOrder.LITTLE_ENDIAN);

    private static final class Column {
        final int type;
        final long start;
        final long length;

        Column(int type, long start, long length) {
            this.type = type;
            this.start = start;
            this.length = length;
        }
    }

    TskitKastore(Path path) throws IOException {
        channel = FileChannel.open(path, StandardOpenOption.READ);
        try {
            readDirectory();
        } catch (IOException | RuntimeException e) {
            channel.close();
            throw e;
        }
    }

    private void read(long position, ByteBuffer buffer) throws IOException {
        while (buffer.hasRemaining()) {
            int n = channel.read(buffer, position);
            if (n < 0) throw new EOFException("Truncated kastore file");
            position += n;
        }
        buffer.flip();
    }

    private void readDirectory() throws IOException {
        ByteBuffer d = ByteBuffer.allocate(64).order(ByteOrder.LITTLE_ENDIAN);
        if (channel.size() < 64) throw new IOException("Expected a binary .trees file with a complete kastore header");
        read(0, d);
        byte[] magic = new byte[8];
        d.get(magic);
        if (!Arrays.equals(magic, MAGIC)) {
            throw new IOException("Expected an uncompressed kastore .trees file. Decompress .tsz with tszip; "
                    + "convert legacy HDF5 with tskit upgrade from a pre-0.6.2 tskit installation.");
        }
        if (d.getShort(8) != 1) throw new IOException("Unsupported kastore major version");
        long count = Integer.toUnsignedLong(d.getInt(12));
        long size = d.getLong(16);
        long nextKey = 64 + 64 * count;
        if (size != channel.size() || nextKey > size) throw new IOException("Invalid kastore file or descriptor length");
        long firstArray = size;
        long previousEnd = -1;
        for (long i = 0; i < count; i++) {
            d.clear();
            read(64 + 64 * i, d);
            int type = Byte.toUnsignedInt(d.get(0));
            long key = d.getLong(8), keySize = d.getLong(16);
            long start = d.getLong(24), elements = d.getLong(32);
            if (type >= WIDTH.length || key != nextKey || keySize <= 0 || keySize > size - key
                    || keySize > Integer.MAX_VALUE - 8 || start < 0 || start > size || (start & 7) != 0
                    || elements < 0 || elements > (size - start) / WIDTH[type]) {
                throw new IOException("Invalid kastore descriptor " + i);
            }
            if (i == 0) firstArray = start;
            if (previousEnd >= 0 && start - previousEnd != ((-previousEnd) & 7)) {
                throw new IOException("Invalid kastore array layout at descriptor " + i);
            }
            nextKey += keySize;
            previousEnd = start + elements * WIDTH[type];
            if (nextKey > firstArray) throw new IOException("Overlapping kastore keys and data");
            ByteBuffer name = ByteBuffer.allocate((int) keySize);
            read(key, name);
            String nameString = new String(name.array(), StandardCharsets.UTF_8);
            if (columns.put(nameString, new Column(type, start, elements)) != null) {
                throw new IOException("Duplicate kastore key: " + nameString);
            }
        }
        if (firstArray - nextKey != ((-nextKey) & 7) || (previousEnd >= 0 && previousEnd != size)) {
            throw new IOException("Invalid kastore payload bounds");
        }
    }

    boolean has(String key) {
        return columns.containsKey(key);
    }

    private Column column(String key, int... types) throws IOException {
        Column c = columns.get(key);
        if (c == null) throw new IOException("Missing .trees column: " + key);
        if (c.length > Integer.MAX_VALUE - 8) throw new IOException(".trees column exceeds supported array size: " + key);
        for (int type : types) if (type == c.type) return c;
        throw new IOException("Unexpected .trees numeric type for " + key);
    }

    byte[] bytes(String key) throws IOException {
        Column c = column(key, 0, 1);
        byte[] out = new byte[(int) c.length];
        read(c.start, ByteBuffer.wrap(out));
        return out;
    }

    int[] ints(String key, int type) throws IOException {
        Column c = column(key, type);
        int[] out = new int[(int) c.length];
        for (int i = 0; i < out.length;) {
            int n = Math.min(out.length - i, BLOCK / 4);
            block(c.start + 4L * i, 4 * n).asIntBuffer().get(out, i, n);
            i += n;
        }
        return out;
    }

    double[] doubles(String key) throws IOException {
        Column c = column(key, 9);
        double[] out = new double[(int) c.length];
        for (int i = 0; i < out.length;) {
            int n = Math.min(out.length - i, BLOCK / 8);
            block(c.start + 8L * i, 8 * n).asDoubleBuffer().get(out, i, n);
            i += n;
        }
        return out;
    }

    int[] offsets(String key, int rows, int byteLength) throws IOException {
        Column c = column(key, 5, 7);
        if (c.length != rows + 1L) throw new IOException("Wrong number of offsets for " + key);
        int[] result;
        if (c.type == 5) {
            result = ints(key, 5);
        } else {
            result = new int[(int) c.length];
            for (int i = 0; i < result.length;) {
                int n = Math.min(result.length - i, BLOCK / 8);
                ByteBuffer b = block(c.start + 8L * i, 8 * n);
                for (int j = 0; j < n; j++) {
                    long offset = b.getLong();
                    if (offset < 0 || offset > byteLength) throw new IOException("Invalid offset for " + key);
                    result[i++] = (int) offset;
                }
            }
        }
        if (result[0] != 0 || result[rows] != byteLength) throw new IOException("Invalid offset endpoints for " + key);
        for (int i = 1; i <= rows; i++) {
            if (result[i] < result[i - 1]) throw new IOException("Decreasing offset for " + key);
        }
        return result;
    }

    private ByteBuffer block(long position, int bytes) throws IOException {
        scratch.clear();
        scratch.limit(bytes);
        read(position, scratch);
        return scratch;
    }

    @Override public void close() throws IOException {
        channel.close();
    }
}
