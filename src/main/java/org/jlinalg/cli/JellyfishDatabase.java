/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedOutputStream;
import java.io.EOFException;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Jellyfish 2 binary/sorted, canonical, little-endian files. See the v2.2.10
 * generic_file_header, file_header, rectangular_binary_matrix and binary_dumper
 * headers. The logical hash size can be vastly larger than the actual file.
 * Opening checks the header and record boundaries. Call verify for a full scan.
 */
final class JellyfishDatabase implements AutoCloseable {
    private static final int PREFIX = 9;
    private static final int MAX_HEADER = 4 * 1024 * 1024;
    private static final int CACHE_BITS = 9;
    private static final int PAGE_BYTES = 4096;

    private final FileChannel file;
    private final int k, keyBytes, counterBytes, stride, pageRecords;
    private final long offset, records, keyLimit, mask;
    private final long[][] matrix;
    // At most 2 MiB of record data. Blocks begin at record boundaries.
    private final ByteBuffer[] pages = new ByteBuffer[1 << CACHE_BITS];
    private final long[] tags = new long[pages.length];

    static JellyfishDatabase open(Path input) throws IOException {
        FileChannel channel = FileChannel.open(input, StandardOpenOption.READ);
        try {
            return new JellyfishDatabase(channel);
        } catch (IOException | RuntimeException e) {
            try { channel.close(); } catch (IOException failure) { e.addSuppressed(failure); }
            throw e;
        }
    }

    private JellyfishDatabase(FileChannel channel) throws IOException {
        file = channel;
        ByteBuffer prefix = ByteBuffer.allocate(PREFIX);
        readAll(prefix, 0);
        int length = 0;
        for (byte b : prefix.array()) {
            require(b >= '0' && b <= '9', "expected nine decimal header length digits");
            length = length * 10 + b - '0';
        }
        offset = PREFIX + length;
        long size = channel.size();
        require(length >= 2 && length <= MAX_HEADER && offset <= size, "invalid or truncated header length");
        ByteBuffer bytes = ByteBuffer.allocate(length);
        readAll(bytes, PREFIX);
        int end = length;
        while (end > 0 && bytes.get(end - 1) == 0) end--;
        require(end >= 2 && bytes.get(0) == '{' && length - end < 8, "invalid JSON header or padding");
        bytes.flip().limit(end);
        String json = StandardCharsets.UTF_8.newDecoder().decode(bytes).toString();
        Map<?, ?> header = object(SimpleJson.parse(json), "header");
        if (header.containsKey("alignment")) {
            long alignment = integer(header.get("alignment"), "alignment");
            require(alignment == 0 ? end == length : alignment == 8 && offset % 8 == 0,
                    "unsupported header alignment or incorrect padding");
        }
        require("binary/sorted".equals(header.get("format")), "expected binary/sorted format");
        require(Boolean.TRUE.equals(header.get("canonical")), "expected a canonical database");
        long bits = integer(header.get("key_len"), "key_len");
        long width = integer(header.get("counter_len"), "counter_len");
        require(bits >= 2 && bits <= 62 && bits % 2 == 0, "expected 1 to 31 bases per key");
        require(width >= 1 && width <= 4, "expected counters of 1 to 4 bytes");
        k = (int) bits / 2;
        keyBytes = (int) ((bits + 7) / 8);
        counterBytes = (int) width;
        stride = keyBytes + counterBytes;
        pageRecords = PAGE_BYTES / stride;
        keyLimit = 1L << bits;
        require((size - offset) % stride == 0, "truncated record");
        records = (size - offset) / stride;
        require(records <= keyLimit, "more records than possible keys");
        long slots = integer(header.get("size"), "size");
        require(slots >= 2 && slots <= keyLimit && Long.bitCount(slots) == 1, "invalid hash size");
        mask = slots - 1;
        Map<?, ?> hash = object(header.get("matrix1"), "matrix1");
        require(integer(hash.get("c"), "matrix1.c") == bits &&
                integer(hash.get("r"), "matrix1.r") == Long.numberOfTrailingZeros(slots),
                "hash matrix dimensions do not match key_len and size");
        require(hash.get("identity") instanceof Boolean, "expected a boolean matrix1.identity");
        matrix = Boolean.TRUE.equals(hash.get("identity")) ? null : tables(hash, (int) bits);
    }

    private static void require(boolean ok, String reason) throws IOException {
        if (!ok) throw new IOException("Jellyfish .jf: " + reason);
    }

    private static long integer(Object value, String field) throws IOException {
        require(value instanceof Long, "expected integer " + field);
        return (Long) value;
    }

    private static Map<?, ?> object(Object value, String field) throws IOException {
        require(value instanceof Map<?, ?>, "expected object " + field);
        return (Map<?, ?>) value;
    }

    // Jellyfish stores the column of the most significant key bit first.
    // Fold eight bits at a time for repeated lookups in non-identity databases.
    private long[][] tables(Map<?, ?> hash, int bits) throws IOException {
        Object raw = hash.get("columns");
        require(raw instanceof List<?> list && list.size() == bits, "invalid matrix1.columns");
        List<?> columns = (List<?>) raw;
        long[][] values = new long[keyBytes][256];
        for (int i = 0; i < bits; i++) {
            long column = integer(columns.get(bits - 1 - i), "matrix1 column");
            require(column >= 0 && column <= mask, "hash column outside row range");
            long[] table = values[i / 8];
            int bit = 1 << (i % 8);
            for (int x = 0; x < bit; x++) table[bit + x] = table[x] ^ column;
        }
        return values;
    }

    private long position(long key) {
        if (matrix == null) return key & mask;
        long hash = 0;
        for (long[] table : matrix) {
            hash ^= table[(int) (key & 255)];
            key >>>= 8;
        }
        return hash & mask;
    }

    int k() { return k; }
    int counterBytes() { return counterBytes; }
    long records() { return records; }

    private void readAll(ByteBuffer dst, long start) throws IOException {
        while (dst.hasRemaining()) {
            if (file.read(dst, start + dst.position()) <= 0) throw new EOFException("Truncated Jellyfish database");
        }
    }

    private static long unsigned(byte[] bytes, int start, int length) {
        long n = 0;
        for (int i = start + length - 1; i >= start; i--) n = (n << 8) | (bytes[i] & 255L);
        return n;
    }

    private static void checkKey(long key, int k, long limit) throws IOException {
        if (key < 0 || key >= limit) throw new IOException("Jellyfish key out of range or nonzero padding bits");
        if (key > JellyfishWords.reverseComplement(key, k)) throw new IOException("Noncanonical Jellyfish key");
    }

    private byte[] page(long number) throws IOException {
        // Mix high and low page numbers so a binary search can retain its upper levels.
        int slot = (int) ((number * 0x9e3779b97f4a7c15L) >>> (64 - CACHE_BITS));
        ByteBuffer block = pages[slot];
        if (tags[slot] != number + 1) {
            if (block == null) pages[slot] = block = ByteBuffer.allocate(pageRecords * stride);
            long first = number * pageRecords;
            block.clear().limit((int) Math.min(pageRecords, records - first) * stride);
            tags[slot] = 0;
            readAll(block, offset + first * stride);
            tags[slot] = number + 1;
        }
        return block.array();
    }

    /** Search by (matrix position, packed key). An absent canonical key has count zero. */
    synchronized long count(long canonicalKey) throws IOException {
        require(file.isOpen(), "database is closed");
        checkKey(canonicalKey, k, keyLimit);
        long pos = position(canonicalKey);
        long low = 0, high = records;
        while (low < high) {
            long mid = (low + high) >>> 1;
            byte[] data = page(mid / pageRecords);
            int start = (int) (mid % pageRecords) * stride;
            long key = unsigned(data, start, keyBytes);
            checkKey(key, k, keyLimit);
            long count = unsigned(data, start + keyBytes, counterBytes);
            require(count != 0, "zero count in a stored record");
            if (key == canonicalKey) return count;
            long at = position(key);
            if (at < pos || (at == pos && key < canonicalKey)) low = mid + 1;
            else high = mid;
        }
        return 0;
    }

    /** Stream the entire payload without loading or mapping it into memory. */
    synchronized void verify() throws IOException {
        require(file.size() == offset + records * stride, "file size changed");
        Arrays.fill(tags, 0);
        int blockRecords = 65536 / stride;
        ByteBuffer block = ByteBuffer.allocate(blockRecords * stride);
        byte[] bytes = block.array();
        long lastPos = -1, lastKey = -1;
        for (long first = 0; first < records; first += blockRecords) {
            int n = (int) Math.min(records - first, blockRecords);
            block.clear().limit(n * stride);
            readAll(block, offset + first * stride);
            for (int i = 0; i < n; i++) {
                int start = i * stride;
                long key = unsigned(bytes, start, keyBytes);
                checkKey(key, k, keyLimit);
                long pos = position(key);
                require(pos > lastPos || (pos == lastPos && key > lastKey), "unsorted or duplicate record");
                require(unsigned(bytes, start + keyBytes, counterBytes) != 0, "zero count in a stored record");
                lastPos = pos;
                lastKey = key;
            }
        }
    }

    @Override public synchronized void close() throws IOException { file.close(); }

    /** A square identity matrix lets a native numeric sort produce Jellyfish hash order. */
    static final class Writer implements AutoCloseable {
        private final OutputStream out;
        private final int k, keyBytes, width;
        private final long keyLimit, ceiling;
        private final byte[] row;
        private long previous = -1;

        Writer(Path dest, int k) throws IOException { this(dest, k, 4); }

        Writer(Path dest, int k, int counterBytes) throws IOException {
            require(k >= 1 && k <= 31, "expected 1 to 31 bases per key");
            require(counterBytes >= 1 && counterBytes <= 4, "expected counter width 1 to 4");
            this.k = k;
            int bits = 2 * k;
            keyLimit = 1L << bits;
            keyBytes = (bits + 7) / 8;
            width = counterBytes;
            ceiling = (1L << (8 * width)) - 1;
            row = new byte[keyBytes + width];
            String header = "{\"alignment\":8,\"canonical\":true,\"counter_len\":" + width
                    + ",\"format\":\"binary/sorted\",\"key_len\":" + bits
                    + ",\"matrix1\":{\"c\":" + bits + ",\"identity\":true,\"r\":" + bits
                    + "},\"max_reprobe\":0,\"reprobes\":[0],\"size\":" + keyLimit + ",\"val_len\":7}";
            int padding = (8 - (PREFIX + header.length()) % 8) % 8;
            out = new BufferedOutputStream(Files.newOutputStream(dest, StandardOpenOption.CREATE_NEW), 65536);
            try {
                out.write(String.format(Locale.ROOT, "%09d", header.length() + padding).getBytes(StandardCharsets.US_ASCII));
                out.write(header.getBytes(StandardCharsets.US_ASCII));
                out.write(new byte[padding]);
            } catch (IOException failure) {
                try { out.close(); } catch (IOException e) { failure.addSuppressed(e); }
                throw failure;
            }
        }

        void append(long key, long count) throws IOException {
            checkKey(key, k, keyLimit);
            require(key > previous, "keys must be strictly increasing");
            require(count > 0, "counts must be positive");
            previous = key;
            long stored = Math.min(ceiling, count);
            for (int i = 0; i < keyBytes; i++) row[i] = (byte) (key >>> (8 * i));
            for (int i = 0; i < width; i++) row[keyBytes + i] = (byte) (stored >>> (8 * i));
            out.write(row);
        }

        @Override public void close() throws IOException { out.close(); }
    }
}
