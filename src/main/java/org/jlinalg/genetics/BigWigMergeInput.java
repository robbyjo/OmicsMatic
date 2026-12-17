/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.Map;

/** Windowed full-resolution BBI input. Only index entries and one data block stay in memory. */
public final class BigWigMergeInput implements AutoCloseable {
    @FunctionalInterface
    public interface Visitor {
        void interval(int startInWindow, int endInWindow, float value);
    }

    private final FileChannel channel;
    private final BigWigSignal.Reader reader;
    private final BigWigIndex tree;
    private final BigWigIndex.Index index;
    private final Map<String, Integer> ids = new HashMap<>();
    final Map<String, Long> lengths;
    private BigWigIndex.Block cached;
    private ByteBuffer buffer;

    public BigWigMergeInput(Path path) throws IOException {
        channel = FileChannel.open(path, StandardOpenOption.READ);
        try {
            reader = new BigWigSignal.Reader(channel, Long.MAX_VALUE, 10_000_000, 64 << 20);
            lengths = reader.readDictionary(true);
            reader.chromosomes.forEach((id, c) -> ids.put(c.name(), id));
            tree = new BigWigIndex(reader);
            index = reader.indexOffset == 0 ? null : tree.load(reader.dataOffset, reader.indexOffset, false);
        } catch (IOException | RuntimeException failure) {
            channel.close();
            throw new IOException("Cannot read BigWig " + path + ": " + failure.getMessage(), failure);
        }
    }

    public Map<String, Long> chromosomes() { return java.util.Collections.unmodifiableMap(lengths); }

    /** Visit full-resolution records clipped to [start, end), with offsets relative to start.
     * Uncovered bases produce no calls. Values include explicit zeros and are not rounded.
     * Use bounded, nonoverlapping windows and a separate reader for each concurrent query.
     */
    public void visit(String chromosome, long start, long end, Visitor consumer) throws IOException {
        if (start < 0 || end < start || end - start > Integer.MAX_VALUE || end > 0xffffffffL)
            throw new IllegalArgumentException("Invalid BigWig query window");
        Integer id = ids.get(chromosome);
        if (id == null || index == null) return;
        long lower = BigWigIndex.key(id, start);
        long upper = BigWigIndex.key(id, end);
        int first = BigWigIndex.firstGreater(index.maximumEnd(), lower);
        var blocks = new ArrayList<BigWigIndex.Block>();
        for (int i = first; i < index.blocks().size(); i++) {
            var entry = index.blocks().get(i);
            if (entry.start() >= upper) break;
            if (entry.end() > lower) blocks.add(entry);
        }
        // Kent queries raw blocks in file-offset order. It matters for overlapping records and cancellation.
        blocks.sort(Comparator.comparingLong(BigWigIndex.Block::offset));
        for (var entry : blocks) {
            if (!entry.equals(cached)) {
                buffer = tree.unpack(entry);
                cached = entry;
            }
            ByteBuffer data = buffer.duplicate().order(reader.order);
            while (data.hasRemaining()) section(data, id, start, end, consumer);
        }
    }

    private void section(ByteBuffer data, int id, long start, long end, Visitor consumer) throws IOException {
        if (data.remaining() < 24) throw new IOException("Truncated BigWig section header");
        int stored = data.getInt();
        var chromosome = reader.chromosomes.get(stored);
        long first = reader.u32(data);
        long last = reader.u32(data);
        long step = reader.u32(data);
        long span = reader.u32(data);
        int type = Byte.toUnsignedInt(data.get());
        data.get();
        int count = Short.toUnsignedInt(data.getShort());
        if (chromosome == null || last < first || type < 1 || type > 3)
            throw new IOException("Invalid BigWig section type, chromosome or bounds");
        int size = (16 - 4 * type) * count;
        if (data.remaining() < size) throw new IOException("Truncated BigWig values");
        if (stored != id || first >= end || last <= start) {
            data.position(data.position() + size);
            return;
        }
        for (int i = 0; i < count; i++) {
            long left = type == 3 ? first + i * step : reader.u32(data);
            long right = type == 1 ? reader.u32(data) : left + span;
            float value = data.getFloat();
            if (right < left || right > chromosome.length())
                throw new IOException("BigWig interval exceeds " + chromosome.name() + " bounds");
            long a = Math.max(left, start);
            long b = Math.min(right, end);
            if (a < b) consumer.interval((int)(a - start), (int)(b - start), value);
        }
    }

    @Override public void close() throws IOException {
        channel.close();
    }
}
