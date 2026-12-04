/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;

/** Indexed local BigWig4 means with pyBigWig's covered-base and zoom semantics. */
public final class BigWigMeans implements AutoCloseable {
    private record Level(long reduction, long data, long index) {}
    private record Block(long start, long end, long offset, int bytes) {}
    private record Index(List<Block> blocks, long[] maximumEnd) {}

    private final FileChannel channel;
    private final BigWigSignal.Reader reader;
    private final Map<String, Long> lengths;
    private final Map<String, Integer> ids = new HashMap<>();
    private final List<Level> levels = new ArrayList<>();
    private final Map<Level, Index> indexes = new HashMap<>();
    private final LinkedHashMap<Block, Records> cache = new LinkedHashMap<>(32, .75f, true);
    private long cacheBytes;
    private final double headerSum;

    public BigWigMeans(Path path) throws IOException {
        channel = FileChannel.open(path, StandardOpenOption.READ);
        try {
            reader = new BigWigSignal.Reader(channel, Long.MAX_VALUE, 10_000_000, 64 << 20);
            lengths = reader.readDictionary();
            reader.chromosomes.forEach((id, chr) -> ids.put(chr.name(), id));
            ByteBuffer header = reader.bytes(0, 64);
            levels.add(new Level(0, reader.dataOffset, reader.indexOffset));
            int count = Short.toUnsignedInt(header.getShort(6));
            ByteBuffer zoom = reader.bytes(64, 24 * count);
            for (int i = 0; i < count; i++) {
                long reduction = reader.u32(zoom);
                zoom.getInt();
                long data = zoom.getLong(), index = zoom.getLong();
                check(reduction > 0 && data > 0 && data < index && index <= reader.size - 48, "Invalid zoom offsets");
                levels.add(new Level(reduction, data, index));
            }
            long summary = header.getLong(44);
            headerSum = summary == 0 ? 0 : reader.bytes(summary, 40).getDouble(24);
        } catch (IOException | RuntimeException failure) {
            channel.close();
            throw failure;
        }
    }

    /** Corresponds to pyBigWig.header()['sumData'], which truncates toward zero. */
    public double headerDepth() {
        return headerSum < 0 ? Math.ceil(headerSum) : Math.floor(headerSum);
    }

    public Map<String, Long> chromosomes() { return lengths; }

    /** Zero-based half-open interval. An uncovered interval returns NaN. */
    public double mean(String chromosome, long start, long end, boolean exact) throws IOException {
        Integer id = ids.get(chromosome);
        check(id != null, "Chromosome absent from track: " + chromosome);
        check(start >= 0 && start < end && end <= lengths.get(chromosome), "Interval outside track: " + chromosome + " " + start + " " + end);
        Level selected = levels.get(0);
        if (!exact) {
            for (Level candidate : levels) {
                if (candidate.reduction > selected.reduction && candidate.reduction <= (end - start) / 2) selected = candidate;
            }
        }
        if (selected.index == 0) return Double.NaN;
        Index index = indexes.get(selected);
        if (index == null) {
            index = index(selected);
            indexes.put(selected, index);
        }
        long lo = key(id, start), hi = key(id, end);
        double sum = 0, covered = 0;
        for (int b = firstGreater(index.maximumEnd, lo); b < index.blocks.size(); b++) {
            Block block = index.blocks.get(b);
            if (block.start >= hi) break;
            if (block.end <= lo) continue;
            Records records = cache.get(block);
            if (records == null) {
                records = decode(block, selected.reduction > 0);
                cache.put(block, records);
                cacheBytes += records.bytes();
                var it = cache.values().iterator();
                while (cacheBytes > (64L << 20) && cache.size() > 1) {
                    cacheBytes -= it.next().bytes();
                    it.remove();
                }
            }
            for (int i = firstGreater(records.ends, lo); i < records.starts.length && records.starts[i] < hi; i++) {
                long a = records.starts[i], z = records.ends[i];
                if (selected.reduction == 0) {
                    long length = Math.min(z, hi) - Math.max(a, lo);
                    sum += length * (double) records.values[i];
                    covered += length;
                } else {
                    // libBigWig getScalar uses the record's right edge when its left edge precedes the query.
                    double fraction = (a <= lo ? z - lo : Math.min(hi, z) - a) / (double) (z - a);
                    sum += fraction * records.values[i];
                    covered += fraction * Integer.toUnsignedLong(records.coverage[i]);
                }
            }
        }
        return covered == 0 ? Double.NaN : sum / covered;
    }

    private Index index(Level level) throws IOException {
        ByteBuffer header = reader.bytes(level.index, 48);
        check(header.getInt() == 0x2468ace0, "Invalid BigWig R-tree signature");
        int fanout = reader.bounded(header.getInt(), 1, 65535);
        var blocks = new ArrayList<Block>();
        visit(level, level.index + 48, fanout, 0, new HashSet<>(), blocks);
        blocks.sort(Comparator.comparingLong(Block::start).thenComparingLong(Block::offset));
        long[] ends = new long[blocks.size()];
        for (int i = 0; i < blocks.size(); i++) ends[i] = Math.max(i == 0 ? 0 : ends[i-1], blocks.get(i).end);
        return new Index(blocks, ends);
    }

    private void visit(Level level, long node, int fanout, int depth, Set<Long> seen, List<Block> blocks) throws IOException {
        check(depth <= 64 && seen.size() < 1_000_000 && seen.add(node), "Cyclic or excessive BigWig index");
        ByteBuffer head = reader.bytes(node, 4);
        int leaf = head.get(0), count = Short.toUnsignedInt(head.getShort(2));
        check((leaf == 0 || leaf == 1) && count <= fanout, "Invalid BigWig index node");
        ByteBuffer rows = reader.bytes(node + 4, count * (leaf == 1 ? 32 : 24));
        for (int i = 0; i < count; i++) {
            long start = position(rows), end = position(rows), offset = rows.getLong();
            check(start <= end, "Inverted BigWig block bounds");
            if (leaf == 1) {
                long bytes = rows.getLong();
                check(bytes > 0 && bytes <= reader.maximumBlockBytes && offset >= level.data && offset <= level.index - bytes,
                    "BigWig block exceeds data bounds");
                check(blocks.size() < 10_000_000, "BigWig block limit exceeded");
                blocks.add(new Block(start, end, offset, (int)bytes));
            } else {
                check(offset >= level.index + 48, "Invalid BigWig index child");
                visit(level, offset, fanout, depth + 1, seen, blocks);
            }
        }
    }

    private long position(ByteBuffer bytes) throws IOException {
        int id = bytes.getInt();
        long pos = reader.u32(bytes);
        var chr = reader.chromosomes.get(id);
        check(chr != null && pos <= chr.length(), "Invalid indexed chromosome or position");
        return key(id, pos);
    }

    private static long key(int id, long position) { return ((long)id << 32) | position; }

    private static int firstGreater(long[] values, long target) {
        int left = 0, right = values.length;
        while (left < right) {
            int mid = (left + right) >>> 1;
            if (values[mid] <= target) left = mid + 1;
            else right = mid;
        }
        return left;
    }

    private record Records(long[] starts, long[] ends, float[] values, int[] coverage) {
        long bytes() { return 128L + 20L * starts.length + 4L * coverage.length; }
    }

    private Records decode(Block block, boolean zoom) throws IOException {
        byte[] raw = reader.bytes(block.offset, block.bytes).array();
        ByteBuffer data = ByteBuffer.wrap(reader.inflateBound == 0 ? raw : reader.inflate(raw)).order(reader.order);
        int count = 0;
        if (zoom) {
            check(data.remaining() % 32 == 0, "Truncated zoom records");
            count = data.remaining() / 32;
        } else {
            ByteBuffer scan = data.duplicate().order(reader.order);
            while (scan.hasRemaining()) {
                check(scan.remaining() >= 24, "Truncated raw section");
                int type = scan.get(scan.position()+20);
                int n = Short.toUnsignedInt(scan.getShort(scan.position()+22));
                check(type >= 1 && type <= 3, "Unknown BigWig section type");
                int bytes = 24 + n * (16 - 4 * type);
                check(scan.remaining() >= bytes, "Truncated BigWig records");
                scan.position(scan.position() + bytes);
                count += n;
            }
        }
        check(count <= 2_000_000, "BigWig block exceeds the decoded record limit");
        var records = new Records(new long[count], new long[count], new float[count], new int[zoom ? count : 0]);
        int row = 0;
        while (data.hasRemaining()) {
            int id = data.getInt();
            var chromosome = reader.chromosomes.get(id);
            check(chromosome != null, "Unknown data chromosome");
            long lower = reader.u32(data), upper = reader.u32(data);
            check(lower <= upper && upper <= chromosome.length(), "Invalid BigWig section bounds");
            if (zoom) {
                records.starts[row] = key(id, lower);
                records.ends[row] = key(id, upper);
                records.coverage[row] = data.getInt();
                data.getLong();
                records.values[row++] = data.getFloat();
                data.getFloat();
            } else {
                long step = reader.u32(data), span = reader.u32(data);
                int type = data.get();
                data.get();
                int n = Short.toUnsignedInt(data.getShort());
                for (int j = 0; j < n; j++) {
                    long start = type == 3 ? lower + step * j : reader.u32(data);
                    long end = type == 1 ? reader.u32(data) : start + span;
                    check(start >= lower && end <= upper && end > start, "Invalid BigWig signal interval");
                    records.starts[row] = key(id, start);
                    records.ends[row] = key(id, end);
                    records.values[row++] = data.getFloat();
                }
            }
        }
        for (int i = 0; i < count; i++) {
            check(records.starts[i] < records.ends[i] && (i == 0 || records.ends[i-1] <= records.starts[i]), "Unsorted or overlapping BigWig records");
        }
        return records;
    }

    private static void check(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    @Override public void close() throws IOException { channel.close(); }
}
