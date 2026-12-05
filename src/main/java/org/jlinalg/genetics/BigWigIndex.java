/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.util.*;

/** Shared BBI R-tree traversal and block decoding for raw and zoomed data. */
final class BigWigIndex {
    record Block(long start, long end, long offset, int bytes) {}
    record Index(List<Block> blocks, long[] maximumEnd) {}
    private final BigWigSignal.Reader reader;

    BigWigIndex(BigWigSignal.Reader reader) { this.reader = reader; }

    Index load(long dataOffset, long indexOffset) throws IOException {
        ByteBuffer header = reader.bytes(indexOffset, 48);
        check(header.getInt() == 0x2468ace0, "Invalid BigWig R-tree signature");
        int fanout = reader.bounded(header.getInt(), 1, 65535);
        var blocks = new ArrayList<Block>();
        visit(dataOffset, indexOffset, indexOffset + 48, fanout, 0, new HashSet<>(), blocks);
        blocks.sort(Comparator.comparingLong(Block::start).thenComparingLong(Block::offset));
        long[] ends = new long[blocks.size()];
        for (int i = 0; i < blocks.size(); i++) ends[i] = Math.max(i == 0 ? 0 : ends[i-1], blocks.get(i).end);
        return new Index(blocks, ends);
    }

    private void visit(long dataOffset, long indexOffset, long node, int fanout, int depth, Set<Long> seen, List<Block> blocks) throws IOException {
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
                check(bytes > 0 && bytes <= reader.maximumBlockBytes && offset >= dataOffset && offset <= indexOffset - bytes,
                    "BigWig block exceeds data bounds");
                check(blocks.size() < 10_000_000, "BigWig block limit exceeded");
                blocks.add(new Block(start, end, offset, (int)bytes));
            } else {
                check(offset >= indexOffset + 48, "Invalid BigWig index child");
                visit(dataOffset, indexOffset, offset, fanout, depth + 1, seen, blocks);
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

    static long key(int id, long position) { return ((long)id << 32) | position; }

    static int firstGreater(long[] values, long target) {
        int left = 0, right = values.length;
        while (left < right) {
            int mid = (left + right) >>> 1;
            if (values[mid] <= target) left = mid + 1;
            else right = mid;
        }
        return left;
    }

    ByteBuffer unpack(Block block) throws IOException {
        byte[] raw = reader.bytes(block.offset, block.bytes).array();
        return ByteBuffer.wrap(reader.inflateBound == 0 ? raw : reader.inflate(raw)).order(reader.order);
    }

    private static void check(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }
}
