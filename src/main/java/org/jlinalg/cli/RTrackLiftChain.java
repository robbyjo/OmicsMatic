/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Aligned UCSC blocks in forward, one-based coordinates on both assemblies. */
final class RTrackLiftChain {
    record Block(int start, int end, String chrom, int toStart, boolean reversed, int fileOrder) {
        int mappedStart(int clippedStart, int clippedEnd) {
            return toStart + (reversed ? end - clippedEnd : clippedStart - start);
        }
    }

    /** Balanced interval index. In-order traversal is the subject NCList's genomic order. */
    static final class Index {
        private final Block[] blocks;
        private final int[] subtreeEnd;
        Index(List<Block> input) {
            blocks = input.toArray(Block[]::new);
            Arrays.sort(blocks, Comparator.comparingInt(Block::start)
                    .thenComparing(Comparator.comparingInt(Block::end).reversed()).thenComparingInt(Block::fileOrder));
            subtreeEnd = new int[blocks.length];
            index(0, blocks.length);
        }
        private int index(int lo, int hi) {
            if (lo == hi) return 0;
            int m = (lo + hi) >>> 1;
            int maximum = Math.max(index(lo, m), index(m + 1, hi));
            return subtreeEnd[m] = Math.max(maximum, blocks[m].end());
        }
        private void overlaps(int lo, int hi, int start, int end, List<Block> out) {
            if (lo == hi) return;
            int m = (lo + hi) >>> 1;
            if (subtreeEnd[m] < start) return;
            overlaps(lo, m, start, end, out);
            Block block = blocks[m];
            if (block.start() > end) return;
            if (block.end() >= start) out.add(block);
            overlaps(m + 1, hi, start, end, out);
        }
        List<Block> hits(int start, int end, long queryCount) {
            var result = new ArrayList<Block>();
            overlaps(0, blocks.length, start, end, result);
            // findOverlaps indexes the smaller collection; if the query was indexed,
            // iteration over the original subject preserves the file's block order.
            if (queryCount < blocks.length && result.size() > 1) result.sort(Comparator.comparingInt(Block::fileOrder));
            return result;
        }
    }

    record Loaded(Map<String,Index> indexes, long chains, long blocks, long excludedChains) {}

    private static final class Header {
        final String from, to;
        final int fromSize, toSize, fromEnd, toEnd;
        final boolean fromReverse, toReverse, excluded;
        long fromPos, toPos;

        Header(String[] fields, String exclude) throws IOException {
            if (fields.length != 13) throw new IOException("A UCSC chain header must have 13 fields");
            from = fields[2];
            to = fields[7];
            fromSize = Integer.parseInt(fields[3]);
            toSize = Integer.parseInt(fields[8]);
            fromPos = Integer.parseInt(fields[5]);
            fromEnd = Integer.parseInt(fields[6]);
            toPos = Integer.parseInt(fields[10]);
            toEnd = Integer.parseInt(fields[11]);
            fromReverse = reverse(fields[4]);
            toReverse = reverse(fields[9]);
            excluded = exclude != null && (from.contains(exclude) || to.contains(exclude));
            if (fromPos < 0 || fromPos >= fromEnd || fromEnd > fromSize ||
                    toPos < 0 || toPos >= toEnd || toEnd > toSize) throw new IOException("Invalid chain bounds");
        }
        private static boolean reverse(String strand) throws IOException {
            if ("+".equals(strand)) return false;
            if ("-".equals(strand)) return true;
            throw new IOException("Chain strand must be + or -");
        }
        Block consume(int width, int order) throws IOException {
            if (width <= 0 || fromPos + width > fromEnd || toPos + width > toEnd) throw new IOException("Block exceeds chain bounds");
            int first = Math.toIntExact(1 + (fromReverse ? fromSize - fromPos - width : fromPos));
            int target = Math.toIntExact(1 + (toReverse ? toSize - toPos - width : toPos));
            fromPos += width;
            toPos += width;
            return new Block(first, Math.toIntExact((long) first + width - 1), to, target, fromReverse != toReverse, order);
        }
    }

    static Loaded read(Path path, String exclude) throws IOException {
        Map<String,List<Block>> rows = new LinkedHashMap<>();
        Header header = null;
        long chainCount = 0, blockCount = 0, excluded = 0, lineNumber = 0;
        try (var input = FollowupSupport.textReader(path)) {
            for (String line; (line = input.readLine()) != null;) {
                lineNumber++;
                if (line.isBlank() || line.stripLeading().startsWith("#")) continue;
                String[] fields = line.strip().split("\\s+");
                if (fields[0].equals("chain")) {
                    if (header != null) throw new IOException("Incomplete chain before next header");
                    header = new Header(fields, exclude);
                    chainCount++;
                    if (header.excluded) excluded++;
                    continue;
                }
                if (header == null || fields.length != 1 && fields.length != 3) throw new IOException("Expected a chain block");
                int width = Integer.parseInt(fields[0]);
                List<Block> chromosome = header.excluded ? null : rows.computeIfAbsent(header.from, k -> new ArrayList<>());
                Block block = header.consume(width, chromosome == null ? 0 : chromosome.size());
                if (chromosome != null) {
                    chromosome.add(block);
                    blockCount++;
                }
                if (fields.length == 1) {
                    if (header.fromPos != header.fromEnd || header.toPos != header.toEnd) throw new IOException("Final block does not reach both chain endpoints");
                    header = null;
                } else {
                    int dt = Integer.parseInt(fields[1]);
                    int dq = Integer.parseInt(fields[2]);
                    if (dt < 0 || dq < 0) throw new IOException("Negative chain gap");
                    header.fromPos += dt;
                    header.toPos += dq;
                }
            }
            if (header != null) throw new IOException("Unterminated UCSC chain");
        } catch (IOException | NumberFormatException e) {
            throw new IOException("Invalid chain at line " + lineNumber + " in " + path + ": " + e.getMessage(), e);
        }
        Map<String,Index> index = new LinkedHashMap<>();
        rows.forEach((chrom, blocks) -> index.put(chrom, new Index(blocks)));
        return new Loaded(index, chainCount, blockCount, excluded);
    }

    private RTrackLiftChain() {}
}
