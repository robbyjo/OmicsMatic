/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.*;

/**
 * Exact pandas average ranks, bounded per-group memory, using sequential spills for large groups.
 */
final class Sce2gRanks {
    private Sce2gRanks() {}

    private static final int BUFFER = 65536;

    private static DataInputStream in(Path p) throws IOException {
        return new DataInputStream(new BufferedInputStream(Files.newInputStream(p), BUFFER));
    }

    private static DataOutputStream out(Path p) throws IOException {
        return new DataOutputStream(
                new BufferedOutputStream(
                        Files.newOutputStream(p, StandardOpenOption.CREATE_NEW), BUFFER));
    }

    interface Sorted {
        double get(long i) throws IOException;
    }

    static double quantile(double score, long count, Sorted sorted) throws IOException {
        if (score == 0) {
            return 0;
        }
        if (count == 1) {
            return Double.NaN;
        }
        long low = 0;
        long high = count;
        while (low < high) {
            long middle = low + ((high - low) >>> 1);
            if (sorted.get(middle) < score) {
                low = middle + 1;
            } else {
                high = middle;
            }
        }
        long firstEqual = low;
        if (firstEqual == count || sorted.get(firstEqual) != score) {
            throw new IOException("Inconsistent sorted score data.");
        }
        if (firstEqual + 1 == count || sorted.get(firstEqual + 1) != score) {
            return (double) firstEqual / (count - 1);
        }
        high = count;
        while (low < high) {
            long middle = low + ((high - low) >>> 1);
            if (sorted.get(middle) <= score) {
                low = middle + 1;
            } else {
                high = middle;
            }
        }
        return (firstEqual + (low - firstEqual - 1) * 0.5) / (count - 1);
    }

    /**
     * Operates on one cell type in original row order. Raw and normalized files each use 8
     * bytes/row.
     */
    static boolean normalize(
            Path raw, Path normalized, long n, int maxScores, Path scratch, Sce2gModel model)
            throws IOException {
        if (Files.size(raw) != Math.multiplyExact(8L, n)) {
            throw new IOException("Incomplete raw score spool.");
        }
        if (n <= maxScores) {
            double[] sorted = new double[(int) n];
            try (var input = in(raw)) {
                for (int i = 0; i < sorted.length; i++) {
                    sorted[i] = input.readDouble();
                }
            }
            Arrays.sort(sorted);
            writeNormalized(raw, normalized, n, i -> sorted[(int) i], model);
            return false;
        }
        List<Path> parts = new ArrayList<>();
        try (var input = in(raw)) {
            double[] buffer = new double[maxScores];
            for (long left = n; left > 0; left -= maxScores) {
                int len = (int) Math.min(left, maxScores);
                for (int i = 0; i < len; i++) {
                    buffer[i] = input.readDouble();
                }
                Arrays.sort(buffer, 0, len);
                Path part = scratch.resolve("sort-" + parts.size() + ".bin");
                try (var dest = out(part)) {
                    for (int i = 0; i < len; i++) {
                        dest.writeDouble(buffer[i]);
                    }
                }
                parts.add(part);
            }
        }
        int round = 0;
        while (parts.size() > 1) {
            var merged = new ArrayList<Path>();
            for (int start = 0; start < parts.size(); start += 32) {
                List<Path> block = parts.subList(start, Math.min(start + 32, parts.size()));
                if (block.size() == 1) {
                    merged.add(block.get(0));
                    continue;
                }
                Path target = scratch.resolve("merge-" + round + "-" + start + ".bin");
                merge(block, target);
                for (Path consumed : block) {
                    Files.delete(consumed);
                }
                merged.add(target);
            }
            parts = merged;
            round++;
        }
        Path sorted = parts.get(0);
        try (var array = new PagedSortedScores(sorted, n, maxScores)) {
            writeNormalized(raw, normalized, n, array, model);
        }
        Files.delete(sorted);
        return true;
    }

    private static void writeNormalized(Path raw, Path target, long n, Sorted sorted, Sce2gModel m)
            throws IOException {
        try (var input = in(raw);
                var writer = out(target)) {
            for (long i = 0; i < n; i++) {
                double quantile = quantile(input.readDouble(), n, sorted);
                writer.writeDouble(m.interpolate(quantile));
            }
        }
    }

    private static final class RunCursor {
        final DataInputStream stream;
        long remaining;
        double value;

        RunCursor(DataInputStream stream, long count) {
            this.stream = stream;
            this.remaining = count;
        }

        void next() throws IOException {
            value = stream.readDouble();
            remaining--;
        }
    }

    private static void merge(List<Path> parts, Path to) throws IOException {
        var queue = new PriorityQueue<RunCursor>(Comparator.comparingDouble(x -> x.value));
        var open = new ArrayList<DataInputStream>();
        try (var writer = out(to)) {
            for (Path p : parts) {
                var input = in(p);
                open.add(input);
                RunCursor cursor = new RunCursor(input, Files.size(p) / 8);
                cursor.next();
                queue.add(cursor);
            }
            while (!queue.isEmpty()) {
                RunCursor cursor = queue.remove();
                writer.writeDouble(cursor.value);
                if (cursor.remaining > 0) {
                    cursor.next();
                    queue.add(cursor);
                }
            }
        } finally {
            for (var input : open) {
                input.close();
            }
        }
    }

    /** Read-only page cache avoids a mapped scratch file surviving its transaction on Windows. */
    private static final class PagedSortedScores implements Sorted, AutoCloseable {
        private static final int PAGE = 2048;
        private final FileChannel channel;
        private final long size;
        private final int pageCapacity;
        private final Map<Long, double[]> pages = new LinkedHashMap<>(16, .75f, true);
        private final ByteBuffer buffer = ByteBuffer.allocate(PAGE * 8);

        PagedSortedScores(Path file, long n, int capacity) throws IOException {
            channel = FileChannel.open(file, StandardOpenOption.READ);
            size = n;
            pageCapacity = Math.max(1, capacity / PAGE);
        }

        public double get(long i) throws IOException {
            long page = i / PAGE;
            double[] data = pages.get(page);
            if (data == null) {
                if (pages.size() >= pageCapacity) {
                    var oldest = pages.keySet().iterator();
                    oldest.next();
                    oldest.remove();
                }
                int len = (int) Math.min(PAGE, size - page * PAGE);
                buffer.clear().limit(len * 8);
                long byteOffset = page * PAGE * 8;
                while (buffer.hasRemaining()) {
                    int read = channel.read(buffer, byteOffset + buffer.position());
                    if (read < 0) {
                        throw new EOFException("Short external score sort.");
                    }
                }
                buffer.flip();
                data = new double[len];
                buffer.asDoubleBuffer().get(data);
                pages.put(page, data);
            }
            return data[(int) (i % PAGE)];
        }

        public void close() throws IOException {
            channel.close();
        }
    }
}
