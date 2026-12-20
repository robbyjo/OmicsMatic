/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Exact packed-word counts with bounded-memory sorting and bounded merge fan-in. */
final class JellyfishCounter implements AutoCloseable {
    private static final int FAN_IN = 32;
    private static final int BUFFER = 32 * 1024;

    /** First-pass sorted batches, pre-filter statistics, and final output accounting. */
    record Stats(long total, long distinct, long unique, long maxCount, int runs, long stored, long clipped) {}
    private record Run(Path path, long keys, long occurrences) {}
    @FunctionalInterface private interface Emit {
        void append(long key, long count) throws IOException;
    }

    private final Path temp;
    private final int k;
    private final long limit;
    private final Set<Path> owned = new HashSet<>();
    private List<Run> runs = new ArrayList<>();
    private long[] buffer;
    private int used;
    private long added;

    JellyfishCounter(Path temp, int k, int memoryMiB) throws IOException {
        if (k < 1 || k > 31) throw new IllegalArgumentException("k must be between 1 and 31");
        if (memoryMiB < 1 || memoryMiB > 1024)
            throw new IllegalArgumentException("Sort buffer must be between 1 and 1024 MiB");
        if (!Files.isDirectory(temp)) throw new IOException("A temporary directory is required for sorting");
        this.temp = temp;
        this.k = k;
        limit = 1L << (2 * k);
        buffer = new long[memoryMiB << 17];
    }

    void add(long canonicalKey) throws IOException {
        ensureOpen();
        if (canonicalKey < 0 || canonicalKey >= limit)
            throw new IllegalArgumentException("Packed word does not fit k");
        if (used == buffer.length) {
            try {
                spill();
            } catch (IOException | RuntimeException cause) {
                try { close(); } catch (IOException cleanup) { cause.addSuppressed(cleanup); }
                throw cause;
            }
        }
        added = Math.incrementExact(added);
        buffer[used++] = canonicalKey;
    }

    Stats finish(Path database) throws IOException {
        return finish(database, 1, 4);
    }

    Stats finish(Path database, long lowerCount, int counterBytes) throws IOException {
        ensureOpen();
        try (Output output = new Output(database, lowerCount, counterBytes)) {
            int batches;
            try (JellyfishCounter counter = this) {
                if (lowerCount < 1 || counterBytes < 1 || counterBytes > 4)
                    throw new IllegalArgumentException("Require a positive lower count and 1 to 4 counter bytes");
                if (Files.exists(database, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(database.toString());
                if (runs.isEmpty()) {
                    batches = used == 0 ? 0 : 1;
                    counter.sortInto(output);
                } else {
                    spill();
                    batches = runs.size();
                    buffer = null;
                    while (runs.size() > FAN_IN) compact();
                    merge(runs, output);
                }
                if (output.total != added) throw new IOException("Lost occurrences during k-mer counting");
            }
            return output.publish(batches);
        }
    }

    private void ensureOpen() {
        if (buffer == null) throw new IllegalStateException("Counter already finished or closed");
    }

    private void sortInto(Emit out) throws IOException {
        Arrays.sort(buffer, 0, used);
        for (int i = 0; i < used;) {
            int start = i;
            long key = buffer[i++];
            while (i < used && buffer[i] == key) i++;
            out.append(key, i - start);
        }
    }

    private void spill() throws IOException {
        try (RunWriter writer = new RunWriter()) {
            sortInto(writer);
            runs.add(writer.run());
        }
        used = 0;
    }

    private void compact() throws IOException {
        var next = new ArrayList<Run>();
        for (int i = 0; i < runs.size(); i += FAN_IN) {
            List<Run> batch = runs.subList(i, Math.min(i + FAN_IN, runs.size()));
            if (batch.size() == 1) {
                next.add(batch.get(0));
                continue;
            }
            try (RunWriter writer = new RunWriter()) {
                merge(batch, writer);
                next.add(writer.run());
            }
            for (Run run : batch) {
                Files.delete(run.path());
                owned.remove(run.path());
            }
        }
        runs = next;
    }

    // Packed keys use at most 62 bits. A negative token signals a following
    // exact 64-bit multiplicity, keeping singleton runs at eight bytes per key.
    private final class RunWriter implements Emit, AutoCloseable {
        final Path path;
        final DataOutputStream out;
        long keys, occurrences;

        RunWriter() throws IOException {
            path = Files.createTempFile(temp, "jf-", ".run");
            owned.add(path);
            out = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path), BUFFER));
        }

        public void append(long key, long count) throws IOException {
            out.writeLong(count == 1 ? key : key | Long.MIN_VALUE);
            if (count != 1) out.writeLong(count);
            keys++;
            occurrences = Math.addExact(occurrences, count);
        }

        Run run() { return new Run(path, keys, occurrences); }
        public void close() throws IOException { out.close(); }
    }

    private final class Cursor {
        final DataInputStream in;
        long left, remaining, key = -1, count;

        Cursor(Run run) throws IOException {
            in = new DataInputStream(new BufferedInputStream(Files.newInputStream(run.path()), BUFFER));
            left = run.keys();
            remaining = run.occurrences();
        }

        boolean advance() throws IOException {
            if (left == 0) {
                if (remaining != 0 || in.read() != -1) throw new IOException("Inconsistent k-mer spill length");
                return false;
            }
            long token = in.readLong(), next = token & Long.MAX_VALUE;
            count = token < 0 ? in.readLong() : 1;
            if (next <= key || next >= limit || (token < 0 && count < 2) || count > remaining)
                throw new IOException("Corrupt k-mer spill record");
            key = next;
            remaining -= count;
            left--;
            return true;
        }
    }

    private void merge(List<Run> batch, Emit output) throws IOException {
        var heap = new PriorityQueue<Cursor>(Comparator.comparingLong(c -> c.key));
        class Readers implements AutoCloseable {
            final List<Cursor> all = new ArrayList<>();
            public void close() throws IOException {
                IOException failed = null;
                for (Cursor c : all) {
                    try { c.in.close(); } catch (IOException e) { failed = collect(failed, e); }
                }
                if (failed != null) throw failed;
            }
        }
        try (Readers readers = new Readers()) {
            for (Run run : batch) {
                Cursor c = new Cursor(run);
                readers.all.add(c);
                if (c.advance()) heap.add(c);
            }
            while (!heap.isEmpty()) {
                long key = heap.element().key, count = 0;
                do {
                    Cursor c = heap.remove();
                    count = Math.addExact(count, c.count);
                    if (c.advance()) heap.add(c);
                } while (!heap.isEmpty() && heap.element().key == key);
                output.append(key, count);
            }
        }
    }

    private final class Output implements Emit, AutoCloseable {
        final Path dest;
        final long lower, ceiling;
        final int width;
        Path dir, partial;
        JellyfishDatabase.Writer writer;
        long total, distinct, unique, maxCount, stored, clipped;

        Output(Path dest, long lower, int width) {
            this.dest = dest;
            this.lower = lower;
            this.width = width;
            ceiling = (1L << (8 * width)) - 1;
        }

        public void append(long key, long count) throws IOException {
            total = Math.addExact(total, count);
            distinct++;
            if (count == 1) unique++;
            maxCount = Math.max(maxCount, count);
            if (count < lower) return;
            if (writer == null) {
                dir = Files.createTempDirectory(dest.toAbsolutePath().getParent(), ".jf-");
                partial = dir.resolve("counts.jf");
                writer = new JellyfishDatabase.Writer(partial, k, width);
            }
            writer.append(key, count);
            stored++;
            if (count > ceiling) clipped++;
        }

        Stats publish(int batches) throws IOException {
            if (writer != null) {
                finishWriter();
                Files.move(partial, dest);
                partial = null;
            }
            return new Stats(total, distinct, unique, maxCount, batches, stored, clipped);
        }

        private void finishWriter() throws IOException {
            var active = writer;
            writer = null;
            if (active != null) active.close();
        }

        public void close() throws IOException {
            IOException failed = null;
            try { finishWriter(); } catch (IOException e) { failed = e; }
            if (partial != null) {
                try { Files.deleteIfExists(partial); } catch (IOException e) { failed = collect(failed, e); }
            }
            if (dir != null) {
                try { Files.deleteIfExists(dir); } catch (IOException e) { failed = collect(failed, e); }
            }
            if (failed != null) throw failed;
        }
    }

    private static IOException collect(IOException first, IOException next) {
        if (first == null) return next;
        first.addSuppressed(next);
        return first;
    }

    @Override public void close() throws IOException {
        buffer = null;
        runs.clear();
        IOException failed = null;
        for (var it = owned.iterator(); it.hasNext();) {
            try {
                Files.deleteIfExists(it.next());
                it.remove();
            } catch (IOException e) {
                failed = collect(failed, e);
            }
        }
        if (failed != null) throw failed;
    }
}
