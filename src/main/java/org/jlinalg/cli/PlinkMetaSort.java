/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Objects;
import java.util.PriorityQueue;
import java.util.Set;

/** Stable external sort for validated association rows, preserving file order within a study. */
final class PlinkMetaSort implements AutoCloseable {
    record Row(String id, int chrom, int pos, int study, long line, String a1, String a2, double beta, double se) {}
    @FunctionalInterface
    interface Sink { void accept(Row row) throws IOException; }

    // Runs at each level are adjacent blocks of the original stream. A full level is
    // merged immediately, bounding both open file handles and the number of run names.
    private static final int FAN_IN = 32;
    private static final int IO_BUFFER = 64 << 10;
    private static final long BUFFER_BUDGET = 64L << 20;
    private record Run(Path file, long rows) {}
    private final Path scratch;
    private final Set<Path> owned = new LinkedHashSet<>();
    private final List<List<Run>> levels = new ArrayList<>();
    private final Comparator<Row> order;
    private final int chunkRows;
    private final List<Row> buffer = new ArrayList<>();
    private long estimatedBytes;
    private boolean stopped;

    PlinkMetaSort(Path dir, int chunkRows, boolean mappedKey) throws IOException {
        if (chunkRows <= 0) throw new IllegalArgumentException("chunkRows must be positive");
        this.chunkRows = chunkRows;
        Comparator<Row> byId = Comparator.comparing(Row::id).thenComparingInt(Row::study).thenComparingLong(Row::line);
        order = mappedKey ? Comparator.comparingInt(Row::chrom).thenComparingInt(Row::pos).thenComparing(byId) : byId;
        scratch = Files.createTempDirectory(dir, ".plink-meta-");
    }

    void add(Row row) throws IOException {
        if (stopped) throw new IllegalStateException("PLINK sort is finished or closed");
        // A size budget in addition to the record limit protects against unusually long allele labels.
        long bytes = 240L + 2L * (row.id.length() + row.a1.length() + row.a2.length());
        if (!buffer.isEmpty() && (buffer.size() >= chunkRows || estimatedBytes + bytes > BUFFER_BUDGET)) {
            try {
                spill();
            } catch (IOException e) {
                stopped = true;
                throw e;
            }
        }
        buffer.add(row);
        estimatedBytes += bytes;
    }

    void finish(Sink sink) throws IOException {
        if (stopped) throw new IllegalStateException("PLINK sort is finished or closed");
        Objects.requireNonNull(sink);
        stopped = true;
        if (levels.isEmpty()) {
            buffer.sort(order);
            for (Row row : buffer) sink.accept(row);
            buffer.clear();
            return;
        }
        spill();
        // The lower levels hold the latest input. Append that tail after older
        // runs at each level, preserving this order even for completely equal keys.
        Run tail = null;
        for (int i = 0; i < levels.size(); i++) {
            List<Run> runs = levels.get(i);
            if (tail != null) runs.add(tail);
            if (runs.isEmpty()) continue;
            if (i == levels.size() - 1) merge(runs, sink);
            else tail = runs.size() == 1 ? runs.get(0) : combine(runs);
        }
    }

    private void spill() throws IOException {
        buffer.sort(order);
        Path file = temporary();
        try (var out = output(file)) {
            for (Row row : buffer) write(out, row);
        }
        Run run = new Run(file, buffer.size());
        buffer.clear();
        estimatedBytes = 0;
        for (int i = 0; ; i++) {
            if (i == levels.size()) levels.add(new ArrayList<>());
            List<Run> runs = levels.get(i);
            runs.add(run);
            if (runs.size() < FAN_IN) break;
            run = combine(runs);
            runs.clear();
        }
    }

    private Path temporary() throws IOException {
        Path file = Files.createTempFile(scratch, "run-", ".bin");
        owned.add(file);
        return file;
    }

    private static DataOutputStream output(Path file) throws IOException {
        return new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(file), IO_BUFFER));
    }

    private static void write(DataOutputStream out, Row row) throws IOException {
        out.writeUTF(row.id);
        out.writeInt(row.chrom);
        out.writeInt(row.pos);
        out.writeInt(row.study);
        out.writeLong(row.line);
        out.writeUTF(row.a1);
        out.writeUTF(row.a2);
        out.writeDouble(row.beta);
        out.writeDouble(row.se);
    }

    private Run combine(List<Run> runs) throws IOException {
        Path file = temporary();
        try (var out = output(file)) {
            merge(runs, row -> write(out, row));
        }
        long count = 0;
        for (Run run : runs) {
            count += run.rows;
            Files.delete(run.file);
            owned.remove(run.file);
        }
        return new Run(file, count);
    }

    private static final class Cursor {
        final DataInputStream in;
        final int ordinal;
        long remaining;
        Row row;

        Cursor(Run run, int ordinal) throws IOException {
            this.ordinal = ordinal;
            remaining = run.rows;
            in = new DataInputStream(new BufferedInputStream(Files.newInputStream(run.file), IO_BUFFER));
        }

        boolean advance() throws IOException {
            if (remaining == 0) {
                if (in.read() != -1) throw new IOException("Unexpected trailing PLINK sort data");
                return false;
            }
            // Use the recorded row count. A short read must fail, even at a record boundary.
            row = new Row(in.readUTF(), in.readInt(), in.readInt(), in.readInt(), in.readLong(),
                    in.readUTF(), in.readUTF(), in.readDouble(), in.readDouble());
            remaining--;
            return true;
        }
    }

    private static final class Inputs implements AutoCloseable {
        final List<Cursor> cursors = new ArrayList<>();

        @Override public void close() throws IOException {
            IOException failure = null;
            for (Cursor cursor : cursors) {
                try { cursor.in.close(); }
                catch (IOException e) { failure = collect(failure, e); }
            }
            if (failure != null) throw failure;
        }
    }

    private void merge(List<Run> runs, Sink sink) throws IOException {
        var queue = new PriorityQueue<Cursor>((a, b) -> {
            int c = order.compare(a.row, b.row);
            return c != 0 ? c : Integer.compare(a.ordinal, b.ordinal);
        });
        try (var inputs = new Inputs()) {
            for (Run run : runs) {
                Cursor cursor = new Cursor(run, inputs.cursors.size());
                inputs.cursors.add(cursor);
                if (cursor.advance()) queue.add(cursor);
            }
            while (!queue.isEmpty()) {
                Cursor cursor = queue.remove();
                sink.accept(cursor.row);
                if (cursor.advance()) queue.add(cursor);
            }
        }
    }

    private static IOException collect(IOException first, IOException next) {
        if (first == null) return next;
        first.addSuppressed(next);
        return first;
    }

    @Override public void close() throws IOException {
        stopped = true;
        buffer.clear();
        levels.clear();
        IOException failure = null;
        for (var it = owned.iterator(); it.hasNext();) {
            try {
                Files.deleteIfExists(it.next());
                it.remove();
            } catch (IOException e) { failure = collect(failure, e); }
        }
        try { Files.deleteIfExists(scratch); }
        catch (IOException e) { failure = collect(failure, e); }
        if (failure != null) throw failure;
    }
}
