/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Find every occurrence of repeated variant IDs without retaining the whole panel in memory. */
final class PlinkImportIds implements AutoCloseable {
    private static final int MAX_ROWS = 50_000_000;
    private static final int CHUNK_ROWS = 250_000;
    private static final int CHUNK_BYTES = 32 * 1024 * 1024;
    private static final int FAN_IN = 64;

    private record Row(String id, int position) {
        void write(DataOutputStream out) throws IOException {
            out.writeUTF(id);
            out.writeInt(position);
        }
    }

    private record Run(Path path, int rows) {}
    private static final Comparator<Row> BY_ID = Comparator.comparing(Row::id);

    private final Path scratch;
    private final int rowLimit, byteLimit;
    private final List<Row> chunk = new ArrayList<>();
    private final List<Path> files = new ArrayList<>();
    private List<Run> runs = new ArrayList<>();
    private int size, bytes;
    private boolean finished;

    PlinkImportIds(Path dir) throws IOException {
        this(dir, CHUNK_ROWS, CHUNK_BYTES);
    }

    PlinkImportIds(Path dir, int rowLimit, int byteLimit) throws IOException {
        if (rowLimit < 1 || rowLimit > CHUNK_ROWS || byteLimit < 1 || byteLimit > CHUNK_BYTES)
            throw new IllegalArgumentException("Invalid variant ID chunk limits");
        this.rowLimit = rowLimit;
        this.byteLimit = byteLimit;
        scratch = Files.createTempDirectory(dir, ".plink-ids-");
    }

    void add(String id) throws IOException {
        if (finished) throw new IllegalStateException("Variant ID collection is complete");
        if (size == MAX_ROWS) throw new IOException("At most 50 million candidate variants are supported");
        if (id == null || id.isEmpty() || id.length() > 16_384)
            throw new IOException("Expected a variant ID of 1 to 16384 ASCII characters");
        for (int i = 0; i < id.length(); i++)
            if (id.charAt(i) < '!' || id.charAt(i) > '~')
                throw new IOException("Expected a printable ASCII variant ID without spaces");

        // For printable ASCII, writeUTF needs two length bytes and one byte per character.
        int length = 2 + id.length() + Integer.BYTES;
        if (length > byteLimit) throw new IOException("Variant ID exceeds the sort chunk limit");
        if (chunk.size() == rowLimit || bytes + length > byteLimit) spill();
        chunk.add(new Row(id, size++));
        bytes += length;
    }

    /** Zero-based candidate positions, including the first member of each duplicate group. */
    BitSet duplicates() throws IOException {
        if (finished) throw new IllegalStateException("Variant ID collection is complete");
        finished = true;
        var matches = new Matches(size);
        if (runs.isEmpty()) {
            chunk.sort(BY_ID);
            for (Row row : chunk) matches.visit(row);
            chunk.clear();
        } else {
            if (!chunk.isEmpty()) spill();
            while (runs.size() > FAN_IN) reduce();
            merge(runs, matches::visit);
        }
        return matches.positions;
    }

    private static final class Matches {
        private final BitSet positions;
        private Row previous;

        Matches(int size) { positions = new BitSet(size); }

        void visit(Row row) {
            if (previous != null && previous.id.equals(row.id)) {
                positions.set(previous.position);
                positions.set(row.position);
            }
            previous = row;
        }
    }

    private Path newFile() throws IOException {
        Path path = Files.createTempFile(scratch, "run-", ".bin");
        files.add(path);
        return path;
    }

    private static DataOutputStream output(Path path) throws IOException {
        return new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path)));
    }

    private void spill() throws IOException {
        chunk.sort(BY_ID);
        Path path = newFile();
        try (var out = output(path)) {
            for (Row row : chunk) row.write(out);
        }
        runs.add(new Run(path, chunk.size()));
        chunk.clear();
        bytes = 0;
    }

    /** Bound open files even when long IDs fill chunks before the row limit. */
    private void reduce() throws IOException {
        var next = new ArrayList<Run>();
        for (int from = 0; from < runs.size(); from += FAN_IN) {
            var group = runs.subList(from, Math.min(from + FAN_IN, runs.size()));
            if (group.size() == 1) {
                next.add(group.get(0));
                continue;
            }
            Path path = newFile();
            try (var out = output(path)) {
                merge(group, row -> row.write(out));
            }
            next.add(new Run(path, group.stream().mapToInt(Run::rows).sum()));
            for (Run run : group) Files.delete(run.path);
        }
        runs = next;
    }

    @FunctionalInterface
    private interface Sink {
        void visit(Row row) throws IOException;
    }

    private static final class Cursor {
        final DataInputStream input;
        int remaining;
        Row current;

        Cursor(DataInputStream input, int rows) {
            this.input = input;
            remaining = rows;
        }

        boolean advance() throws IOException {
            // A truncated record must fail the import, even at a record boundary.
            if (remaining == 0) return false;
            current = new Row(input.readUTF(), input.readInt());
            remaining--;
            return true;
        }
    }

    private static void merge(List<Run> group, Sink sink) throws IOException {
        var queue = new PriorityQueue<Cursor>(Comparator.comparing((Cursor c) -> c.current, BY_ID));
        try (var inputs = new Inputs()) {
            for (Run run : group) {
                var cursor = new Cursor(inputs.open(run.path), run.rows);
                if (cursor.advance()) queue.add(cursor);
            }
            while (!queue.isEmpty()) {
                Cursor cursor = queue.remove();
                sink.visit(cursor.current);
                if (cursor.advance()) queue.add(cursor);
            }
        }
    }

    private static final class Inputs implements AutoCloseable {
        final List<DataInputStream> streams = new ArrayList<>();

        DataInputStream open(Path path) throws IOException {
            var input = new DataInputStream(new BufferedInputStream(Files.newInputStream(path)));
            streams.add(input);
            return input;
        }

        @Override public void close() throws IOException {
            IOException failure = null;
            for (var stream : streams) {
                try { stream.close(); }
                catch (IOException ex) { failure = combine(failure, ex); }
            }
            if (failure != null) throw failure;
        }
    }

    private static IOException combine(IOException first, IOException next) {
        if (first == null) return next;
        first.addSuppressed(next);
        return first;
    }

    @Override public void close() throws IOException {
        finished = true;
        chunk.clear();
        runs.clear();
        IOException failure = null;
        for (Path file : files) {
            try { Files.deleteIfExists(file); }
            catch (IOException ex) { failure = combine(failure, ex); }
        }
        try { Files.deleteIfExists(scratch); }
        catch (IOException ex) { failure = combine(failure, ex); }
        if (failure != null) throw failure;
        files.clear();
    }
}
