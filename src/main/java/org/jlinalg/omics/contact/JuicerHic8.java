/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Format reference: Aiden Lab HiCFormatV8.md (MIT, Copyright 2016 Aiden Lab).
 * This independent decoder does not fit normalization or call domains/loops.
 */
package org.jlinalg.omics.contact;

import java.io.*;
import java.nio.*;
import java.nio.channels.FileChannel;
import java.nio.charset.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;

/** Bounded little-endian .hic version8 decoding, including every matrix, sparse
 * or dense zlib block, expected-value vector and normalization-vector index.
 * The caller selects scientific admission rules; raw IEEE values are preserved.
 */
public final class JuicerHic8 implements AutoCloseable {
    public record Limits(long maximumFileBytes, long maximumMetadataEntries,
                         long maximumRecordsPerZoom, int maximumVectorValues,
                         int maximumCompressedBlockBytes, int maximumInflatedBlockBytes,
                         int maximumStringBytes) {
        public Limits {
            if (maximumFileBytes < 1 || maximumMetadataEntries < 1 || maximumRecordsPerZoom < 1
                    || maximumVectorValues < 1 || maximumCompressedBlockBytes < 1
                    || maximumInflatedBlockBytes < 1 || maximumStringBytes < 1)
                throw new IllegalArgumentException("Positive complete-file/metadata/block/vector capacities required");
        }
    }
    public record Chromosome(int index, String name, int length) { }
    public record SiteVector(int chromosome, long position, int values) { }
    public record Header(String genomeId, Map<String,String> attributes,
                         List<Chromosome> chromosomes, List<Integer> basePairResolutions,
                         List<Integer> fragmentResolutions, List<SiteVector> sites,
                         long footerPosition, long bodyPosition) {
        public Header {
            attributes = Collections.unmodifiableMap(new LinkedHashMap<>(attributes));
            chromosomes = List.copyOf(chromosomes); basePairResolutions = List.copyOf(basePairResolutions);
            fragmentResolutions = List.copyOf(fragmentResolutions); sites = List.copyOf(sites);
        }
    }
    public record Block(int number, long position, int bytes) { }
    public record Zoom(int chromosome1, int chromosome2, String unit, int originalIndex,
                       int sumCountsBits, int occupiedCellBits, int percentile5Bits, int percentile95Bits,
                       int binSize, int blockBinCount, int blockColumnCount, List<Block> blocks) {
        public Zoom { blocks = List.copyOf(blocks); }
        public String key() { return chromosome1 + "_" + chromosome2 + "_" + unit + "_" + binSize; }
    }
    public record Matrix(String key, int chromosome1, int chromosome2, List<Zoom> zooms) {
        public Matrix { zooms = List.copyOf(zooms); }
    }
    public record Expected(String type, String unit, int binSize, long valuesPosition,
                           int values, Map<Integer,Long> chromosomeFactorBits) {
        public Expected { chromosomeFactorBits = Collections.unmodifiableMap(new TreeMap<>(chromosomeFactorBits)); }
        public String key() { return type + "_" + unit + "_" + binSize; }
    }
    public record Normalization(String type, int chromosome, String unit, int binSize,
                                long position, int bytes) {
        public String key() { return type + "_" + chromosome + "_" + unit + "_" + binSize; }
    }
    public record BlockCensus(long records, int sparseShortBlocks, int sparseFloatBlocks,
                              int denseShortBlocks, int denseFloatBlocks, long denseMissingCells) { }
    @FunctionalInterface public interface RecordConsumer {
        void accept(int binX, int binY, int countBits) throws IOException;
    }
    private record Entry(String key, long position, int bytes) { }
    private final FileChannel channel;
    private final long size;
    private final Limits limits;
    private final Header header;
    private final List<Matrix> matrices;
    private final Map<String,Zoom> zoomsByKey;
    private final List<Expected> expected;
    private final List<Normalization> normalizations;
    private long metadataEntries;

    public JuicerHic8(Path file, Limits limits) throws IOException {
        this.limits = Objects.requireNonNull(limits);
        if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS) || !file.toAbsolutePath().normalize().toRealPath().equals(file.toAbsolutePath().normalize()))
            throw new IOException("Require a canonical regular .hic file");
        channel = FileChannel.open(file, StandardOpenOption.READ, LinkOption.NOFOLLOW_LINKS);
        try {
            size = channel.size(); if (size > limits.maximumFileBytes()) throw new IOException("Entire .hic file exceeds capacity; no prefix admitted");
            Cursor input = cursor(0, size);
            if (!input.string().equals("HIC") || input.i32() != 8) throw new IOException("Only the explicitly qualified HIC version8 format is supported");
            long footer = input.i64(); span(footer, 8); String genome = input.string();
            int nAttributes = count(input.i32()); var attributes = new LinkedHashMap<String,String>();
            for (int i = 0; i < nAttributes; i++) if (attributes.putIfAbsent(input.string(), input.string()) != null) throw new IOException("Repeated .hic attribute key");
            int nChromosomes = count(input.i32()); if (nChromosomes == 0) throw new IOException("Complete .hic chromosome table is empty");
            var chromosomes = new ArrayList<Chromosome>(); var names = new HashSet<String>();
            for (int i = 0; i < nChromosomes; i++) {
                String name = input.string(); int length = input.i32();
                if (name.isEmpty() || !names.add(name) || length < 0) throw new IOException("Invalid literal .hic chromosome name/length");
                chromosomes.add(new Chromosome(i, name, length));
            }
            List<Integer> bp = resolutions(input), fragments = resolutions(input); var sites = new ArrayList<SiteVector>();
            if (!fragments.isEmpty()) for (int i = 0; i < nChromosomes; i++) {
                int n = vectorCount(input.i32()); sites.add(new SiteVector(i, input.position, n)); input.skip(4L * n);
            }
            if (input.position > footer) throw new IOException(".hic header overlaps its footer");
            header = new Header(genome, attributes, chromosomes, bp, fragments, sites, footer, input.position);
            Cursor tail = cursor(footer, size); int v5Bytes = tail.i32(); if (v5Bytes < 0) throw new IOException("Negative legacy footer length");
            long normalizedPosition = Math.addExact(footer + 4, v5Bytes); span(normalizedPosition, 0);
            int nMatrices = count(tail.i32()); var entries = new ArrayList<Entry>(); var keys = new HashSet<String>();
            for (int i = 0; i < nMatrices; i++) {
                String key = tail.string(); long position = tail.i64(); int bytes = tail.i32(); span(position, bytes);
                if (!keys.add(key) || bytes < 12 || position < header.bodyPosition() || position + bytes > footer) throw new IOException("Invalid/repeated matrix index entry");
                entries.add(new Entry(key, position, bytes));
            }
            var expectations = new ArrayList<Expected>(); readExpected(tail, false, expectations);
            if (tail.position != normalizedPosition) throw new IOException("Complete version5 footer length differs from its declared boundary");
            // Original pre -n ends exactly after the legacy footer. It has no
            // normalization section; a partial section remains an error.
            boolean normalizationSection = normalizedPosition != size;
            if (normalizationSection) { span(normalizedPosition, 8); readExpected(tail, true, expectations); }
            var expectationKeys = new HashSet<String>();
            for (Expected vector : expectations) if (!expectationKeys.add(vector.key())) throw new IOException("Repeated expected-value vector");
            expected = List.copyOf(expectations);
            int nNormalizations = normalizationSection ? count(tail.i32()) : 0; var vectors = new ArrayList<Normalization>(); var vectorKeys = new HashSet<String>();
            for (int i = 0; i < nNormalizations; i++) {
                String type = tail.string(); int chromosome = chromosome(tail.i32()); String unit = unit(tail.string()); int bin = positive(tail.i32()); long position = tail.i64(); int bytes = tail.i32();
                span(position, bytes); if (type.isEmpty() || bytes < 4) throw new IOException("Invalid normalization-vector entry");
                var vector = new Normalization(type, chromosome, unit, bin, position, bytes);
                if (!vectorKeys.add(vector.key())) throw new IOException("Repeated normalization-vector entry"); vectors.add(vector);
            }
            normalizations = List.copyOf(vectors); var matrixList = new ArrayList<Matrix>();
            var zoomIndex = new HashMap<String,Zoom>();
            for (Entry entry : entries) {
                Matrix matrix = readMatrix(entry); matrixList.add(matrix);
                for (Zoom zoom : matrix.zooms()) if (zoomIndex.putIfAbsent(zoom.key(), zoom) != null) throw new IOException("Repeated complete-file matrix zoom");
            }
            matrices = List.copyOf(matrixList); zoomsByKey = Map.copyOf(zoomIndex);
        } catch (IOException | RuntimeException | Error failure) {
            try { channel.close(); } catch (IOException closing) { failure.addSuppressed(closing); } throw failure;
        }
    }
    public Header header() { return header; }
    public List<Matrix> matrices() { return matrices; }
    public List<Expected> expectedValues() { return expected; }
    public List<Normalization> normalizations() { return normalizations; }
    public long bytes() { return size; }

    public int[] readSites(SiteVector vector) throws IOException {
        if (!header.sites().contains(vector)) throw new IOException("Unbound fragment-site vector");
        int[] values = new int[vector.values()]; Cursor input = cursor(vector.position(), vector.position() + 4L * values.length);
        for (int i = 0; i < values.length; i++) { check(); values[i] = input.i32(); }
        return values;
    }
    public long[] readExpectedBits(Expected vector) throws IOException {
        if (!expected.contains(vector)) throw new IOException("Unbound expected-value vector");
        return doubles(vector.valuesPosition(), vector.values(), vector.valuesPosition() + 8L * vector.values());
    }
    public long[] readNormalizationBits(Normalization vector) throws IOException {
        if (!normalizations.contains(vector)) throw new IOException("Unbound normalization vector");
        Cursor input = cursor(vector.position(), vector.position() + vector.bytes()); int n = vectorCount(input.i32());
        if (vector.bytes() != 4L + 8L * n) throw new IOException("Complete normalization-vector size differs");
        return doubles(input.position, n, vector.position() + vector.bytes());
    }
    private long[] doubles(long position, int n, long end) throws IOException {
        long[] data = new long[n]; Cursor input = cursor(position, end);
        for (int i = 0; i < n; i++) { check(); data[i] = input.i64(); } return data;
    }
    private Matrix readMatrix(Entry entry) throws IOException {
        Cursor input = cursor(entry.position(), entry.position() + entry.bytes());
        int first = chromosome(input.i32()), second = chromosome(input.i32());
        if (!entry.key().equals(first + "_" + second) || first > second) throw new IOException("Original matrix key/chromosome correspondence differs");
        int n = count(input.i32()); var zooms = new ArrayList<Zoom>(); var seen = new HashSet<String>();
        for (int i = 0; i < n; i++) {
            String unit = unit(input.string()); int original = input.i32(); int sum = input.i32(), occupied = input.i32(), fifth = input.i32(), ninetyFifth = input.i32();
            int bin = positive(input.i32()), blockBins = positive(input.i32()), blockColumns = positive(input.i32()), count = count(input.i32());
            var blocks = new ArrayList<Block>(); var blockNumbers = new HashSet<Integer>();
            for (int j = 0; j < count; j++) {
                int number = input.i32(); long position = input.i64(); int bytes = input.i32(); span(position, bytes);
                if (number < 0 || !blockNumbers.add(number) || bytes < 1 || bytes > limits.maximumCompressedBlockBytes() || position < header.bodyPosition() || position + bytes > header.footerPosition()) throw new IOException("Invalid complete block index");
                blocks.add(new Block(number, position, bytes));
            }
            var zoom = new Zoom(first, second, unit, original, sum, occupied, fifth, ninetyFifth, bin, blockBins, blockColumns, blocks);
            if (!seen.add(zoom.key())) throw new IOException("Repeated matrix resolution"); zooms.add(zoom);
        }
        if (input.position != entry.position() + entry.bytes()) throw new IOException("Complete matrix metadata size differs");
        return new Matrix(entry.key(), first, second, zooms);
    }
    /** Visit every encoded non-missing record in the supplied complete zoom.
     * Dense NaNs and Short.MIN_VALUE are source codec missing-cell markers;
     * other IEEE/count values reach the consumer unchanged for explicit audit.
     */
    public BlockCensus visitRecords(Zoom zoom, RecordConsumer consumer) throws IOException {
        return visitBlocks(zoom, zoom.blocks(), consumer);
    }

    /** Decode a selection of indexed blocks in caller-supplied order. */
    public BlockCensus visitBlocks(Zoom zoom, List<Block> selected, RecordConsumer consumer) throws IOException {
        Objects.requireNonNull(consumer);
        if (!zoom.equals(zoomsByKey.get(zoom.key()))) throw new IOException("Unbound original matrix zoom");
        if (selected != zoom.blocks()) {
            var available = new HashSet<>(zoom.blocks());
            for (Block block : selected)
                if (!available.remove(block)) throw new IOException("Unbound or repeated matrix block");
        }
        long records = 0, missing = 0; int sparseShort = 0, sparseFloat = 0, denseShort = 0, denseFloat = 0;
        for (Block block : selected) {
            check(); ByteBuffer input = ByteBuffer.wrap(inflate(block)).order(ByteOrder.LITTLE_ENDIAN);
            try {
                int declared = input.getInt(); if (declared < 0 || declared > limits.maximumRecordsPerZoom() - records) throw new IOException("Whole zoom record capacity exceeded");
                int xOffset = input.getInt(), yOffset = input.getInt(); int floating = Byte.toUnsignedInt(input.get()), representation = Byte.toUnsignedInt(input.get());
                if (floating > 1) throw new IOException("Unknown original count representation");
                long emitted = 0;
                if (representation == 1) {
                    if (floating == 0) sparseShort++; else sparseFloat++;
                    int rows = nonnegativeShort(input.getShort());
                    for (int i = 0; i < rows; i++) {
                        int y = Math.addExact(yOffset, nonnegativeShort(input.getShort())), columns = nonnegativeShort(input.getShort());
                        for (int j = 0; j < columns; j++) {
                            check(); int x = Math.addExact(xOffset, nonnegativeShort(input.getShort())); int bits = floating == 1 ? input.getInt() : Float.floatToRawIntBits(input.getShort());
                            if (++emitted > declared) throw new IOException("Sparse block has more records than declared"); consumer.accept(x, y, bits);
                        }
                    }
                } else if (representation == 2) {
                    if (floating == 0) denseShort++; else denseFloat++;
                    int points = input.getInt(), width = nonnegativeShort(input.getShort());
                    if (points < 0 || width == 0) throw new IOException("Invalid dense block shape");
                    int bytesPerPoint = floating == 1 ? 4 : 2;
                    if ((long)points * bytesPerPoint != input.remaining()) throw new IOException("Complete dense cell payload differs");
                    for (int i = 0; i < points; i++) {
                        check(); int raw = floating == 1 ? input.getInt() : input.getShort();
                        if (floating == 0 && raw == Short.MIN_VALUE || floating == 1 && Float.isNaN(Float.intBitsToFloat(raw))) { missing++; continue; }
                        if (++emitted > declared) throw new IOException("Dense block has more non-missing records than declared");
                        consumer.accept(Math.addExact(xOffset, i % width), Math.addExact(yOffset, i / width), floating == 1 ? raw : Float.floatToRawIntBits(raw));
                    }
                } else throw new IOException("Unknown original sparse/dense block representation");
                if (emitted != declared || input.hasRemaining()) throw new IOException("Complete decoded block population/byte count differs"); records += emitted;
            } catch (BufferUnderflowException | ArithmeticException corrupt) { throw new IOException("Truncated or overflowing .hic block", corrupt); }
        }
        return new BlockCensus(records, sparseShort, sparseFloat, denseShort, denseFloat, missing);
    }
    private byte[] inflate(Block block) throws IOException {
        ByteBuffer compressed = ByteBuffer.allocate(block.bytes()); long position = block.position();
        while (compressed.hasRemaining()) { int n = channel.read(compressed, position); if (n < 1) throw new EOFException("Truncated complete .hic block"); position += n; }
        Inflater inflater = new Inflater();
        try {
            inflater.setInput(compressed.array()); var output = new ByteArrayOutputStream(); byte[] buffer = new byte[65536];
            while (!inflater.finished()) {
                check(); int n = inflater.inflate(buffer);
                if (n == 0 && !inflater.finished()) throw new IOException("Incomplete/dictionary-dependent original zlib block");
                if (n > limits.maximumInflatedBlockBytes() - output.size()) throw new IOException("Whole inflated block capacity exceeded"); output.write(buffer, 0, n);
            }
            if (inflater.getRemaining() != 0) throw new IOException("Trailing compressed block bytes"); return output.toByteArray();
        } catch (DataFormatException invalid) { throw new IOException("Invalid original zlib payload", invalid); }
        finally { inflater.end(); }
    }
    private void readExpected(Cursor input, boolean normalized, List<Expected> vectors) throws IOException {
        int count = count(input.i32());
        for (int i = 0; i < count; i++) {
            String type = normalized ? input.string() : "NONE", unit = unit(input.string()); int bin = positive(input.i32()), values = vectorCount(input.i32()); long position = input.position; input.skip(8L * values);
            int factors = count(input.i32()); var factorBits = new TreeMap<Integer,Long>();
            for (int j = 0; j < factors; j++) if (factorBits.putIfAbsent(chromosome(input.i32()), input.i64()) != null) throw new IOException("Repeated expected-value chromosome factor");
            if (type.isEmpty()) throw new IOException("Empty normalization type"); vectors.add(new Expected(type, unit, bin, position, values, factorBits));
        }
    }
    private List<Integer> resolutions(Cursor input) throws IOException {
        int n = count(input.i32()); var result = new ArrayList<Integer>(); var seen = new HashSet<Integer>();
        for (int i = 0; i < n; i++) { int value = positive(input.i32()); if (!seen.add(value)) throw new IOException("Repeated header resolution"); result.add(value); } return result;
    }
    private int count(int value) throws IOException {
        if (value < 0 || value > limits.maximumMetadataEntries() - metadataEntries) throw new IOException("Whole .hic metadata capacity exceeded"); metadataEntries += value; return value;
    }
    private int vectorCount(int value) throws IOException { if (value < 0 || value > limits.maximumVectorValues()) throw new IOException("Whole vector capacity exceeded"); return value; }
    private int chromosome(int index) throws IOException { if (index < 0 || index >= header.chromosomes().size()) throw new IOException("Unknown .hic chromosome index"); return index; }
    private static int positive(int value) throws IOException { if (value < 1) throw new IOException("Positive original grid geometry required"); return value; }
    private static int nonnegativeShort(short value) throws IOException { if (value < 0) throw new IOException("Negative original sparse/dense coordinate count"); return value; }
    private static String unit(String value) throws IOException { if (!value.equals("BP") && !value.equals("FRAG")) throw new IOException("Unknown original distance unit"); return value; }
    private void span(long position, long bytes) throws IOException { if (position < 0 || bytes < 0 || position > size || bytes > size - position) throw new IOException("Original file span escapes complete .hic data"); }
    private Cursor cursor(long start, long end) throws IOException { span(start, end - start); return new Cursor(start, end); }
    private static void check() { if (Thread.currentThread().isInterrupted()) throw new java.util.concurrent.CancellationException("Complete .hic inspection interrupted"); }
    @Override public void close() throws IOException { channel.close(); }
    private final class Cursor {
        long position; final long end; final ByteBuffer buffer = ByteBuffer.allocate(65536);
        Cursor(long position, long end) { this.position = position; this.end = end; buffer.limit(0); }
        int u8() throws IOException {
            if (position >= end) throw new EOFException("Truncated complete .hic structure");
            if (!buffer.hasRemaining()) { buffer.clear(); buffer.limit((int)Math.min(buffer.capacity(), end - position)); if (channel.read(buffer, position) < 1) throw new EOFException("Truncated .hic file"); buffer.flip(); }
            position++; return Byte.toUnsignedInt(buffer.get());
        }
        int i32() throws IOException { return u8() | u8() << 8 | u8() << 16 | u8() << 24; }
        long i64() throws IOException { return Integer.toUnsignedLong(i32()) | (long)i32() << 32; }
        void skip(long bytes) throws IOException { if (bytes < 0 || bytes > end - position) throw new EOFException("Truncated complete vector"); if (bytes <= buffer.remaining()) buffer.position(buffer.position() + (int)bytes); else buffer.limit(0); position += bytes; }
        String string() throws IOException {
            var bytes = new ByteArrayOutputStream(); int next;
            while ((next = u8()) != 0) { if (bytes.size() >= limits.maximumStringBytes()) throw new IOException("Whole original string capacity exceeded"); bytes.write(next); }
            return StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT).decode(ByteBuffer.wrap(bytes.toByteArray())).toString();
        }
    }
}
