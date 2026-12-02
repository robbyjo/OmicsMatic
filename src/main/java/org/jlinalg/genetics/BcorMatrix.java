/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.Closeable;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;

/** Reads the little-endian BCOR v1.1 regional LD format specified by LDstore. */
public final class BcorMatrix implements Closeable {
    public record Variant(long zIndex, String id, String chromosome, long position, String allele1, String allele2) {}

    private static final int PAGE_SIZE = 65536;
    private final RandomAccessFile file;
    private final long samples;
    private final int count;
    private final int width;
    private final long offset;
    private final List<Variant> variants = new ArrayList<>();
    private final LinkedHashMap<Long, byte[]> pages = new LinkedHashMap<>(128, 0.75f, true);

    public BcorMatrix(Path path) throws IOException {
        file = new RandomAccessFile(path.toFile(), "r");
        try {
            byte[] magic = new byte[7];
            file.readFully(magic);
            if (!Arrays.equals(magic, "bcor1.1".getBytes(StandardCharsets.US_ASCII)))
                throw new IOException("Expected BCOR v1.1 magic. Supply an LDstore 2.0 BCOR file.");
            long size = file.length();
            if (integer(8) != size) throw new IOException("BCOR file size differs from its header");
            samples = integer(4);
            long n = integer(4);
            if (samples == 0 || n == 0 || n > Integer.MAX_VALUE)
                throw new IOException("Invalid regional matrix dimensions");
            count = (int)n;
            width = switch ((int)integer(1)) {
                case 0 -> 2;
                case 1 -> 4;
                case 2 -> 8;
                case 3 -> 1;
                default -> throw new IOException("Unknown BCOR compression level");
            };
            offset = integer(8);
            long pairs = n * (n - 1) / 2;
            if (offset < 32 + 24 * n || offset > size || (size - offset) % width != 0 || (size - offset) / width != pairs)
                throw new IOException("BCOR metadata offset or correlation payload size differs from its dimensions");
            for (int i = 0; i < count; i++) variants.add(readVariant());
            if (file.getFilePointer() != offset) throw new IOException("Unexpected bytes after BCOR variant metadata");
        } catch (IOException | RuntimeException failure) {
            file.close();
            throw failure;
        }
    }

    private Variant readVariant() throws IOException {
        long length = integer(4);
        long end = file.getFilePointer() + length;
        if (length < 20 || end > offset) throw new IOException("Invalid BCOR variant block length");
        long index = integer(4);
        String id = field(2, end);
        long position = integer(4);
        String chromosome = field(2, end);
        var variant = new Variant(index, id, chromosome, position, field(4, end), field(4, end));
        if (file.getFilePointer() != end) throw new IOException("BCOR variant block length mismatch");
        return variant;
    }

    private String field(int lengthBytes, long end) throws IOException {
        long length = integer(lengthBytes);
        if (length > end - file.getFilePointer() || length > (1 << 24))
            throw new IOException("Invalid BCOR string length or field exceeds 16 MiB");
        byte[] bytes = new byte[(int)length];
        file.readFully(bytes);
        String value = StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(bytes)).toString();
        if (value.isEmpty() || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("BCOR variant field is empty or contains control characters");
        return value;
    }

    private long integer(int bytes) throws IOException {
        long value = 0;
        for (int i = 0; i < bytes; i++) value |= (long)file.readUnsignedByte() << (8 * i);
        return value;
    }

    public int size() { return count; }
    public int bytesPerCorrelation() { return width; }
    public long samples() { return samples; }
    public Variant variant(int i) { return variants.get(i); }

    public double correlation(int a, int b) throws IOException {
        if (a < 0 || b < 0 || a >= count || b >= count) throw new IndexOutOfBoundsException();
        if (a == b) return 1.0;
        long row = Math.min(a, b);
        long index = row * (2L * count - row - 1) / 2 + Math.max(a, b) - row - 1;
        long relative = width * index;
        long pageNumber = relative / PAGE_SIZE;
        byte[] page = pages.get(pageNumber);
        if (page == null) {
            long start = offset + pageNumber * PAGE_SIZE;
            page = new byte[(int)Math.min(PAGE_SIZE, file.length() - start)];
            file.seek(start);
            file.readFully(page);
            if (pages.size() == 128) pages.remove(pages.keySet().iterator().next());
            pages.put(pageNumber, page);
        }
        int start = (int)(relative % PAGE_SIZE);
        long raw = 0;
        for (int i = 0; i < width; i++) raw |= (long)Byte.toUnsignedInt(page[start + i]) << (8 * i);
        int bits = 8 * width;
        if (raw == (13L << (bits - 4))) return Double.NaN;
        long maximum = 1L << (bits - 1);
        if (Long.compareUnsigned(raw, maximum) > 0) throw new IOException("BCOR correlation is outside [-1, 1]");
        if (raw == maximum) return 1.0;
        return Math.scalb((double)raw, 2 - bits) - 1.0;
    }

    @Override public void close() throws IOException { file.close(); }
}
