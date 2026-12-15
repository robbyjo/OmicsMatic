/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.github.luben.zstd.Zstd;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import java.util.zip.DeflaterOutputStream;

/** BGEN Layout 2 with embedded sample IDs and diploid, biallelic, unphased probabilities. */
final class BgenLayout2 {
    record Variant(
            String id, String rsid, String chrom, long position, String first, String second) {}

    interface Fill {
        void fill(int index, Block block) throws IOException;
    }

    private BgenLayout2() {}

    static final class Block {
        final byte[] raw;
        final int n, bits;
        final long scale;
        final boolean simplex;
        int index, missing;
        long packedBit;

        Block(int n, int bits, boolean simplex) {
            this.n = n;
            this.bits = bits;
            this.simplex = simplex;
            scale = (1L << bits) - 1;
            raw = new byte[Math.toIntExact(10L + n + (2L * bits * n + 7) / 8)];
            for (int i = 0; i < 4; i++) raw[i] = (byte) (n >>> (8 * i));
            raw[4] = 2;
            raw[6] = raw[7] = 2;
            Arrays.fill(raw, 8, 8 + n, (byte) 2);
            raw[9 + n] = (byte) bits;
            packedBit = 8L * (10L + n);
        }

        void add(double p11, double p12, double p22) throws IOException {
            if (index >= n) throw new IOException("Too many samples in BGEN probability block");
            double sum = p11 + p12 + p22;
            if (Double.isNaN(p11) && Double.isNaN(p12) && Double.isNaN(p22)) {
                raw[8 + index] |= (byte) 128;
                missing++;
                packedBit += 2L * bits;
            } else {
                if (!Double.isFinite(sum)
                        || p11 < 0
                        || p11 > 1
                        || p12 < 0
                        || p12 > 1
                        || p22 < 0
                        || p22 > 1
                        || Math.abs(sum - 1) > 1e-7)
                    throw new IOException(
                            "Invalid probability triplet at sample "
                                    + (index + 1)
                                    + ". Supply three finite numbers in [0,1] summing to one, or"
                                    + " three NA values");
                long a, b;
                if (simplex) {
                    double[] scaled = {p11 / sum * scale, p12 / sum * scale, p22 / sum * scale};
                    long[] grid = {(long) scaled[0], (long) scaled[1], (long) scaled[2]};
                    long remainder = scale - grid[0] - grid[1] - grid[2];
                    if (remainder < 0 || remainder > 3)
                        throw new IOException("Invalid probability simplex");
                    for (int i = 0; i < remainder; i++) {
                        int largest = 0;
                        for (int j = 1; j < 3; j++)
                            if (scaled[j] - grid[j] > scaled[largest] - grid[largest]) largest = j;
                        grid[largest]++;
                    }
                    a = grid[0];
                    b = grid[1];
                } else {
                    a = Math.round(p11 * scale);
                    b = Math.round(p12 * scale);
                    if (a + b > scale)
                        throw new IOException(
                                "Independent rounding at sample "
                                        + (index + 1)
                                        + " makes the implied third probability negative. Use"
                                        + " --quantization simplex");
                }
                pack(a);
                pack(b);
            }
            index++;
        }

        private void pack(long value) {
            int remaining = bits;
            while (remaining > 0) {
                int shift = (int) (packedBit & 7);
                int take = Math.min(remaining, 8 - shift);
                raw[(int) (packedBit >>> 3)] |= (byte) ((value & ((1L << take) - 1)) << shift);
                value >>>= take;
                packedBit += take;
                remaining -= take;
            }
        }
    }

    static void createIndexTables(Connection db) throws SQLException {
        try (var sql = db.createStatement()) {
            sql.execute(
                    "CREATE TABLE Metadata (filename TEXT NOT NULL,file_size INT NOT"
                        + " NULL,last_write_time INT NOT NULL,first_1000_bytes BLOB NOT"
                        + " NULL,index_creation_time INT NOT NULL)");
            sql.execute(
                    "CREATE TABLE Variant (chromosome TEXT NOT NULL,position INT NOT NULL,rsid"
                        + " TEXT NOT NULL,number_of_alleles INT NOT NULL,allele1 TEXT NOT"
                        + " NULL,allele2 TEXT,file_start_position INT NOT NULL,size_in_bytes"
                        + " INT NOT NULL,PRIMARY"
                        + " KEY(chromosome,position,rsid,allele1,allele2,file_start_position))"
                        + " WITHOUT ROWID");
            for (String[] spec :
                    new String[][] {
                        {"chrom", "chromosome"}, {"pos", "position"}, {"rsid", "rsid"}
                    })
                sql.execute("CREATE INDEX " + spec[0] + "_index ON Variant(" + spec[1] + ")");
        }
    }

    static long write(
            Path output,
            List<String> samples,
            List<Variant> variants,
            String metadata,
            int bits,
            String compression,
            boolean simplex,
            Fill fill)
            throws Exception {
        int code =
                switch (compression) {
                    case "none" -> 0;
                    case "zlib" -> 1;
                    case "zstd" -> 2;
                    default -> throw new IOException("--compression must be none, zlib or zstd");
                };
        if (bits < 1 || bits > 32 || samples.isEmpty() || variants.isEmpty())
            throw new IOException(
                    "Supply 1–32 probability bits, a nonempty sample axis and at least one"
                        + " variant");
        // The executable JAR combines JDBC providers, so register SQLite explicitly.
        Class.forName("org.sqlite.JDBC");
        long missing = 0;
        try (var file = new RandomAccessFile(output.toFile(), "rw");
                var db =
                        DriverManager.getConnection(
                                "jdbc:sqlite:" + output.toAbsolutePath() + ".bgi")) {
            db.setAutoCommit(false);
            createIndexTables(db);
            byte[] free = metadata.getBytes(StandardCharsets.UTF_8);
            long header = 20L + free.length, sampleBlock = 8;
            for (String s : samples) sampleBlock += 2L + shortUtf8(s).length;
            u32(file, header + sampleBlock);
            u32(file, header);
            u32(file, variants.size());
            u32(file, samples.size());
            file.writeBytes("bgen");
            file.write(free);
            u32(file, 0x80000008L + code);
            u32(file, sampleBlock);
            u32(file, samples.size());
            for (String s : samples) string16(file, s);
            try (var row = db.prepareStatement("INSERT INTO Variant VALUES(?,?,?,?,?,?,?,?)")) {
                for (int j = 0; j < variants.size(); j++) {
                    Variant v = variants.get(j);
                    long offset = file.getFilePointer();
                    string16(file, v.id);
                    string16(file, v.rsid);
                    string16(file, v.chrom);
                    u32(file, v.position);
                    u16(file, 2);
                    string32(file, v.first);
                    string32(file, v.second);
                    var block = new Block(samples.size(), bits, simplex);
                    fill.fill(j, block);
                    if (block.index != samples.size())
                        throw new IOException("Incomplete sample axis for " + v.id);
                    missing += block.missing;
                    byte[] encoded = compress(block.raw, code);
                    u32(file, encoded.length + (code == 0 ? 0L : 4L));
                    if (code != 0) u32(file, block.raw.length);
                    file.write(encoded);
                    row.setString(1, v.chrom);
                    row.setLong(2, v.position);
                    row.setString(3, v.rsid);
                    row.setInt(4, 2);
                    row.setString(5, v.first);
                    row.setString(6, v.second);
                    row.setLong(7, offset);
                    row.setLong(8, file.getFilePointer() - offset);
                    row.executeUpdate();
                }
            }
            db.commit();
        }
        return missing;
    }

    private static byte[] compress(byte[] raw, int code) throws IOException {
        if (code == 0) return raw;
        if (code == 2) return Zstd.compress(raw);
        var bytes = new ByteArrayOutputStream();
        try (var deflater = new DeflaterOutputStream(bytes)) {
            deflater.write(raw);
        }
        return bytes.toByteArray();
    }

    private static byte[] shortUtf8(String s) throws IOException {
        byte[] bytes = s.getBytes(StandardCharsets.UTF_8);
        if (bytes.length > 65535)
            throw new IOException("BGEN short string exceeds 65,535 UTF-8 bytes");
        return bytes;
    }

    private static void string16(DataOutput out, String s) throws IOException {
        byte[] b = shortUtf8(s);
        u16(out, b.length);
        out.write(b);
    }

    private static void string32(DataOutput out, String s) throws IOException {
        byte[] b = s.getBytes(StandardCharsets.UTF_8);
        u32(out, b.length);
        out.write(b);
    }

    private static void u16(DataOutput out, int v) throws IOException {
        out.writeShort(Short.reverseBytes((short) v));
    }

    private static void u32(DataOutput out, long v) throws IOException {
        if (v < 0 || v > 0xffffffffL)
            throw new IOException("Value exceeds unsigned BGEN layout field: " + v);
        out.writeInt(Integer.reverseBytes((int) v));
    }
}
