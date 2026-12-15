/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.sql.*;
import java.util.*;

/** BGEN framing only. Preserve probability blocks, phase and missingness bits unchanged. */
final class BgenixIndex implements Closeable {
    record Variant(String chrom, long pos, String rsid, int count, String first, String second,
                   long start, long size) {
        void insert(PreparedStatement row) throws SQLException {
            row.setString(1, chrom);
            row.setLong(2, pos);
            row.setString(3, rsid);
            row.setInt(4, count);
            row.setString(5, first);
            row.setString(6, second);
            row.setLong(7, start);
            row.setLong(8, size);
            row.executeUpdate();
        }
    }

    final long length, begin, samples, variants;
    final int layout, compression;
    private final FileChannel channel;
    private final ByteBuffer buf = ByteBuffer.allocate(65536).order(ByteOrder.LITTLE_ENDIAN);
    private long base;

    BgenixIndex(Path file) throws IOException {
        channel = FileChannel.open(file);
        try {
            length = channel.size();
            buf.limit(0);
            begin = 4 + u32();
            long header = u32();
            variants = u32();
            samples = u32();
            long magic = u32();
            if (header < 20 || 4 + header > begin || begin > length
                    || (magic != 0x6e656762 && magic != 0))
                throw new IOException("Invalid BGEN header, magic or variant offset");
            seek(header);
            long flags = u32();
            layout = (int)(flags >>> 2) & 15;
            compression = (int)flags & 3;
            if ((layout != 1 && layout != 2) || compression == 3
                    || (layout == 1 && compression == 2) || (flags & 0x7fffffc0L) != 0)
                throw new IOException("Expected BGEN layout 1 or 2 with supported flags");
            if ((flags & 0x80000000L) != 0) {
                long end = cursor() + u32();
                if (end > begin || samples != u32()) throw new IOException("Invalid BGEN sample block");
                for (long i = 0; i < samples; i++) {
                    int size = u16();
                    seek(cursor() + size);
                    if (cursor() > end) throw new IOException("Sample identifier exceeds BGEN sample block");
                }
                if (cursor() != end) throw new IOException("Wrong sample block length");
            }
            seek(begin);
        } catch (IOException | RuntimeException e) {
            channel.close();
            throw e;
        }
    }

    private long cursor() { return base + buf.position(); }

    private void seek(long at) throws IOException {
        if (at < 0 || at > length) throw new IOException("BGEN block exceeds file length at " + at);
        if (at >= base && at - base <= buf.limit()) buf.position((int)(at - base));
        else {
            base = at;
            buf.clear().limit(0);
        }
    }

    private void need(int n) throws IOException {
        if (buf.remaining() >= n) return;
        base = cursor();
        buf.compact();
        while (buf.position() < n)
            if (channel.read(buf, base + buf.position()) < 0) throw new EOFException("Truncated BGEN at " + base);
        buf.flip();
    }

    private int u16() throws IOException { need(2); return Short.toUnsignedInt(buf.getShort()); }
    private long u32() throws IOException { need(4); return Integer.toUnsignedLong(buf.getInt()); }

    private String text(long n) throws IOException {
        if (n > 16 * 1024 * 1024 || n > length - cursor())
            throw new IOException("Truncated or oversized BGEN identifying field (16 MiB limit)");
        byte[] bytes = new byte[(int)n];
        for (int i = 0; i < bytes.length;) {
            need(1);
            int take = Math.min(buf.remaining(), bytes.length - i);
            buf.get(bytes, i, take);
            i += take;
        }
        return StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(bytes)).toString();
    }

    Variant at(long offset) throws IOException {
        if (offset < begin || offset >= length) throw new IOException("Invalid BGEN variant offset " + offset);
        seek(offset);
        if (layout == 1 && u32() != samples) throw new IOException("Inconsistent layout 1 sample count");
        int idLength = u16();
        seek(cursor() + idLength);
        String rsid = text(u16()), chrom = text(u16());
        long pos = u32();
        int k = layout == 1 ? 2 : u16();
        if (k < 2) throw new IOException("Fewer than two alleles in BGEN variant at " + offset);
        String a = text(u32()), b = text(u32());
        for (int i = 2; i < k; ++i) {
            long len = u32();
            seek(cursor() + len);
        }
        long bytes = layout == 1 && compression == 0 ? 6 * samples : u32();
        if (layout == 2 && (compression != 0 ? bytes <= 4 : bytes < 10 + samples))
            throw new IOException("Short probability block at " + offset);
        seek(cursor() + bytes);
        return new Variant(chrom, pos, rsid, k, a, b, offset, cursor() - offset);
    }

    void copy(long start, long n, FileChannel target) throws IOException {
        while (n > 0) {
            long written = channel.transferTo(start, n, target);
            if (written == 0) throw new IOException("Unable to copy BGEN bytes at " + start);
            n -= written;
            start += written;
        }
    }

    private byte[] prefix() throws IOException {
        var bytes = ByteBuffer.allocate((int)Math.min(length, 1000));
        while (bytes.hasRemaining())
            if (channel.read(bytes, bytes.position()) < 0) throw new EOFException("Short BGEN header");
        return bytes.array();
    }

    void build(Connection db, String filename, long modified) throws Exception {
        db.setAutoCommit(false);
        BgenLayout2.createIndexTables(db);
        try (var meta = db.prepareStatement("INSERT INTO Metadata VALUES(?,?,?,?,datetime('now'))");
                var row = db.prepareStatement("INSERT INTO Variant VALUES(?,?,?,?,?,?,?,?)")) {
            meta.setString(1, filename);
            meta.setLong(2, length);
            meta.setLong(3, modified);
            meta.setBytes(4, prefix());
            meta.executeUpdate();
            long offset = begin;
            for (long i = 0; i < variants; ++i) {
                Variant v = at(offset);
                v.insert(row);
                offset += v.size();
            }
            if (offset != length) throw new IOException("Extra bytes after declared BGEN variant count");
        }
        db.commit();
    }

    void validate(Connection db, List<String> warnings) throws Exception {
        try (var st = db.createStatement();
                var r = st.executeQuery("SELECT file_size,first_1000_bytes FROM Metadata")) {
            if (!r.next()) {
                warnings.add("Empty BGI Metadata. Only selected records can be checked. Rebuild with bgenix index.");
                return;
            }
            if (r.getLong(1) != length || !Arrays.equals(prefix(), r.getBytes(2)) || r.next())
                throw new IOException("BGI metadata differs from BGEN. Rebuild with bgenix index");
        }
    }

    public void close() throws IOException { channel.close(); }
}
