/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashMap;
import java.util.Map;

/** Reads the diploid GTC fields required by the original AutoCall postcaller. */
final class ZcallGtcData {
    private final ByteBuffer rawX, rawY, genotypes;
    private final Transform[] transforms;

    ZcallGtcData(Path path, int loci, int groups) throws IOException {
        try (var file = FileChannel.open(path, StandardOpenOption.READ)) {
            ByteBuffer head = read(file, 0, 8);
            if (head.get() != 'g' || head.get() != 't' || head.get() != 'c')
                throw new IOException("Expected an Illumina GTC binary at " + path);
            int version = Byte.toUnsignedInt(head.get());
            if (version < 3 || version > 5) throw new IOException("Unsupported GTC version " + version);
            int entries = head.getInt();
            if (entries < 1 || entries > 65536) throw new IOException("Invalid GTC table-of-contents length");
            ByteBuffer table = read(file, 8, entries * 6);
            var offsets = new HashMap<Integer,Integer>();
            while (table.hasRemaining()) {
                int key = Short.toUnsignedInt(table.getShort());
                if (offsets.put(key, table.getInt()) != null) throw new IOException("Repeated GTC field " + key);
            }
            if (offsets.getOrDefault(1, -1) != loci) throw new IOException("GTC marker count differs from the supplied manifest");
            int start = 8 + 6 * entries;
            rawX = field(file, offsets, start, 1000, loci, 2);
            rawY = field(file, offsets, start, 1001, loci, 2);
            genotypes = field(file, offsets, start, 1002, loci, 1);
            ByteBuffer normal = field(file, offsets, start, 400, groups, 52);
            transforms = new Transform[groups];
            for (int i = 0; i < groups; i++) transforms[i] = new Transform(normal, i * 52 + 4);
        }
    }

    private static ByteBuffer read(FileChannel file, long start, int bytes) throws IOException {
        if (start < 0 || bytes < 0 || start + bytes > file.size())
            throw new IOException("Truncated GTC field at byte " + start);
        ByteBuffer result = ByteBuffer.allocate(bytes).order(ByteOrder.LITTLE_ENDIAN);
        while (result.hasRemaining()) {
            if (file.read(result, start + result.position()) < 0) throw new IOException("Unexpected end of GTC");
        }
        return result.flip();
    }
    private static ByteBuffer field(FileChannel file, Map<Integer,Integer> offsets, int start,
                                    int key, int count, int width) throws IOException {
        Integer signed = offsets.get(key);
        if (signed == null) throw new IOException("Missing required GTC field " + key);
        long offset = Integer.toUnsignedLong(signed);
        long bytes = (long)count * width;
        if (offset < start || read(file, offset, 4).getInt() != count || bytes > Integer.MAX_VALUE)
            throw new IOException("GTC field " + key + " does not match the manifest");
        for (var other : offsets.entrySet()) {
            if (other.getKey() <= 3 || other.getKey() == key) continue;
            long next = Integer.toUnsignedLong(other.getValue());
            if (next >= offset && next < offset + 4 + bytes)
                throw new IOException("Overlapping GTC fields " + key + " and " + other.getKey());
        }
        return read(file, offset + 4, (int)bytes);
    }

    String genotype(int i) throws IOException {
        return switch (Byte.toUnsignedInt(genotypes.get(i))) {
            case 0 -> "NC";
            case 1 -> "AA";
            case 2 -> "AB";
            case 3 -> "BB";
            default -> throw new IOException("Unsupported non-diploid GTC genotype at marker index " + (i + 1));
        };
    }

    record XY(double x, double y) {}
    XY intensity(int i, int group) {
        return transforms[group].apply(Short.toUnsignedInt(rawX.getShort(2*i)), Short.toUnsignedInt(rawY.getShort(2*i)));
    }

    private record Transform(double offsetX, double offsetY, double scaleX, double scaleY,
                             double shear, double cos, double sin) {
        Transform(ByteBuffer data, int p) throws IOException {
            this(data.getFloat(p), data.getFloat(p+4), data.getFloat(p+8), data.getFloat(p+12),
                 data.getFloat(p+16), Math.cos(data.getFloat(p+20)), Math.sin(data.getFloat(p+20)));
            if (!Double.isFinite(offsetX) || !Double.isFinite(offsetY) || !Double.isFinite(shear) ||
                    !Double.isFinite(cos) || !Double.isFinite(scaleX) || !Double.isFinite(scaleY) ||
                    scaleX == 0 || scaleY == 0) throw new IOException("Invalid GTC normalization transform");
        }
        XY apply(double rawX, double rawY) {
            double x = rawX - offsetX;
            double y = rawY - offsetY;
            double rotatedY = -sin*x + cos*y;
            double rotatedX = cos*x + sin*y;
            return new XY(Math.max(0, (rotatedX - shear*rotatedY) / scaleX), Math.max(0, rotatedY / scaleY));
        }
    }
}
