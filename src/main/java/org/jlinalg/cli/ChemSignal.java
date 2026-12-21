/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

/**
 * Agilent ChemStation GC/FID channel. Only the format, physical units and trace
 * leave this reader. Version 179 and 181 are file encodings, not software releases.
 *
 * @see <a href="https://rainbow-api.readthedocs.io/en/latest/agilent/ch_fid.html">Header layout</a>
 * @see <a href="https://github.com/openreadout/openreadout/blob/main/docs/provenance/chemstation.md">181 encoding and time axis</a>
 */
record ChemSignal(int version, String units, double[] minutes, double[] values) {
    private static final int HEADER = 0x1800;
    private static final short ABSOLUTE = 0x7fff;

    static ChemSignal read(Path path) throws IOException {
        if (Files.size(path) > Integer.MAX_VALUE - 8L)
            throw new IOException("Channel is too large for an in-memory trace");
        ByteBuffer file = ByteBuffer.wrap(Files.readAllBytes(path));
        if (file.remaining() < HEADER) throw new IOException("Truncated ChemStation channel header");
        int version = switch (file.getInt(0)) {
            case 0x03313739 -> 179; // length byte, ASCII "179"
            case 0x03313831 -> 181;
            default -> throw new IOException("Supply a ChemStation GC/FID .ch channel in format 179 or 181");
        };
        if (!text(file, 0x146).equals(Integer.toString(version)) || file.getInt(0x108) != 13)
            throw new IOException("Inconsistent ChemStation version or data start");

        String units = text(file, 0x104c);
        String channel = text(file, 0x1075).toUpperCase(Locale.ROOT);
        if (!text(file, 0x15b).equals("GC DATA FILE") || !text(file, 0x9e5).equals("GC")
                || !units.equals("pA") || channel.contains("SIG=")
                || !(channel.isEmpty() || channel.startsWith("FID")
                     || channel.equals("FRONT SIGNAL") || channel.equals("BACK SIGNAL")))
            throw new IOException("Select a GC/FID channel measured in pA");

        double start = file.getFloat(0x11a) / 60_000.0;
        double end = file.getFloat(0x11e) / 60_000.0;
        if (!Double.isFinite(start) || !Double.isFinite(end) || end <= start)
            throw new IOException("Expected increasing finite retention times");
        if (file.getDouble(0x1274) != 0.0)
            throw new IOException("Only zero-offset FID channels are supported");
        double scale = file.getDouble(0x127c);
        if (!Double.isFinite(scale) || scale <= 0)
            throw new IOException("Expected a positive finite FID scale");

        // The 0x116 field is not a sample count in these GC files.
        file.position(HEADER);
        double[] values = version == 179 ? doubles(file) : differences(file);
        if (values.length < 2) throw new IOException("Supply a channel with at least two samples");
        double[] minutes = new double[values.length];
        double interval = (end - start) / (values.length - 1);
        for (int i = 0; i < values.length; i++) {
            values[i] *= scale;
            if (!Double.isFinite(values[i])) throw new IOException("Nonfinite FID value at sample " + (i + 1));
            minutes[i] = i == values.length - 1 ? end : start + interval * i;
        }
        return new ChemSignal(version, units, minutes, values);
    }

    private static String text(ByteBuffer file, int offset) {
        int size = Byte.toUnsignedInt(file.get(offset)) * 2;
        return new String(file.array(), offset + 1, size, StandardCharsets.UTF_16LE);
    }

    private static double[] doubles(ByteBuffer file) throws IOException {
        if (file.remaining() % 8 != 0) throw new IOException("Truncated version 179 sample");
        double[] values = new double[file.remaining() / 8];
        file.order(ByteOrder.LITTLE_ENDIAN).asDoubleBuffer().get(values);
        return values;
    }

    private static double[] differences(ByteBuffer file) throws IOException {
        if (file.remaining() < 2 || file.remaining() % 2 != 0 || file.getShort(file.limit() - 2) != 0)
            throw new IOException("Truncated version 181 channel or missing final zero word");
        // A zero word inside the stream is a valid second difference.
        file.limit(file.limit() - 2);
        if (!file.hasRemaining() || file.getShort(HEADER) != ABSOLUTE)
            throw new IOException("Version 181 must begin with an absolute sample");
        int count = 0;
        for (int pos = HEADER; pos < file.limit(); count++) {
            int length = file.getShort(pos) == ABSOLUTE ? 8 : 2;
            if (file.limit() - pos < length) throw new IOException("Truncated version 181 absolute sample");
            pos += length;
        }
        double[] values = new double[count];
        long level = 0, delta = 0;
        for (int i = 0; i < count; i++) {
            short word = file.getShort();
            if (word == ABSOLUTE) {
                // Signed 48-bit big-endian sample, followed by a fresh difference series.
                level = ((long) file.getInt() << 16) | Short.toUnsignedLong(file.getShort());
                delta = 0;
            } else {
                delta += word;
                try {
                    level = Math.addExact(level, delta);
                } catch (ArithmeticException overflow) {
                    throw new IOException("Version 181 sample overflow at " + (i + 1), overflow);
                }
            }
            values[i] = level;
        }
        return values;
    }
}
