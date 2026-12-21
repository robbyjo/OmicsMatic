/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ChemSignalTest {
    @TempDir Path directory;
    private static final int HEADER = 0x1800;

    private static void text(ByteBuffer file, int offset, String s) {
        file.put(offset, (byte) s.length());
        file.put(offset + 1, s.getBytes(StandardCharsets.UTF_16LE));
    }

    private static ByteBuffer header(int version) {
        ByteBuffer b = ByteBuffer.allocate(HEADER + 100);
        String v = Integer.toString(version);
        b.put((byte) 3).put(v.getBytes(StandardCharsets.US_ASCII));
        b.putInt(0x108, 13);
        b.putInt(0x116, 68); // Not the number of samples
        b.putFloat(0x11a, -75).putFloat(0x11e, 325);
        text(b, 0x146, v);
        text(b, 0x15b, "GC DATA FILE");
        text(b, 0x9e5, "GC");
        text(b, 0x104c, "pA");
        if (version == 179) text(b, 0x1075, "FID1A, Front Signal");
        b.putDouble(0x127c, 0.125);
        return b.position(HEADER);
    }

    private static ByteBuffer trace179() {
        return header(179).order(ByteOrder.LITTLE_ENDIAN).putDouble(5.5).putDouble(-1).putDouble(8)
                .order(ByteOrder.BIG_ENDIAN);
    }

    private ChemSignal read(ByteBuffer file) throws IOException {
        Path path = directory.resolve("channel.ch");
        Files.write(path, java.util.Arrays.copyOf(file.array(), file.position()));
        return ChemSignal.read(path);
    }

    @Test void readsLittleEndianDoublesAboveAndBelowZeroOnAnInclusiveTimeAxis() throws IOException {
        var signal = read(trace179());
        assertEquals(179, signal.version());
        assertEquals("pA", signal.units());
        assertArrayEquals(new double[]{0.6875, -0.125, 1}, signal.values());
        assertArrayEquals(new double[]{-75.0/60000, 125.0/60000, 325.0/60000}, signal.minutes(), 1e-16);
    }

    @Test void readsAbsoluteEscapesAndResetsSecondDifferences() throws IOException {
        ByteBuffer b = header(181);
        b.putShort((short) 0x7fff).putInt(1).putShort((short) 0xfffe); // 131070
        b.putShort((short) 2).putShort((short) 0).putShort((short) -3);
        b.putShort((short) 0x7fff).putInt(-1).putShort((short) 0xfffe); // -2
        b.putShort((short) 1).putShort(Short.MIN_VALUE);
        b.putShort((short) 0); // only this final zero is dropped
        var signal = read(b);
        assertEquals(181, signal.version());
        assertArrayEquals(new double[]{131070.0/8, 131072.0/8, 131074.0/8, 131073.0/8,
                -2.0/8, -1.0/8, -32768.0/8}, signal.values());
        assertEquals(7, signal.minutes().length);
        assertEquals(-75.0/60000, signal.minutes()[0]);
        assertEquals(325.0/60000, signal.minutes()[6]);
    }

    @Test void retainsAnAbsoluteSampleWhoseLowWordIsZero() throws IOException {
        ByteBuffer b = header(181);
        b.putLong(0x7fff00000000970cL).putLong(0x7fff000000010000L).putShort((short) 0);
        assertArrayEquals(new double[]{0x970c / 8.0, 8192}, read(b).values());
    }

    @Test void rejectsUnknownVersionsHeaderMismatchAndWrongDetectors() {
        assertThrows(IOException.class, () -> read(header(130)));
        assertThrows(IOException.class, () -> read(trace179().putInt(0x108, 3)));
        for (int offset : new int[]{0x146, 0x15b, 0x9e5, 0x104c, 0x1075}) {
            var b = trace179();
            text(b, offset, "DAD1A, Sig=210");
            assertThrows(IOException.class, () -> read(b));
        }
        var b = trace179();
        text(b, 0x104c, "25 uV");
        assertThrows(IOException.class, () -> read(b));
    }

    @Test void rejectsShortHeaderPartialSamplesAndUndersizedSignals() {
        assertThrows(IOException.class, () -> read(header(179).position(HEADER - 1)));
        assertThrows(IOException.class, () -> read(header(179)));
        assertThrows(IOException.class, () -> read(header(179).putDouble(0)));
        assertThrows(IOException.class, () -> read(trace179().put((byte) 1)));
        assertThrows(IOException.class, () -> read(header(181).putShort((short) 0)));
        assertThrows(IOException.class, () -> read(header(181).putLong(0x7fff000000000001L).putShort((short) 0)));
    }

    @Test void rejectsInvalidTimesScaleOffsetAndOverflow() {
        for (float end : new float[]{-100, -75, Float.NaN, Float.POSITIVE_INFINITY})
            assertThrows(IOException.class, () -> read(trace179().putFloat(0x11e, end)));
        assertThrows(IOException.class, () -> read(trace179().putFloat(0x11a, Float.NEGATIVE_INFINITY)));
        for (double factor : new double[]{0, -1, Double.NaN, Double.POSITIVE_INFINITY, Double.MAX_VALUE})
            assertThrows(IOException.class, () -> read(trace179().putDouble(0x127c, factor)));
        assertThrows(IOException.class, () -> read(trace179().putDouble(0x1274, 1)));
        assertThrows(IOException.class, () -> read(trace179().order(ByteOrder.LITTLE_ENDIAN).putDouble(Double.NaN)));
    }

    @Test void rejectsTruncatedEscapesMissingTerminatorOrUnanchoredDifferences() {
        assertThrows(IOException.class, () -> read(header(181).putLong(0x7fff000000000001L)
                .putShort((short) 0x7fff).putInt(0).putShort((short) 0)));
        assertThrows(IOException.class, () -> read(header(181).putLong(0x7fff000000000001L)
                .putShort((short) 1).put((byte) 0)));
        assertThrows(IOException.class, () -> read(header(181).putLong(0x7fff000000000001L)
                .putShort((short) 1)));
        assertThrows(IOException.class, () -> read(header(181).putShort((short) 1)
                .putShort((short) 1).putShort((short) 0)));
    }
}
