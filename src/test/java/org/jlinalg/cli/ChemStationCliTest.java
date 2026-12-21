/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ChemStationCliTest {
    @TempDir Path dir;

    private static final ChemSignal LINE = new ChemSignal(179, "pA",
            new double[]{0,1,2,3,4}, new double[]{1,4,3,8,5});

    @Test void interpolatedBoundsAndSlopingBaselineUseSeconds() throws IOException {
        var m = ChemStationCli.measure(LINE, .5, 1.5, 1.5, 2.5);
        assertEquals(90, m.area(), 1e-10);
        assertEquals(1, m.time());
        assertEquals(2, m.height());
    }

    @Test void negativePartsOfTraceRemainSigned() throws IOException {
        var m = ChemStationCli.measure(LINE, 0, 4, 4, 4);
        assertEquals(120, m.area(), 1e-9);
        assertEquals(3, m.time());
        assertEquals(4, m.height());
    }

    @Test void refuseOutsideOrUnsupportedIntervals() {
        assertThrows(IOException.class, () -> ChemStationCli.measure(LINE, -.01, 2, 0, 0));
        assertThrows(IOException.class, () -> ChemStationCli.measure(LINE, 2, 4.01, 0, 0));
        assertThrows(IOException.class, () -> ChemStationCli.measure(LINE, 2, 1, 0, 0));
        assertThrows(IOException.class, () -> ChemStationCli.measure(LINE, 0, 1, 0, 0));
    }

    private Path trace() throws IOException {
        ByteBuffer b = ByteBuffer.allocate(0x1800 + 40);
        b.putInt(0, 0x03313739).putInt(0x108, 13).putFloat(0x11e, 240000);
        for (var e : Map.of(0x146,"179",0x15b,"GC DATA FILE",0x9e5,"GC",0x104c,"pA",0x1075,"FID1A").entrySet()) {
            b.put(e.getKey(), (byte)e.getValue().length());
            b.put(e.getKey()+1, e.getValue().getBytes(StandardCharsets.UTF_16LE));
        }
        b.putDouble(0x127c, 1).position(0x1800).order(ByteOrder.LITTLE_ENDIAN);
        for (double value : LINE.values()) b.putDouble(value);
        return Files.write(dir.resolve("fake.ch"), b.array());
    }

    private Path integrate(int expected, String data) throws IOException {
        Path file = Files.writeString(dir.resolve("intervals.tsv"),
                "PEAK\tSTART_MIN\tEND_MIN\tBASE_START_PA\tBASE_END_PA\n" + data);
        Path dest = dir.resolve("audit");
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            int code = ChemStationCli.run(new String[]{"integrate","--signal",trace().toString(),
                    "--windows",file.toString(),"--sample","test","--out",dest.toString()}, stream, stream);
            assertEquals(expected, code, log.toString());
        }
        assertFalse(Files.exists(dest.resolve("work")));
        if (expected != 0) {
            assertFalse(Files.exists(dest.resolve("peaks.tsv")));
            assertFalse(Files.exists(dest.resolve("trace.tsv")));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(expected == 2 ? "FAIL2" : "SKIP3"));
        }
        return dest;
    }

    @Test void measuredPeaksFeedProfiles() throws IOException {
        Path dest = integrate(0, "B\t2\t4\t3\t5\nA\t0\t2\t.\t.\n");
        var rows = Files.readAllLines(dest.resolve("peaks.tsv"));
        assertEquals(3, rows.size());
        assertTrue(rows.get(1).startsWith("test\tA\t120.0\t1.0\t2.0\t"));
        assertTrue(rows.get(2).startsWith("test\tB\t240.0\t3.0\t4.0\t"));
        Path map = Files.writeString(dir.resolve("labels.tsv"),
                "SAMPLE\tPEAK\tTRAIT\tCLASS\tMULTIPLIER\ntest\tA\tC12:0\tSFA\t2\ntest\tB\tC16:0\tSFA\t1\n");
        Path ratios = Files.writeString(dir.resolve("ratio.tsv"),
                "TRAIT\tNUMERATOR\tDENOMINATOR\nC16:0/C12:0\tC16:0\tC12:0\n");
        Path out = dir.resolve("profile");
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(0, ChemStationCli.run(new String[]{"profile","--areas",dest.resolve("peaks.tsv").toString(),
                    "--assignments",map.toString(),"--ratios",ratios.toString(),"--out",out.toString()}, stream, stream),
                    log.toString());
        }
        var lines = Files.readAllLines(out.resolve("profiles.tsv"));
        assertEquals(5, lines.size());
        var observed = new HashMap<String,Double>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t");
            assertEquals("test", fields[0]);
            observed.put(fields[1]+"/"+fields[2], Double.parseDouble(fields[3]));
        }
        assertEquals(Map.of("C12:0/COMPONENT", 50.0, "C16:0/COMPONENT", 50.0,
                "SFA/CLASS", 100.0, "C16:0/C12:0/RATIO", 1.0), observed);
    }

    @Test void overlappingWindowsFail() throws IOException { integrate(2, "A\t0\t2\t.\t.\nB\t1\t4\t.\t.\n"); }
    @Test void emptyWindowsSkip() throws IOException { integrate(3, ""); }
    @Test void refuseOneMissingBaseline() throws IOException { integrate(2, "A\t0\t2\t1\t.\n"); }
    @Test void duplicatePeakFails() throws IOException { integrate(2, "A\t0\t2\t.\t.\nA\t2\t4\t.\t.\n"); }
    @Test void nonpositiveAreaFails() throws IOException { integrate(2, "A\t0\t2\t4\t4\n"); }
}
