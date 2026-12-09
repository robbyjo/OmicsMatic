/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class ClassicGermlineOriginalTest {
    @TempDir Path dir;

    @Test void releaseUsesExitOneAndRequiresCompleteLog() throws Exception {
        Path log = Files.writeString(dir.resolve("segments.log"), "Welcome to GERMLINE\nTotal IBD segments:  5\nTotal runtime (sec): 0\n");
        assertEquals(5, ClassicGermlineOriginal.completed(1, log));
        assertThrows(IOException.class, () -> ClassicGermlineOriginal.completed(0, log));
        Files.writeString(log, "Welcome to GERMLINE\nTotal IBD segments:  5\n");
        assertThrows(IOException.class, () -> ClassicGermlineOriginal.completed(1, log));
    }

    @Test void preservesBothFamilyIdentifiersUnitsAndFlags() throws Exception {
        Path raw = Files.writeString(dir.resolve("raw"), "F1 p1\tF2 p1\t22\t100 400\trs1 rs2\t10\t2.300\tcM\t1\t0\t1\n"
                + "F1 p1\tF3 p2\t22\t200 300\trs2 rs3\t9\t0.100\tMB\t3\t1\t0\n");
        Path table = dir.resolve("out.tsv");
        assertArrayEquals(new long[]{2, 1}, ClassicGermlineOriginal.normalize(raw, table));
        var lines = Files.readAllLines(table);
        assertEquals(ClassicGermlineOriginal.HEADER, lines.get(0));
        assertEquals("F1\tp1\tF2\tp1\t22\t100\t400\trs1\trs2\t10\t2.300\tcM\t1\t0\t1", lines.get(1));
        Files.writeString(raw, "F1 p1 F2 p1 22 100 400 rs1 rs2 10 NaN cM 1 0 1\n");
        assertThrows(IOException.class, () -> ClassicGermlineOriginal.normalize(raw, table));
    }

    @Test void canonicalizesFixedWidthPedWithoutChangingPhase() throws Exception {
        Path ped = Files.writeString(dir.resolve("raw.ped"), "F   I\t0   0 0   -9   A G\tG A\r\n");
        Path target = dir.resolve("canonical.ped");
        ClassicGermlineOriginal.writeCanonicalPed(ped, target);
        assertEquals("F I 0 0 0 -9 A G G A\n", Files.readString(target));
    }

    @Test void missingRuntimeGivesActionableSkip() throws Exception {
        Path input = Files.writeString(dir.resolve("panel"), "input placeholder\n");
        Path dest = dir.resolve("skipped");
        String[] args = {"--ped", input.toString(), "--map", input.toString(), "--out", dest.toString(),
                "--germline", dir.resolve("missing-germline").toString()};
        assertEquals(3, ClassicGermlineOriginal.run(args, System.out, System.err));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("install_original.py"));
        assertFalse(Files.exists(dest.resolve("segments.tsv")));
    }
}
