/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TapestriTest {
    @TempDir Path dir;

    @Test void inclusiveCompleteness() {
        assertTrue(TapestriCells.Panel.passes(4,5));
        assertFalse(TapestriCells.Panel.passes(3,5));
        assertFalse(TapestriCells.Panel.passes(0,0));
        assertTrue(TapestriCells.Panel.passes(98,122));
        assertFalse(TapestriCells.Panel.passes(97,122));
    }

    @Test void exactTotalAndWorkingFeatureThresholds() throws IOException {
        var p = new TapestriCells.Panel(3,5);
        p.add(0,new int[]{8,8,8,8,8},0);
        p.add(1,new int[]{2,1,16,15,16},0);
        p.add(2,new int[]{2,20,10,10,8},0);
        assertEquals(2,p.size);
        assertNull(p.candidates[0]);
        assertEquals(100,p.reads);
        assertFalse(p.working(0)); // exactly 2, strict
        assertTrue(p.working(1));
        assertEquals(3,p.covered(1,false));
        assertEquals(4,p.covered(1,true));
        assertEquals(4,p.covered(2,false));
    }

    @Test void rejectInvalidCounts() {
        var p = new TapestriCells.Panel(1,1);
        assertThrows(IOException.class,()->p.add(0,new long[]{-1},0));
        assertThrows(IOException.class,()->p.add(0,new long[]{1L<<32},0));
    }

    @Test void noCandidate() throws IOException {
        var p = new TapestriCells.Panel(1,2);
        p.add(0,new short[]{1,0},0);
        assertFalse(p.working(0));
        assertEquals(0,p.size);
    }

    @Test void limitsAreInclusiveForPassingCalls() {
        var limits = new TapestriVariants.Limits(10,30,20,50,50,1);
        assertFalse(limits.low(1,10,30,20));
        assertFalse(limits.low(0,10,30,0));
        assertTrue(limits.low(1,10,30,19.999));
        assertTrue(limits.low(2,10,29,20));
        assertTrue(limits.low(0,9,30,0));
        assertTrue(limits.low(3,0,0,0));
    }

    @Test void recurrenceBeforeMaskAndAfterCellScreen() {
        var s = new TapestriVariants.Screen(4,3,new TapestriVariants.Limits(10,30,20,50,50,50));
        // Last column is not initially recurrent. Its low-quality entries are not masked.
        byte[] genotypes={1,2,0, 1,1,0, 1,0,1, 0,0,3};
        System.arraycopy(genotypes,0,s.gt,0,genotypes.length);
        for (int j : new int[]{0,1,2,4,11}) s.mask.set(j);
        var stored = new java.util.BitSet();
        stored.set(0); stored.set(1);
        s.screen(stored);
        assertArrayEquals(new boolean[]{true,true,false},s.candidate);
        assertArrayEquals(new int[]{1,2,0},s.bad);
        assertArrayEquals(new int[]{0,1,0},s.differences);
        assertArrayEquals(new boolean[]{true,true,false},s.first);
        assertArrayEquals(new boolean[]{false,true,true,true},s.cells);
        assertArrayEquals(new int[]{2,0,1},s.mutated);
        assertArrayEquals(new boolean[]{true,false,false},s.keep);
        assertArrayEquals(new int[]{1,1,1,0},s.passingRaw);
    }

    @Test void passingMedianUsesOriginalCalls() {
        var s = new TapestriVariants.Screen(2,1,new TapestriVariants.Limits(10,30,20,50,100,50));
        s.gt[0]=1;
        s.gt[1]=2;
        s.mask.set(0);
        s.screen(null);
        assertTrue(s.keep[0]);
        assertEquals(1,s.mutated[0]);
        assertArrayEquals(new int[]{1,1},s.passingRaw);
    }

    @Test void noFirstPassCannotYieldASpuriousCell() {
        var s = new TapestriVariants.Screen(2,1,new TapestriVariants.Limits(10,30,20,50,50,1));
        s.gt[0]=3;
        s.screen(null);
        assertEquals(0,s.cellCount);
        assertEquals(0,s.variantCount);
    }

    @Test void rejectsUnusableFilesWithDiagnostics() throws IOException {
        for (int code : List.of(2,3)) {
            Path input=dir.resolve("input"+code);
            if (code==2) Files.writeString(input,"invalid-HDF5");
            for (String op : List.of("tapestri-cells","tapestri-variants")) {
                var out=dir.resolve(op+code);
                var stream=new PrintStream(new ByteArrayOutputStream());
                assertEquals(code,CloneTrackingCli.run(new String[]{op,"--input",input.toString(),
                        "--out",out.toString()},stream,stream));
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==2 ? "FAIL2" : "SKIP3"));
                try (var paths=Files.list(out)) { assertEquals(3,paths.count()); }
            }
        }
    }
}
