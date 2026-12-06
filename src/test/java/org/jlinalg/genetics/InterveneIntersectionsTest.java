/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.StringWriter;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import org.jlinalg.genetics.InterveneIntersections.BedRow;

class InterveneIntersectionsTest {
    private static BedRow row(String chrom, int start, int end, String name) {
        return BedRow.of(chrom, start, end, chrom + "\t" + start + "\t" + end + "\t" + name);
    }
    @Test void broadReferenceCanOverlapDifferentBasesInDifferentSets() throws Exception {
        var wide = row("chr1", 0, 100, "replicated");
        var inputs = List.of(List.of(wide, wide, row("chr1", 200, 210, "A")),
                List.of(row("chr1", 10, 11, "B1"), row("chr1", 12, 13, "B2"), row("chr1", 100, 105, "BC")),
                List.of(row("chr1", 90, 92, "C1"), row("chr1", 100, 103, "C2"), row("chrX", 1, 4, "C")));
        var result = InterveneIntersections.compute(inputs);
        assertArrayEquals(new long[]{0,1,0,1,1,0,0,2}, result.counts());
        var bed = new StringWriter(); result.writeBed(7, bed);
        assertEquals(wide.text()+"\n"+wide.text()+"\n", bed.toString());
    }
    @Test void anchorOrderChangesTheUnitOfCounting() {
        var a = List.of(row("A", 0, 100, "wide"));
        var b = List.of(row("A", 0, 1, "left"), row("A", 99, 100, "right"));
        assertEquals(1, InterveneIntersections.compute(List.of(a,b)).counts()[3]);
        assertEquals(2, InterveneIntersections.compute(List.of(b,a)).counts()[3]);
    }
    @Test void zeroLengthExpandsForOverlapAndKeepsItsSavedCoordinates() throws Exception {
        var at2 = row("chr1",2,2,"two");
        var at10 = row("chr1",10,10,"ten");
        var result = InterveneIntersections.compute(List.of(List.of(at2,at10),
            List.of(row("chr1",2,3,"start"),row("chr1",9,10,"left"),row("chr1",10,11,"right"),row("chr1",11,12,"touch"))));
        assertArrayEquals(new long[]{0,1,0,2},result.counts());
        var out = new StringWriter(); result.writeBed(3,out);
        assertEquals(at2.text()+"\n"+at10.text()+"\n",out.toString());
    }
    @Test void allMasksMatchRepeatedLiteralSourceFilters() throws Exception {
        var random = new Random(20261206);
        var sets = new ArrayList<List<BedRow>>();
        for (int s=0;s<6;s++) {
            var rows = new ArrayList<BedRow>();
            for (int r=0;r<47;r++) {
                int start = 1 + random.nextInt(180);
                rows.add(row("chr"+random.nextInt(3),start,start+random.nextInt(8),"s"+s+"_"+r));
            }
            sets.add(rows);
        }
        var actual = InterveneIntersections.compute(sets);
        for (int mask=1;mask<64;mask++) {
            int first = 0; while ((mask & (32 >> first)) == 0) first++;
            var expected = new ArrayList<BedRow>();
            for (var a : sets.get(first)) {
                boolean keep = true;
                for (int s=0;s<6;s++) if (s!=first) {
                    boolean hit = sets.get(s).stream().anyMatch(b->GenomicIntervals.overlap(a.interval(),b.interval())>0);
                    if (hit != ((mask & (32 >> s)) != 0)) keep = false;
                }
                if (keep) expected.add(a);
            }
            assertEquals(expected.size(),actual.counts()[mask]);
            var saved = new StringWriter(); actual.writeBed(mask,saved);
            assertEquals(expected.stream().map(b->b.text()+"\n").reduce("",String::concat),saved.toString());
        }
    }
}
