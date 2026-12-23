/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.jlinalg.cli.GwasLiftoverIndex.Projection;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GwasLiftoverBlockTest {
    @TempDir Path tmp;
    private GwasLiftoverIndex index;

    @BeforeEach void buildIndex() throws IOException {
        index = new GwasLiftoverIndex(Files.writeString(tmp.resolve("blocks.chain"), """
                chain 100 chr1 100 + 10 24 chrA 200 + 20 35 1
                6 3 4
                5

                chain 200 chr2 100 + 10 24 chrB 200 - 20 35 2
                6 3 4
                5

                chain 20 chr3 100 + 0 40 chrA 200 + 0 40 3
                40

                chain 80 chr3 100 + 10 15 chrB 200 + 50 55 4
                5

                chain 90 chr3 100 + 10 15 chrB 200 + 50 55 5
                5

                chain 100 chr4 100 + 0 8 chrB 200 + 0 8 6
                4 0 0
                4
                """));
    }

    @Test void clipsSingleBlockAtEitherEnd() {
        assertEquals(List.of(new Projection("chrA",20,22,false,1,10,12)), index.project("chr1",8,12));
        assertEquals(List.of(new Projection("chrA",33,35,false,1,22,24)), index.project("chr1",22,28));
    }

    @Test void mapsEachSideOfAGapIndependently() {
        assertEquals(List.of(new Projection("chrA",23,26,false,1,13,16),
                             new Projection("chrA",30,32,false,1,19,21)), index.project("chr1",13,21));
        assertTrue(index.project("chr1",16,19).isEmpty());
    }

    @Test void reverseStrandUsesExclusiveTargetEndAfterClipping() {
        assertEquals(List.of(new Projection("chrB",175,178,true,2,12,15)), index.project("chr2",12,15));
        assertEquals(List.of(new Projection("chrB",174,177,true,2,13,16),
                             new Projection("chrB",168,170,true,2,19,21)), index.project("chr2",13,21));
    }

    @Test void preservesRepeatedDestinationsAndEarlierLongOverlaps() {
        assertEquals(List.of(new Projection("chrA",12,17,false,3,12,17),
                             new Projection("chrB",52,55,false,4,12,15),
                             new Projection("chrB",52,55,false,5,12,15)), index.project("chr3",12,17));
        assertEquals(List.of(new Projection("chrA",15,16,false,3,15,16)), index.project("chr3",15,16));
        assertEquals(List.of(5L,4L,3L), index.lookup("chr3",12,"+").stream()
                .map(GwasLiftoverIndex.Hit::chain).toList());
    }

    @Test void adjacentBlocksRemainSeparate() {
        assertEquals(List.of(new Projection("chrB",3,4,false,6,3,4),
                             new Projection("chrB",4,5,false,6,4,5)), index.project("chr4",3,5));
    }

    @Test void excludesTouchingEmptyAndUnknownIntervals() {
        assertTrue(index.project("chr1",0,10).isEmpty());
        assertTrue(index.project("chr1",24,25).isEmpty());
        assertTrue(index.project("chr1",12,12).isEmpty());
        assertTrue(index.project("1",10,16).isEmpty());
        assertThrows(IllegalArgumentException.class, () -> index.project("chr1",11,10));
        assertThrows(IllegalArgumentException.class, () -> index.project("chr1",-1,10));
    }

    @Test void everyIncludedBaseAgreesWithPointLookupOnBothStrands() {
        for (String chrom : List.of("chr1","chr2","chr3","chr4")) {
            for (int pos = 0; pos < 41; pos++) {
                var hits = index.lookup(chrom,pos,"+");
                var blocks = index.project(chrom,pos,pos+1);
                assertEquals(hits.size(), blocks.size());
                for (var hit : hits) assertTrue(blocks.contains(new Projection(hit.chrom(),hit.position(),
                        hit.position()+1,hit.strand().equals("-"),hit.chain(),pos,pos+1)));
            }
        }
    }
}
