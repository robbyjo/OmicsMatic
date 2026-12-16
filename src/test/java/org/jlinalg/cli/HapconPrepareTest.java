/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class HapconPrepareTest {
    @TempDir Path dir;

    @Test void samtoolsSkipsIndelsAndMappingQualityAndDecodesReferenceMatches() throws Exception {
        assertArrayEquals(new int[]{1, 2, 1, 0}, HapconPileup.counts("^A.,a+2ttg-2AC$*",'C',5,false));
        assertArrayEquals(new int[]{3, 1, 1, 0}, HapconPileup.counts("^A.,a+2ttg-2AC$*",'C',5,true));
        assertArrayEquals(new int[]{0,0,0,0},HapconPileup.counts("n*#<>",'N',5,false));
    }
    @Test void malformedPileupsProvideDiagnostics() {
        assertThrows(IOException.class,()->HapconPileup.counts("t+3ac",'T',1,false));
        assertThrows(IOException.class,()->HapconPileup.counts(".^",'T',1,false));
        assertThrows(IOException.class,()->HapconPileup.counts(".,",'A',1,false));
        assertThrows(IOException.class,()->HapconPileup.counts("?,",'A',2,false));
    }
    @Test void copyingAndContaminantSelectionsUseSeparatePopulations() throws Exception {
        Path f=dir.resolve("meta.tsv");
        Files.writeString(f,"sample\tpop\tsuper_pop\nA\tCEU\tEUR\nB\tYRI\tAFR\nC\tCHB\tEAS\n");
        String[] samples={"A","B","C"};
        var panel=HapconPrepare.populations(samples,f,"AFR","AFR",1);
        assertArrayEquals(new int[]{0,1},panel.copying().stream().toArray());
        assertArrayEquals(new int[]{2,3},panel.contaminating().stream().toArray());
        assertEquals(6,HapconPrepare.populations(samples,f,"NONE","ALL",3).copying().cardinality());
        assertThrows(IOException.class,()->HapconPrepare.populations(new String[]{"C","B","A"},f,"NONE","ALL",3));
        assertThrows(IOException.class,()->HapconPrepare.populations(samples,f,"NONE","UNKNOWN",3));
    }
}
