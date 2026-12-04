/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PopscleCliTest {
    @TempDir Path root;
    private static final String HEADER="BARCODE\tDROPLET.TYPE\tSNG.BEST.GUESS\tNUM.SNPS\tNUM.READS\tBEST.LLK\tBEST.POSTERIOR\tSNG.POSTERIOR\n";
    @Test void inclusiveRnaCutoffAndDuplicateChecks() throws Exception {
        Path p=root.resolve("counts");Files.writeString(p,"barcode\trna_umis\nX\t999\nY\t1000\nZ\t1001\n");
        assertEquals(Set.of("Y","Z"),PopscleTables.eligible(p,1000));
        Files.writeString(p,"barcode\trna_umis\nX\t50\nX\t1000\n");
        assertThrows(java.io.IOException.class,()->PopscleTables.eligible(p,1000));
    }
    @Test void nativeExtractPreservesSngNamesAndDropsAmbiguousAndDoublets() throws Exception {
        Path p=root.resolve("calls"),out=root.resolve("result");
        Files.writeString(p,HEADER+"A-1\tSNG\tname-with-dashes\t15\t30\t-1\t-3\t1\nB-2\tAMB\tY\t1\t1\t-2\t-1\t0.5\nC-1\tDBL\tY\t18\t60\t-1\t0.9\t0.01\n");
        assertEquals(0,PopscleCli.run(new String[]{"--method","singlets","--input",p.toString(),"--out",out.toString()},System.out,System.err));
        assertEquals(List.of("barcode\tdonor_or_cluster","A-1\tname-with-dashes"),Files.readAllLines(out.resolve("results/singlets.tsv")));
    }
    @Test void failedAndSkippedResultsAreWithheld() throws Exception {
        Path p=root.resolve("bad"),out=root.resolve("failed"),skip=root.resolve("skipped");
        Files.writeString(p,HEADER+"A\tAMB\tX\t1\t1\t-1e300\tnan\tnan\n");
        assertEquals(2,PopscleCli.run(new String[]{"--method","singlets","--input",p.toString(),"--out",out.toString()},System.out,System.err));
        assertEquals(3,PopscleCli.run(new String[]{"--method","demuxlet","--home",root.toString(),"--out",skip.toString()},System.out,System.err));
        for(Path dir:List.of(out,skip)){assertFalse(Files.exists(dir.resolve("results")));assertTrue(Files.isRegularFile(dir.resolve("WARNINGS.md")));}
    }
}
