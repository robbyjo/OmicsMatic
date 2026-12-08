/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class MetileneOriginalTest {
    @TempDir Path dir;
    private Path write(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text);
    }
    @Test void stagesCompleteAndCoverageLimitedSamples() throws Exception {
        String table="chrom\tpos\tcase_A\tcase_B\tctrl_A\tunused\nchr1\t1\t0.2\t0.3\t0.9\t0.4\nchr1\t2\t1e-2\tNA\t0\t.\n";
        Path src=write("input",table), stage=dir.resolve("staged");
        var d=MetileneOriginal.stageMatrix(src,stage,"case","ctrl");
        assertEquals(2,d.a);assertEquals(1,d.b);assertEquals(1,d.unmatched);
        assertEquals(1,d.exponential);assertEquals(2,d.missing);assertEquals(1,d.fullyObserved);
        assertEquals(1,d.groupWithoutValues);assertEquals(table,Files.readString(stage).replace("\r\n","\n"));
    }
    @Test void rejectsAmbiguousGroupsAndInvalidObservations() throws Exception {
        Path t=write("input","chrom\tpos\tg1_a\tg2_a\nchr1\t1\t1.1\t0\n");
        assertThrows(IOException.class,()->MetileneOriginal.stageMatrix(t,dir.resolve("out1"),"g","g2"));
        assertThrows(IOException.class,()->MetileneOriginal.stageMatrix(t,dir.resolve("out2"),"g1","g2"));
    }
    @Test void rejectsRevisitedChromosomesAndDuplicateSites() throws Exception {
        String header="chrom\tpos\taA\tbB\n";
        for(String data:new String[]{"chr1\t2\t1\t1\nchr1\t2\t0\t0\n","chr1\t2\t1\t1\nchr2\t1\t0\t0\nchr1\t3\t1\t0\n"}) {
            Path t=write("input",header+data);
            assertThrows(IOException.class,()->MetileneOriginal.stageMatrix(t,dir.resolve("stage"),"a","b"));
        }
    }
    @Test void rejectsBlankCellsBeforeUpstreamCanShiftSampleColumns() throws Exception {
        Path t=write("blank","chrom\tpos\ta1\tb1\tb2\nchr1\t1\t\t1\t1\n");
        var reason=assertThrows(IOException.class,()->MetileneOriginal.stageMatrix(t,dir.resolve("stage"),"a","b"));
        assertTrue(reason.getMessage().contains("Replace blank cells with NA"));
    }
    @Test void stagesBedAndReportsOverlaps() throws Exception {
        var d=new MetileneOriginal.Input();d.order.put("chr1",0);
        var t=write("bed","# control\nchr1\t0\t100\tlabel\nchr1\t40\t110\n");
        assertEquals(2,MetileneOriginal.stageRegions(t,dir.resolve("bed3"),d));assertEquals(1,d.overlappingBed);
        assertTrue(Files.readString(dir.resolve("bed3")).replace("\r\n","\n").startsWith("chr1\t0\t100\n"));
        assertThrows(IOException.class,()->MetileneOriginal.stageRegions(write("absent","chr2\t1\t5\n"),dir.resolve("bad"),d));
    }
}
