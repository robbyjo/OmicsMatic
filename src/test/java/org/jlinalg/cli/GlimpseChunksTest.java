/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

/** Structural/data-population contracts, not imputation accuracy tests. */
final class GlimpseChunksTest {
    private static final GlimpseChunks.Limits LIMITS=new GlimpseChunks.Limits(100000,10,1000);
    private static final String ONE="0\t22\t22:10-60\t22:10-20\t11\t3\n1\t22\t22:10-60\t22:40-60\t21\t4\n";
    private static final String TWO="0\tchr22\tchr22:1-70\tchr22:1-30\t0.01\t10\t3\t2\n1\tchr22\tchr22:20-100\tchr22:31-100\t3.0e-2\t20\t4\t3\n";
    @Test void retainsWholeOriginalOneManifestAndMarkerGaps()throws Exception {
        var p=GlimpseChunks.parse(ONE,"1.1.1",LIMITS);
        assertEquals(2,p.chunks().size());assertEquals(7,p.reportedVariantRows());
        assertEquals("22:40-60",p.chunks().get(1).output().literal());
        assertDoesNotThrow(()->p.requireCoverage(new GlimpseChunks.Region("22",10,60),7));
        assertThrows(UnsupportedOperationException.class,()->p.chunks().clear());
    }
    @Test void preservesTwoMetricsBeforeMidpointAndContigBoundaryAdjustment()throws Exception {
        var p=GlimpseChunks.parse(TWO,"2.0.1",LIMITS);
        assertEquals(7,p.reportedVariantRows());
        assertEquals(java.util.List.of("3.0e-2","20","4","3"),p.chunks().get(1).originalMetrics());
        assertEquals(70,p.chunks().get(1).output().end()-p.chunks().get(1).output().start()+1);
        assertDoesNotThrow(()->p.requireCoverage(new GlimpseChunks.Region("chr22",1,100),7));
    }
    @Test void completeExpectedCoverageRejectsValidLookingPrefix()throws Exception {
        var p=GlimpseChunks.parse(ONE.substring(0,ONE.indexOf('\n')+1),"1.1.1",LIMITS);
        assertThrows(IOException.class,()->p.requireCoverage(new GlimpseChunks.Region("22",10,60),7));
        var full=GlimpseChunks.parse(TWO,"2.0.1",LIMITS);
        assertThrows(IOException.class,()->full.requireCoverage(new GlimpseChunks.Region("chr22",1,100),8));
        assertThrows(IOException.class,()->full.requireCoverage(new GlimpseChunks.Region("22",1,100),7));
    }
    @Test void lateMalformedRowAndCapacityNeverReturnPrefix() {
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE+"2\tbroken\n","1.1.1",LIMITS));
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE,"1.1.1",new GlimpseChunks.Limits(10000,1,1000)));
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE,"1.1.1",new GlimpseChunks.Limits(20,10,1000)));
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE,"1.1.1",new GlimpseChunks.Limits(10000,10,16)));
    }
    @Test void editionFormatsAreDistinctAndUnsupportedEditionsUnavailable() {
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE,"2.0.1",LIMITS));
        assertThrows(IOException.class,()->GlimpseChunks.parse(TWO,"1.1.1",LIMITS));
        assertThrows(NextflowProcess.Unavailable.class,()->GlimpseChunks.parse(ONE,"2.0.0",LIMITS));
    }
    @Test void namesAndCoordinateRangesAreNeverRepaired() {
        for(String invalid:new String[]{"22:0-10","22:10-9","22:1-9223372036854775808","22:1-3x","chr 22:1-3","22:1:1-3"})
            assertThrows(IOException.class,()->GlimpseChunks.region(invalid));
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE.replace("\t22:10-60", "\tchr22:10-60"),"1.1.1",LIMITS));
    }
    @Test void twoCoreGapsAndEveryCoreOverlapAreRefused() {
        assertThrows(IOException.class,()->GlimpseChunks.parse(TWO.replace("chr22:31-100","chr22:32-100"),"2.0.1",LIMITS));
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE.replace("22:40-60\t21","22:20-60\t41"),"1.1.1",LIMITS));
    }
    @Test void completeBufferMustContainEveryCore() {
        assertThrows(IOException.class,()->GlimpseChunks.parse(TWO.replace("chr22:20-100","chr22:32-100"),"2.0.1",LIMITS));
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE.replace("\t11\t3","\t10\t3"),"1.1.1",LIMITS));
    }
    @Test void missingDuplicateOrReorderedChunkIdsAreRefused() {
        for(String id:new String[]{"0","2","-1","9223372036854775808"})
            assertThrows(IOException.class,()->GlimpseChunks.parse(ONE.replace("\n1\t","\n"+id+"\t"),"1.1.1",LIMITS));
    }
    @Test void nonfiniteAndNegativeOriginalMetricValuesAreNotReplaced() {
        for(String value:new String[]{"nan","NaN","Inf","Infinity","-1","1e999","0x1.0p0"})
            assertThrows(IOException.class,()->GlimpseChunks.parse(TWO.replace("\t0.01\t","\t"+value+"\t"),"2.0.1",LIMITS));
    }
    @Test void countOverflowEmptyAndBlankRowsAreRefused() {
        assertThrows(IOException.class,()->GlimpseChunks.parse(ONE.replace("\t3\n","\t9223372036854775807\n"),"1.1.1",LIMITS));
        for(String value:new String[]{"","\n",ONE+"\n",ONE.replace("\t3\n","\t0\n")})
            assertThrows(IOException.class,()->GlimpseChunks.parse(value,"1.1.1",LIMITS));
    }
}
