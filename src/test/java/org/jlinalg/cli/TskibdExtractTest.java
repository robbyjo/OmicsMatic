/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.StringWriter;
import java.nio.file.Path;
import java.nio.file.Files;
import org.junit.jupiter.api.io.TempDir;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class TskibdExtractTest {
    /** Three samples, one historic tip. Edges define ((0,1),2), then ((0,2),1). */
    private TskitTreeSequence.MarginalTables panel(double cut,double length,double[] sites,int[] mutations) {
        return new TskitTreeSequence.MarginalTables(length,new double[]{0,0,0.5,2,5},new int[]{0,1,2},
                new double[]{0,0,0,0,cut,cut,cut,cut},new double[]{cut,cut,cut,cut,length,length,length,length},
                new int[]{3,3,4,4,3,3,4,4},new int[]{0,1,3,2,0,2,3,1},
                new int[]{0,1,2,3,4,5,6,7},new int[]{0,1,2,3,4,5,6,7},sites,mutations);
    }

    private record Result(TskibdSegments summary,List<String> rows) {}

    private Result run(TskitTreeSequence.MarginalTables t,int bp,int win,double threshold) throws IOException {
        var text=new StringWriter();
        var w=new BufferedWriter(text);
        var c=new TskibdSegments(new TskibdTrees(t),TskibdRate.constant(bp),win,threshold,w);
        c.extract();
        w.flush();
        return new Result(c,text.toString().lines().skip(1).toList());
    }

    @Test void changingTopologyPreservesIdentityRatherThanEntirePath() throws Exception {
        var result=run(panel(5,12,new double[0],new int[0]),1,4,0);
        // Right=12 is a grid multiple, so add an observation to force the second tree below.
        assertEquals(1,result.summary().visited);
        result=run(panel(5,12,new double[]{5},new int[0]),1,4,0);
        assertEquals(2,result.summary().visited);
        assertEquals(List.of("1\t0\t0\t5\t3\t2\t0","2\t0\t0\t5\t4\t5\t0",
                "1\t0\t5\t12\t4\t5\t0","2\t0\t5\t12\t3\t2\t0","2\t1\t0\t12\t4\t5\t0"),result.rows());
    }

    @Test void equalityIsExcludedAndFinalBoundaryIsLastVisitedRight() throws Exception {
        var p=panel(5,12,new double[0],new int[0]);
        assertTrue(run(p,1,4,5).rows().isEmpty());
        assertEquals(3,run(p,1,4,Math.nextDown(5.0)).rows().size());
        assertTrue(run(p,1,1,0).rows().isEmpty());
        assertEquals(0,run(p,1,1,0).summary().visited);
    }

    @Test void reportsSourceLeadingZeroStateAndBoundarySite() throws Exception {
        var r=run(panel(5,12,new double[]{5},new int[0]),1,1,0);
        assertEquals(1,r.summary().siteOnlyTrees);
        assertEquals(3,r.summary().initialPlaceholderRows);
        assertEquals("1\t0\t0\t5\t0\t0\t0",r.rows().get(0));
    }

    @Test void sourceFlagUsesGlobalMutationNodesInTreesThatContainSites() throws Exception {
        var r=run(panel(5,12,new double[]{1,6},new int[]{3}),1,1,0);
        assertEquals("1\t0\t0\t5\t3\t2\t1",r.rows().get(0));
        assertTrue(r.rows().contains("2\t0\t5\t12\t3\t2\t1"));
        assertTrue(r.rows().contains("2\t1\t0\t12\t4\t5\t0"));
    }

    @Test void usesTrueIntervalForSitesRoundedWindowAndTruncatedOutputBoundaries() throws Exception {
        var r=run(panel(5.6,12.7,new double[]{5.65},new int[0]),2,6,0);
        assertEquals(1,r.summary().visited);
        assertTrue(r.summary().fractional);
        assertEquals("1\t0\t0\t5\t0\t0\t0",r.rows().get(0));
        assertTrue(r.rows().contains("1\t0\t5\t12\t4\t5\t0"));
        assertEquals("1e+06",TskibdSegments.formatTime(999999.5));
        assertEquals("0.0001",TskibdSegments.formatTime(0.0001));
        assertEquals("1e-05",TskibdSegments.formatTime(0.00001));
        assertEquals("123456",TskibdSegments.formatTime(123456.5));
    }

    @Test void appliesNonuniformMapAtInteriorKnotsAndPastFinalKnot(@TempDir Path temp) throws Exception {
        Path file=temp.resolve("map.tsv");
        Files.writeString(file,"2 0.2\n5 1.0\n10 1.5\n");
        var map=TskibdRate.read(file);
        assertEquals(0.0,map.toCm(0));
        assertEquals(1.0,map.toCm(5));
        assertEquals(1.8,map.toCm(12),1e-14);
        var text=new StringWriter();
        var writer=new BufferedWriter(text);
        var ts=new TskibdTrees(panel(5,12,new double[]{5},new int[0]));
        var calc=new TskibdSegments(ts,map,4,1.0,writer);
        calc.extract();
        writer.flush();
        assertEquals(List.of("2\t1\t0\t12\t4\t5\t0"),text.toString().lines().skip(1).toList());
    }

    @Test void rejectsInternalSamplesSparseSampleIdsAndIncompleteCoalescence() throws Exception {
        Path fixture=Path.of(getClass().getResource("/tskit/allele-counts.trees").toURI());
        assertThrows(IOException.class,()->TskibdTrees.validate(fixture));
        var p=panel(5,12,new double[0],new int[0]);
        p.samples()[2]=4;
        assertThrows(IOException.class,()->new TskibdTrees(p));
        var f=new TskitTreeSequence.MarginalTables(10,new double[]{0,0},new int[]{0,1},new double[0],new double[0],
                new int[0],new int[0],new int[0],new int[0],new double[0],new int[0]);
        assertThrows(IOException.class,()->run(f,1,2,0));
    }
}
