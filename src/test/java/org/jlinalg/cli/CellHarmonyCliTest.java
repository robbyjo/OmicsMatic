/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class CellHarmonyCliTest {
    @TempDir Path root;
    static final String REF="cell\tpartition\tgroup\tx\ty\tz\n";
    static final String QUERY="cell\tpartition\tsample\tx\ty\tz\n";
    static final String R="r1\ta\tA\t4\t2\t0\nr2\tb\tB\t0\t2\t4\n";
    static final String Q="q1\tp\ts1\t4\t2\t0\n";
    private int run(String mode,String cutoff,String r,String q) throws IOException {
        Path ref=root.resolve("ref file"),query=root.resolve("query");
        if (r!=null) Files.writeString(ref,REF+r);
        if (q!=null) Files.writeString(query,q.startsWith("cell\t")?q:QUERY+q);
        return CellHarmonyCli.run(new String[]{"match","--reference",ref.toString(),"--query",query.toString(),
                "--mode",mode,"--cutoff",cutoff,"--out",root.resolve("out").toString()},System.out,System.err);
    }
    private String read(String file) throws IOException { return Files.readString(root.resolve("out").resolve(file)); }
    private void fails(String r,String q,int expected) throws IOException {
        assertEquals(expected,run("community","0",r,q));
        assertTrue(read("WARNINGS.md").contains(expected==3?"SKIP3":"FAIL2"));
        assertTrue(read("analysis-status.json").contains("\"exit_code\":"+expected));
        assertFalse(Files.exists(root.resolve("out/matches.tsv")));
    }
    @Test void usesSelectedCommunityNotGlobalNeighbor() throws IOException {
        String q=Q+"q2\tp\ts1\t9\t3\t1\nq3\tp\ts2\t0\t2\t4\n";
        assertEquals(0,run("community","0.4",R,q));
        assertTrue(read("matches.tsv").contains("q3\ts2\tp\ta\tr1\tA\t"));
        assertTrue(read("matches.tsv").contains("\tfalse\n"));
        assertFalse(read("assigned.tsv").contains("q3"));
        assertTrue(read("groups.tsv").contains("s1\tA\t2\tfalse"));
    }
    @Test void communityAssignmentUsesCellLabelAndSignedCorrelation() throws IOException {
        String r=R.replace("\tb\t","\ta\t").replace("0\t2\t4","0\t1\t3");
        assertEquals(0,run("community","1",r,Q));
        assertTrue(read("matches.tsv").contains("q1\ts1\tp\ta\tr1\tA\t1.0\t1\ttrue"));
    }
    @Test void remapsMarkerOrder() throws IOException {
        assertEquals(0,run("centroid","0.8",R,"cell\tpartition\tsample\tz\ty\tx\ns\tp\tpat\t0\t2\t4\n"));
        assertTrue(read("assigned.tsv").contains("s\tA\n"));
    }
    @Test void tiedReferencePrefersFirst() throws IOException {
        assertEquals(0,run("community","-1",R+"rx\ta\tZ\t4\t2\t0\n",Q));
        assertTrue(read("matches.tsv").contains("r1\tA\t1.0\t2\ttrue"));
        assertTrue(read("WARNINGS.md").contains("tied"));
    }
    @Test void tiedCentroidsChooseLargestLabel() throws IOException {
        assertEquals(0,run("centroid","0",R+"rx\ta\tZ\t4\t2\t0\n",Q));
        assertTrue(read("assigned.tsv").contains("q1\tZ"));
    }
    @Test void constantCellCannotWin() throws IOException {
        assertEquals(0,run("community","-1",R,Q+"q2\tp\ts2\t0\t0\t0\n"));
        assertFalse(read("assigned.tsv").contains("q2"));
        assertTrue(read("matches.tsv").contains("NaN\t0\tfalse"));
    }
    @Test void constantReferencePartitionDropsCommunity() throws IOException {
        assertEquals(0,run("community","0",R+"rx\tother\tB\t3\t3\t3\n",Q));
        assertTrue(read("partitions.tsv").contains("NaN\t0"));
        assertTrue(read("WARNINGS.md").contains("unassigned"));
    }
    @Test void minimumAppliesWithinSampleAndGroup() throws IOException {
        StringBuilder q=new StringBuilder();
        for (int i=0;i<19;i++) q.append("q").append(i).append("\tp\t").append(i<10?"pat1":"pat2").append("\t4\t2\t0\n");
        assertEquals(0,run("centroid","0.2",R,q.toString()));
        assertTrue(read("groups.tsv").contains("pat2\tA\t9\tfalse"));
        assertFalse(read("means.tsv").contains("pat2"));
        assertTrue(read("means.tsv").contains("pat1\tA\t10\t4.0\t2.0\t0.0"));
    }
    @Test void rejectsDuplicateCells() throws IOException { fails(R,Q+Q,2); }
    @Test void rejectsDifferentFeatures() throws IOException { fails(R,QUERY.replace("\ty\t","\tj\t")+Q,2); }
    @Test void rejectsDuplicateFeatures() throws IOException { fails(R,QUERY.replace("\ty\t","\tx\t")+Q,2); }
    @Test void rejectsNonfiniteInput() throws IOException { fails(R,Q.replace("\t4\t","\tNaN\t"),2); }
    @Test void skipsMissingReference() throws IOException { fails(null,Q,3); }
    @Test void skipsMissingQuery() throws IOException { fails(R,null,3); }
    @Test void rejectsInvalidCutoff() throws IOException { assertEquals(2,run("community","-1.2",R,Q)); }
}
