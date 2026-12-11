/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class NSForestNativeTest {
    @TempDir Path dir;
    Path text(String file,String body) throws Exception { return Files.writeString(dir.resolve(file),body); }
    int run(String name,Path expression,Path ranks,String... extras) {
        var args=new ArrayList<>(List.of("select","--expression",expression.toString(),"--ranks",ranks.toString(),"--out",dir.resolve(name).toString()));
        args.addAll(List.of(extras));
        return NSForestNative.run(args.toArray(String[]::new),System.out,System.err);
    }
    private static final String EXPR="cell_id\tcluster\tG1\tG2\tZ\na1\tA\t2\t2\t0\na2\tA\t2\t2\t0\n"
            +"b1\tB\t2\t0\t1\nb2\tB\t2\t0\t1\nc1\tC\t0\t2\t0\nc2\tC\t0\t2\t0\n";
    @Test void scoredCandidatesUseAllClustersAndSourceRankBreaksBinaryTies() throws Exception {
        Path x=text("x",EXPR), ranks=text("r","cluster\trank\tgene\timportance\tbinary_rank\n"
                +"A\t1\tG1\t0.6\t2\nA\t2\tG2\t0.3\t1\nA\t3\tZ\t0.1\t\nB\t1\tG2\t1\t\n");
        assertEquals(0,run("out",x,ranks));
        assertEquals(List.of("clusterName\tclusterSize\tf_score\tPPV\tTN\tFP\tFN\tTP\tmarker_count\tNSForest_markers",
                "A\t2\t1.0\t1.0\t4\t0\t0\t2\t2\tG2&G1"),Files.readAllLines(dir.resolve("out/results.tsv")));
        assertEquals(List.of("clusterName\tgene\tthreshold","A\tG2\t1.0","A\tG1\t1.0"),Files.readAllLines(dir.resolve("out/stumps.tsv")));
        assertEquals(4,Files.readAllLines(dir.resolve("out/combinations.tsv")).size());
        assertTrue(Files.readString(dir.resolve("out/binary.tsv")).contains("A\tG2\t0.3\t2.0\t0.5\t2\t1"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("Skipped B"));
    }
    @Test void sourceUsesHighLeafEvenIfItPredictsTheOtherClass() throws Exception {
        Path x=text("x","cell_id\tcluster\tglow\na\tcase\t1\nb\tcase\t1\nc\tother\t8\nd\tother\t8\n"),
                ranks=text("r","cluster\trank\tgene\timportance\ncase\t1\tglow\t1\n");
        assertEquals(0,run("out",x,ranks));
        assertTrue(Files.readString(dir.resolve("out/results.tsv")).contains("case\t2\t0.0\t0.0\t0\t2\t2\t0\t1\tglow"));
    }
    @Test void firstMaximumAndSourcePrecisionHaveExplicitBehavior() throws Exception {
        Path x=text("x","cell_id\tcluster\tG1\tG2\na\tA\t0.10000001\t0.10000001\nb\tA\t2\t2\nc\tB\t0\t0\n"),
                ranks=text("r","cluster\trank\tgene\timportance\nA\t1\tG2\t0.5\nA\t2\tG1\t0.5\n");
        assertEquals(0,run("out",x,ranks));
        assertTrue(Files.readString(dir.resolve("out/results.tsv")).contains("1\tG2\n"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("RF input rank"));
    }
    @Test void constantStumpAndMissingPrerequisiteDoNotPublishMarkerScores() throws Exception {
        Path x=text("x","cell_id\tcluster\tG\na\tA\t1\nb\tB\t1.00000001\n"),
                ranks=text("r","cluster\trank\tgene\timportance\nA\t1\tG\t1\n");
        assertEquals(2,run("constant",x,ranks));
        assertTrue(Files.readString(dir.resolve("constant/WARNINGS.md")).contains("one-node tree"));
        assertFalse(Files.exists(dir.resolve("constant/markers.tsv")));
        assertEquals(3,run("unavailable",dir.resolve("missing"),ranks));
        assertTrue(Files.readString(dir.resolve("unavailable/WARNINGS.md")).contains("SKIP3"));
    }
    @Test void fixedPanelScoresEverySuppliedGeneEvenWhenTheSelectedSubsetWouldScoreHigher() throws Exception {
        Path x=text("x",EXPR), panel=text("p","cluster\tgene\nA\tG1\nA\tZ\n");
        int result=NSForestNative.run(new String[]{"score","--expression",x.toString(),"--panels",panel.toString(),"--out",dir.resolve("fixed").toString()},System.out,System.err);
        assertEquals(0,result);
        assertTrue(Files.readString(dir.resolve("fixed/results.tsv")).contains("A\t2\t0.0\t0.0\t2\t2\t2\t0\t2\tG1&Z"));
        assertFalse(Files.exists(dir.resolve("fixed/combinations.tsv")));
    }
    @Test void fixedPanelsRequireFiniteFloat32AndBothSidesOfAComparison() throws Exception {
        Path panel=text("panel","cluster\tgene\nA\tG\n");
        String header="cell_id\tcluster\tG\n";
        List<String> bad=List.of("a\tA\t1e100\nb\tB\t0\n","a\tA\t1\nb\tA\t2\n","a\tB\t1\nb\tC\t2\n");
        List<String> messages=List.of("float32","two represented","No cells in panel cluster");
        for (int i=0; i<bad.size(); i++) {
            Path file=text("bad"+i,header+bad.get(i)), out=dir.resolve("invalid"+i);
            assertEquals(2, NSForestNative.run(new String[]{"score","--expression",file.toString(),"--panels",
                    panel.toString(),"--out",out.toString()},System.out,System.err));
            assertFalse(Files.exists(out.resolve("results.tsv")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(messages.get(i)));
        }
    }
}
