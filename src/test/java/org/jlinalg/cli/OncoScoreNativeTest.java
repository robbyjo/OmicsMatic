/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OncoScoreNativeTest {
    @TempDir Path tmp;
    private void counts(String rows) throws Exception {
        Files.writeString(tmp.resolve("counts"),OncoScoreCounts.COLUMNS+"\n"+rows);
    }
    private int run(String operation,String output,String... rest) {
        var args=new ArrayList<>(List.of(operation,"--counts",tmp.resolve("counts").toString(),"--out",tmp.resolve(output).toString()));
        args.addAll(Arrays.asList(rest));
        try (var log=new PrintStream(new ByteArrayOutputStream())) {
            return OncoScoreNative.run(args.toArray(String[]::new),log,log);
        }
    }
    private List<String> product(String output,String file) throws Exception {
        return Files.readAllLines(tmp.resolve(output).resolve(file));
    }

    @Test void sourceOrderAndStableTiedCompetitionRanksObserveStrictCutoff() throws Exception {
        counts("B\t4\t2\nC\t8\t6\nA\t4\t2\n");
        assertEquals(0,run("score","s","--cutoff","25"));
        var scores=product("s","scores.tsv");
        assertEquals("B\t4\t2\t50.0\t2.0\t0.5\t25.0\t25.0\t0",scores.get(1));
        assertEquals(List.of("rank\tgene\tOncoScore\tClustering","1\tC\t50.0\t1","2\tB\t25.0\t0","2\tA\t25.0\t0"),product("s","ranking.tsv"));
    }

    @Test void minimumEqualityRetainsFractionAndForcesScoreZero() throws Exception {
        counts("below\t3\t2\nequal\t4\t3\nabove\t5\t1\n");
        assertEquals(0,run("score","s","--minimum-citations","4","--cutoff","NA"));
        assertEquals("equal\t4\t3\t75.0\t0.0\t0.0\t0.0\t0.0\tNA",product("s","scores.tsv").get(1));
        assertEquals(List.of("gene\treason","below\tbelow_minimum"),product("s","excluded.tsv"));
    }

    @Test void missingTotalCancerSmallCountsAndMinusOneHaveSeparatePaths() throws Exception {
        counts("a\tNA\t1\nb\t1\tNA\nc\t0\tNA\nd\t2\tNA\ne\t3\t-1\nf\t-1\t-1\n");
        assertEquals(0,run("score","default"));
        assertEquals(List.of("gene\treason","a\tmissing_total","d\tmissing_cancer_count","f\tbelow_minimum"),product("default","excluded.tsv"));
        assertEquals(4,product("default","scores.tsv").size());
        assertEquals(2,run("score","source-failure","--filter-invalid","false"));
        assertEquals(0,run("score","keep","--filter-invalid","false","--minimum-citations","NA"));
        assertEquals(7,product("keep","scores.tsv").size());
    }

    @Test void logBasesAllowNegativeSmallSampleScoresAndPreserveUnusualCounts() throws Exception {
        counts("small\t2\t1\noutside\t3\t4\n");
        for (String base:List.of("2","e","5","10")) {
            assertEquals(0,run("score","s"+base,"--log-base",base));
            var fields=product("s"+base,"scores.tsv").get(1).split("\t");
            double b=base.equals("e") ? Math.E : Double.parseDouble(base);
            assertEquals(50*(1-Math.log(b)/Math.log(2)),Double.parseDouble(fields[7]),1e-12);
        }
        assertTrue(Files.readString(tmp.resolve("s2/WARNINGS.md")).contains("outside the usual"));
    }

    @Test void datedSumsPropagateMissingPerColumnAndDeduplicateSelectedNames() throws Exception {
        Files.writeString(tmp.resolve("counts"),"timepoint\t"+OncoScoreCounts.COLUMNS+
                "\nold\tX\t10\t2\nnew\tX\t4\tNA\nold\tY\t6\t3\nnew\tY\t3\t1\nold\tZ\t1\t1\n");
        var list=tmp.resolve("genes");
        Files.writeString(list,"X\nX\nY\n");
        assertEquals(0,run("combine","c","--genes",list.toString(),"--name","XY"));
        assertEquals(List.of("timepoint\t"+OncoScoreCounts.COLUMNS,"old\tZ\t1\t1","old\tXY\t16\t5","new\tXY\t7\tNA"),product("c","counts.tsv"));
        assertEquals(0,run("score","dated"));
        assertTrue(product("dated","ranking.tsv").stream().anyMatch(s->s.startsWith("new\t1\tY")));
        assertEquals(2,run("combine","collision","--genes",list.toString(),"--name","Z"));
    }

    @Test void malformedCountsMissingGenesAndAnEmptyScoreTableAreExplicit() throws Exception {
        counts("A\tNA\tNA\n");
        assertEquals(0,run("score","empty"));
        assertEquals(1,product("empty","scores.tsv").size());
        Files.writeString(tmp.resolve("genes"),"B\n");
        assertEquals(2,run("combine","b","--genes",tmp.resolve("genes").toString(),"--name","AB"));
        counts("A\t4\t3.5\n"); assertEquals(2,run("score","frac"));
        counts("A\t4\t3\nA\t6\t2\n"); assertEquals(2,run("score","duplicate"));
        Files.delete(tmp.resolve("counts")); assertEquals(3,run("score","absent"));
    }
}
