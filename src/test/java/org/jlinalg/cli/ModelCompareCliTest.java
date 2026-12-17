/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ModelCompareCliTest {
    @TempDir Path tmp;
    private static final double EPS = 1e-11;
    private static final String ROC = "id\toutcome\tbaseline\tnew\n";
    private static final String SCORES = ROC + "a\t0\t1\t0\nb\t0\t2\t1\nc\t0\t3\t2\n"
            + "d\t1\t1\t1\ne\t1\t3\t2\nf\t1\t4\t3\n";
    private static final String GROUPS = "id\toutcome\tbaseline\tnew\tsplit\tunrelated\n"
            + "a\t0\t1\t1\tevaluation\t1\nb\t0\t2\t2\tevaluation\t1\n"
            + "c\t1\t4\t4\tevaluation\t1\nd\t1\t5\t5\tevaluation\t1\n"
            + "e\t0\t7\t7\tevaluation\t0\nf\t1\t0\t0\ttraining\t1\n"
            + "g\t0\t8\t8\ttraining\t0\n";
    private static final String FIT = "model\tn\tnull_deviance\tdeviance\n";
    private static final String COR = "id\tr1\tn1\tr2\tn2\n";
    private static final String[] BOTH = {"--scores","baseline,new"};

    private Path run(int code, String mode, String data, String... flags) throws IOException {
        Path dir = Files.createTempDirectory(tmp,"comparison");
        Path input = dir.resolve("in.tsv"), out = dir.resolve("out");
        if (data != null) Files.writeString(input,data);
        var args = new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(flags));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,ModelCompareCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(marker),bytes::toString);
            // Option errors can be detected before the output transaction starts.
            if (code == 2 && !Files.exists(out)) return out;
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(out)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(status.contains("\"exit_code\":" + code),status);
        return out;
    }

    private static String[] row(Path out,String file,String id) throws IOException {
        var matches = Files.readAllLines(out.resolve(file)).stream().skip(1)
                .filter(s -> s.startsWith(id+"\t")).toList();
        assertEquals(1,matches.size(),file+" / "+id);
        return matches.get(0).split("\t",-1);
    }

    private static void values(String[] r,int first,double... expected) {
        for (int i=0;i<expected.length;i++) {
            assertEquals(expected[i],Double.parseDouble(r[first+i]),EPS,"column "+(first+i));
        }
    }

    @Test void tiedAucUsesHalfCreditAndClippedConfidenceLimits() throws IOException {
        Path out = run(0,"roc",SCORES,BOTH);
        assertEquals("model\tdirection\tcases\tcontrols\tauc\tse\tlower95\tupper95",
                Files.readAllLines(out.resolve("auc.tsv")).get(0));
        // Baseline case placements are 1/6, 5/6 and 1. Control placements are 5/6, 2/3 and 1/2.
        values(row(out,"auc.tsv","baseline"),2,3,3,2.0/3,0.2721655269759087,0.13323203596052113,1);
        values(row(out,"auc.tsv","new"),2,3,3,7.0/9,0.20786985482077452,0.37036034885749,1);
        assertTrue(Files.readAllLines(out.resolve("curve.tsv")).size()>2);
        assertTrue(Files.isRegularFile(out.resolve("exclusions.tsv")));
    }

    @Test void pairedDelongUsesSharedRowsAndRetainsSignedInterval() throws IOException {
        Path out = run(0,"roc",SCORES,BOTH);
        assertEquals("model\tbaseline\tdelta\tse\tlower95\tupper95\tz\tp",
                Files.readAllLines(out.resolve("paired.tsv")).get(0));
        var r = row(out,"paired.tsv","new");
        assertEquals("baseline",r[1]);
        // Placement differences are (1/3,0,0) and (1/6,1/6,0), giving variance 5/324.
        values(r,2,1.0/9,Math.sqrt(5)/18,-0.13236737238238377,0.35458959460460604,
                0.8944271909999157,0.37109336952269756);
    }

    @Test void identicalScoresGiveZeroStatisticAndUnitProbability() throws IOException {
        var r = row(run(0,"roc",GROUPS,BOTH),"paired.tsv","new");
        values(r,2,0,0,0,0,0,1);
    }

    @Test void constantScoresHaveHalfArea() throws IOException {
        String data = ROC+"a\t0\t1\t0\nb\t1\t1\t1\nc\t0\t1\t2\nd\t1\t1\t3\n";
        values(row(run(0,"roc",data,BOTH),"auc.tsv","baseline"),4,.5,0);
    }

    @Test void reversingDirectionComplementsAreaAndReversesPairedDifference() throws IOException {
        Path out = run(0,"roc",SCORES,"--scores","baseline,new","--direction","lower");
        values(row(out,"auc.tsv","baseline"),4,1.0/3);
        values(row(out,"auc.tsv","new"),4,2.0/9);
        values(row(out,"paired.tsv","new"),2,-1.0/9,Math.sqrt(5)/18);
    }

    @Test void automaticDirectionUsesEachScoresClassMedians() throws IOException {
        String data = ROC+"a\t0\t9\t1\nb\t0\t7\t3\nc\t1\t8\t2\nd\t1\t4\t5\n";
        Path out = run(0,"roc",data,"--scores","baseline,new","--direction","auto");
        values(row(out,"auc.tsv","baseline"),4,.75);
        values(row(out,"auc.tsv","new"),4,.75);
    }

    @Test void previousComparesAdjacentModelsInsteadOfEveryModelToFirst() throws IOException {
        String data = "id\toutcome\tA\tB\tC\n"
                + "a\t0\t1\t0\t4\nb\t0\t2\t1\t3\nc\t0\t3\t2\t2\n"
                + "d\t1\t1\t1\t4\ne\t1\t3\t2\t2\nf\t1\t4\t3\t1\n";
        String[] first = row(run(0,"roc",data,"--scores","A,B,C"),"paired.tsv","C");
        String[] prev = row(run(0,"roc",data,"--scores","A,B,C","--compare","previous"),"paired.tsv","C");
        assertEquals("A",first[1]);
        assertEquals("B",prev[1]);
        values(first,2,-1.0/3);
        values(prev,2,-4.0/9);
    }

    @Test void subsetFiltersByBothSplitAndRelatednessWhenRequested() throws IOException {
        for (String s : List.of("all","evaluation","unrelated","evaluation-unrelated")) {
            Path out = run(0,"roc",GROUPS,"--scores","baseline,new","--subset",s);
            var r = row(out,"auc.tsv","baseline");
            switch (s) {
                case "all" -> values(r,2,3,4,4.0/12);
                case "evaluation" -> values(r,2,2,3,4.0/6);
                case "unrelated" -> values(r,2,3,2,4.0/6);
                case "evaluation-unrelated" -> values(r,2,2,2,1);
                default -> fail();
            }
        }
    }

    @Test void missingObservationsAreExcludedAcrossAllScores() throws IOException {
        Path out = run(0,"roc",SCORES+"g\t1\tNA\t0\nh\t0\t6\tNA\ni\tNA\t4\t3\n",BOTH);
        values(row(out,"auc.tsv","baseline"),2,3,3,2.0/3);
        values(row(out,"auc.tsv","new"),2,3,3,7.0/9);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        assertTrue(Files.readAllLines(out.resolve("exclusions.tsv")).size()>1);
    }

    @Test void singletonClassAllowsAreaButNoVarianceEstimate() throws IOException {
        Path out = run(0,"roc",ROC+"a\t0\t1\t0\nb\t0\t2\t2\nc\t1\t2\t1\n",BOTH);
        var r = row(out,"auc.tsv","baseline");
        values(r,2,1,2,.75);
        assertEquals("NA",r[5]);
        assertEquals("NA",row(out,"paired.tsv","new")[3]);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void repeatedIdOrSingleClassIsInvalid() throws IOException {
        run(2,"roc",SCORES+"a\t0\t7\t3\n",BOTH);
        run(2,"roc",ROC+"a\t0\t1\t2\nb\t0\t3\t4\n",BOTH);
        run(2,"roc",ROC+"a\t1\tNA\t1\nb\t0\t3\t4\n",BOTH);
    }

    @Test void invalidScoresOrOutcomesFailWithoutPublishingPartialResults() throws IOException {
        run(2,"roc",SCORES+"g\t2\t1\t2\n",BOTH);
        for (String bad : List.of("not-numeric","Infinity","-Infinity"))
            run(2,"roc",SCORES+"g\t1\t"+bad+"\t2\n",BOTH);
    }

    @Test void unavailableSubsetFieldsCannotBeIgnored() throws IOException {
        for (String subset : List.of("evaluation","unrelated","evaluation-unrelated"))
            run(2,"roc",SCORES,"--scores","baseline,new","--subset",subset);
    }

    @Test void unknownRocOptionsAndMissingScoreColumnsFail() throws IOException {
        run(2,"roc",SCORES,"--scores","baseline,unknown");
        run(2,"roc",SCORES,"--scores","baseline,new","--direction","greater");
        run(2,"roc",SCORES,"--scores","baseline,new","--compare","all");
        run(2,"roc",SCORES,"--scores","baseline,new","--subset","training");
        run(2,"roc",SCORES,"--scores","baseline,new","--unknown","yes");
    }

    @Test void missingInputFilesSkipEachMode() throws IOException {
        run(3,"roc",null,BOTH);
        run(3,"nagelkerke",null);
        run(3,"cocor",null);
    }

    @Test void rSquaredUsesTheSuppliedNullDevianceForEachModel() throws IOException {
        Path out = run(0,"nagelkerke",FIT+"A\t135\t113.2\t87.5\nB\t135\t87.5\t87.5\nC\t135\t113.2\t0\n");
        assertEquals("model\tn\tnull_deviance\tdeviance\tr2",
                Files.readAllLines(out.resolve("results.tsv")).get(0));
        values(row(out,"results.tsv","A"),1,135,113.2,87.5,0.3053770177616757);
        values(row(out,"results.tsv","B"),4,0);
        values(row(out,"results.tsv","C"),4,1);
    }

    @Test void invalidModelSizesAndDeviancesFail() throws IOException {
        for (String invalid : List.of("0\t100\t75","-1\t100\t75","10.5\t100\t75",
                "10\t0\t0","10\t-1\t0","10\t25\t-2","10\t25\tInfinity"))
            run(2,"nagelkerke",FIT+"A\t10\t3\t1\nB\t"+invalid+"\n");
    }

    @Test void independentCorrelationDifferenceHasFisherTestAndZouInterval() throws IOException {
        Path out = run(0,"cocor",COR+"a\t0.55\t47\t0.20\t91\nb\t0.20\t91\t0.55\t47\n");
        assertEquals("id\tdifference\tz\tp\tlower95\tupper95",
                Files.readAllLines(out.resolve("results.tsv")).get(0));
        // Independent scipy.stats.norm tails and Fisher limits combined on the r scale.
        values(row(out,"results.tsv","a"),1,.35,2.25116432345525,0.024375131612702123,
                0.0456352512039821,0.6191468811687748);
        values(row(out,"results.tsv","b"),1,-.35,-2.25116432345525,0.024375131612702123,
                -0.6191468811687748,-0.0456352512039821);
    }

    @Test void equalCorrelationsWithDifferentSampleSizesGiveNullStatistic() throws IOException {
        Path out = run(0,"cocor",COR+"a\t-0.35\t4\t-0.35\t120\n");
        var r = row(out,"results.tsv","a");
        values(r,1,0,0,1);
        assertTrue(Double.parseDouble(r[4])<0 && Double.parseDouble(r[5])>0);
    }

    @Test void rejectsUndefinedTransformOrInvalidCorrelationSizes() throws IOException {
        for (String invalid : List.of("-1\t8\t0\t10","0\t10\t1\t8","1.1\t8\t0\t10",
                "0\t3\t0\t10","0\t8\t0\t2","0\t8\t0\t4.5","0\t8\tInfinity\t9"))
            run(2,"cocor",COR+"a\t0\t8\t0.1\t7\nb\t"+invalid+"\n");
    }
}
