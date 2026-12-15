/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HarmonyPytorchCliTest {
    @TempDir Path dir;
    private String write(String name,String contents) throws Exception { return Files.writeString(dir.resolve(name),contents).toString(); }

    private int run(String op,String... args) {
        var full=new ArrayList<>(List.of(op,"--out",dir.resolve("result").toString()));
        full.addAll(List.of(args));
        return HarmonyPytorchCli.run(full.toArray(String[]::new),System.out,System.err);
    }

    @Test void nativeOutputPreservesAxesAndJoinsReorderedMetadata() throws Exception {
        String pcs=write("pcs.tsv","cell\tPC1\tPC2\na\t1\t0\nb\t1\t1\nc\t1\t2\nd\t2\t1\ne\t3\t1\nf\t2\t2\n");
        String obs=write("obs.tsv","barcode\tdonor\tlab\nf\tB\tx\ne\tB\tx\nd\tB\tx\nc\tA\ty\nb\tA\ty\na\tA\ty\n");
        assertEquals(0,run("integrate","--embedding",pcs,"--metadata",obs,"--batch-cols","donor,lab","--cell-col","barcode",
                "--n-clusters","1","--block-proportion","0.5","--max-iter-harmony","3","--max-iter-clustering","5"));
        var lines=Files.readAllLines(dir.resolve("result/corrected.tsv"));
        assertEquals("cell\tPC1\tPC2",lines.get(0));
        assertEquals(List.of("a","b","c","d","e","f"),lines.subList(1,7).stream().map(s->s.split("\t")[0]).toList());
        assertTrue(lines.subList(1,7).stream().allMatch(s->Arrays.stream(s.split("\t")).skip(1).allMatch(v->Double.isFinite(Double.parseDouble(v)))));
        assertTrue(Files.size(dir.resolve("result/objectives.tsv"))>20);
    }

    @Test void missingBatchRowRetainsAnActionableFailure() throws Exception {
        String pcs=write("pcs.tsv","cell\tx\na\t1\nb\t2\n");
        String obs=write("obs.tsv","cell\tbatch\na\tA\n");
        assertEquals(2,run("integrate","--embedding",pcs,"--metadata",obs,"--batch-cols","batch"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("batch metadata for cell b"));
        assertFalse(Files.exists(dir.resolve("result/corrected.tsv")));
    }

    @Test void unavailableCoordinatesSkipAndSuggestAction() {
        assertEquals(3,run("integrate","--embedding",dir.resolve("missing.tsv").toString(),"--metadata","unused","--batch-cols","batch"));
        assertTrue(Files.isRegularFile(dir.resolve("result/WARNINGS.md")));
    }

    private String ref() throws Exception {
        return write("ref.tsv","cell\tlabel\nr1\tB\nr2\tB\nr3\tZ\nr4\tZ\nr5\tA\nr6\tA\nr7\tA\nr8\tA\n");
    }
    private String levels() throws Exception { return write("levels.tsv","label\nunused\nZ\nB\nA\n"); }
    private String neighbors() throws Exception {
        return write("neighbors.tsv","cell\treference_cell\tdistance\nq\tr8\t1.2\nq\tr7\t1.1\nq\tr6\t1.0\nq\tr1\t0\nq\tr2\t0\nq\tr3\t0.5\nq\tr4\t0.6\nq\tr5\t0.8\n");
    }

    @Test void cpuClassifierUsesFiveAndBreaksTiesByCategoryCode() throws Exception {
        assertEquals(0,run("popv-vote","--reference",ref(),"--levels",levels(),"--neighbors",neighbors()));
        var lines=Files.readAllLines(dir.resolve("result/predictions.tsv"));
        assertEquals(List.of("cell\tprediction\tprobability","q\tZ\t0.4"),lines);
    }

    @Test void distanceWeightingRestrictsVotingToExactMatches() throws Exception {
        assertEquals(0,run("popv-vote","--reference",ref(),"--levels",levels(),"--neighbors",neighbors(),"--weights","distance"));
        assertEquals("q\tB\t1.0",Files.readAllLines(dir.resolve("result/predictions.tsv")).get(1));
    }

    @Test void distanceWeightingUsesReciprocalsOfFiveStoredDistances() throws Exception {
        String n=write("n.tsv","cell\treference_cell\tdistance\nq\tr5\t2\nq\tr2\t8\nq\tr1\t1\nq\tr4\t4\nq\tr3\t4\n");
        assertEquals(0,run("popv-vote","--reference",ref(),"--levels",levels(),"--neighbors",n,"--weights","distance"));
        var fields=Files.readAllLines(dir.resolve("result/predictions.tsv")).get(1).split("\t");
        assertEquals("B",fields[1]);assertEquals(1.125/2.125,Double.parseDouble(fields[2]),1e-12);
    }

    @Test void insufficientRowsFailWithNoPublishedPredictions() throws Exception {
        String n=write("n.tsv","cell\treference_cell\tdistance\nq\tr1\t2\n");
        assertEquals(2,run("popv-vote","--reference",ref(),"--levels",levels(),"--neighbors",n));
        assertFalse(Files.exists(dir.resolve("result/predictions.tsv")));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("at least five"));
    }
    private static String rows(String cell, String... references) {
        StringBuilder text = new StringBuilder();
        for (int i = 0; i < references.length; i++)
            text.append(cell).append('\t').append(references[i]).append('\t').append(i+1).append('\n');
        return text.toString();
    }

    @Test void separateGraphsJoinByIdAndTakeMaximumConfidenceIrrespectiveOfPredictedClass() throws Exception {
        String header = "cell\treference_cell\tdistance\n";
        String q1 = rows("q1","r1","r2","r3","r4","r5");
        String q2 = rows("q2","r3","r4","r5","r6","r7");
        String first = write("predict.tsv",header+q1+q2);
        String second = write("confidence.tsv",header+rows("q2","r1","r2","r3","r4","r8")
                +rows("q1","r5","r6","r7","r8","r1"));
        assertEquals(0,run("popv-vote","--reference",ref(),"--levels",levels(),"--neighbors",first,
                "--probability-neighbors",second));
        assertEquals(List.of("cell\tprediction\tprobability","q1\tZ\t0.8","q2\tA\t0.4"),
                Files.readAllLines(dir.resolve("result/predictions.tsv")));
    }

    @Test void absentQueryInSecondGraphRemovesPartialPredictions() throws Exception {
        String header = "cell\treference_cell\tdistance\n";
        String q1 = rows("q1","r1","r2","r3","r4","r5"), q2 = rows("q2","r5","r6","r7","r8","r1");
        assertEquals(2,run("popv-vote","--reference",ref(),"--levels",levels(),"--neighbors",write("first.tsv",header+q1+q2),
                "--probability-neighbors",write("second.tsv",header+q1)));
        assertFalse(Files.exists(dir.resolve("result/predictions.tsv")));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("Missing query q2"));
    }

    @Test void additionalQueryInSecondGraphFailsWithActionableDiagnostic() throws Exception {
        String header = "cell\treference_cell\tdistance\n";
        String q1 = rows("q1","r1","r2","r3","r4","r5"), q2 = rows("q2","r5","r6","r7","r8","r1");
        assertEquals(2,run("popv-vote","--reference",ref(),"--levels",levels(),"--neighbors",write("first.tsv",header+q1),
                "--probability-neighbors",write("second.tsv",header+q1+q2)));
        assertFalse(Files.exists(dir.resolve("result/predictions.tsv")));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("Extra query q2"));
    }
}
