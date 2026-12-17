/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class SnapseedCliTest {
    @TempDir Path dir;
    private static final String CELLS="""
            cell\tcluster\tG1\tG2
            a\tL\t1\t3
            b\tL\t1\t0
            c\tL\t1\t0
            d\tL\t1\t0
            e\tL\t1\t0
            f\tR\t2\t0
            g\tR\t2\t0
            h\tR\t2\t0
            i\tR\t2\t0
            j\tR\t2\t0
            """;
    private static final String TREE="First: {marker_genes: [G1]}\nSecond: {marker_genes: [G2]}\n";

    private Path run(int code,String cells,String markers,String... extra) throws Exception {
        Path out=dir.resolve("result");
        var paths=new ArrayList<>(List.of("annotate","--expression",
                Files.writeString(dir.resolve("cells.tsv"),cells).toString(),"--markers",
                dir.resolve("markers.yaml").toString(),"--out",out.toString()));
        if (markers!=null) Files.writeString(dir.resolve("markers.yaml"),markers);
        paths.addAll(Arrays.asList(extra));
        try (var sink=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(code,SnapseedCli.run(paths.toArray(String[]::new),sink,sink));
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (code!=0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("assignments.tsv")));
            assertFalse(Files.exists(out.resolve("cells.tsv")));
        }
        return out;
    }

    @Test void notebookAveragesEvenWhenAucZero() throws Exception {
        Path out=run(0,CELLS,TREE);
        try (var t=AnalysisFileSupport.open(out.resolve("metrics.tsv"),"cluster","class")) {
            var r=t.getRecords().get(0);
            assertEquals("First",r.get("class"));
            assertEquals("0.0",r.get("auc"));
            assertEquals("0.5",r.get("score"));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("product"));
    }

    @Test void reportedProductChangesWinner() throws Exception {
        Path out=run(0,CELLS,TREE,"--rule","product");
        try (var t=AnalysisFileSupport.open(out.resolve("metrics.tsv"),"class","score")) {
            var r=t.getRecords().get(0);
            assertEquals("Second",r.get("class"));
            assertEquals(.12,Double.parseDouble(r.get("score")),1e-6);
        }
    }

    @Test void independentMaximaAndTiedRanks() throws Exception {
        Path out=run(0,CELLS,"Both: {marker_genes: [G1, G1, G2]}\n");
        try (var t=AnalysisFileSupport.open(out.resolve("metrics.tsv"),"score","auc","expr")) {
            var r=t.getRecords().get(0);
            assertEquals(.6,Double.parseDouble(r.get("auc")),1e-6);
            assertEquals("1.0",r.get("expr"));
            assertEquals(.8,Double.parseDouble(r.get("score")),1e-6);
        }
    }

    @Test void equalScoresUseSortedLabelAndZeroDisablesMask() throws Exception {
        Path out=run(0,CELLS,"Z: {marker_genes: [G2]}\nA: {marker_genes: [G2]}\n");
        try (var t=AnalysisFileSupport.open(out.resolve("metrics.tsv"),"ties","expr")) {
            var r=t.getRecords().get(1);
            assertEquals("2",r.get("ties"));
            assertEquals("0.0",r.get("expr"));
        }
        try (var t=AnalysisFileSupport.open(out.resolve("assignments.tsv"),"level_1")) {
            assertEquals("A",t.getRecords().get(1).get("level_1"));
        }
    }

    @Test void recursiveComparisonsUseOnlyRoutedClusters() throws Exception {
        String cells="cell\tcluster\tx\ty\tz\na\t1\t2\t0\t1\nb\t2\t2\t0\t2\nc\t3\t0\t1\t3\n";
        String hierarchy="P:\n  marker_genes: [x]\n  subtypes:\n    A: {marker_genes: [z]}\nQ: {marker_genes: [y]}\n";
        Path out=run(0,cells,hierarchy);
        try (var t=AnalysisFileSupport.open(out.resolve("metrics.tsv"),"class","auc")) {
            var rows=t.getRecords();
            assertEquals(5,rows.size());
            assertEquals("A",rows.get(3).get("class"));
            assertEquals("1.0",rows.get(3).get("auc"));
        }
        try (var t=AnalysisFileSupport.open(out.resolve("cells.tsv"),"level_2")) {
            assertEquals("Q",t.getRecords().get(2).get("level_2"));
        }
    }

    @Test void singletonRetainsOriginalUndefinedMetricAndWarning() throws Exception {
        Path out=run(0,CELLS.replace("\tR\t","\tL\t"),TREE);
        try (var t=AnalysisFileSupport.open(out.resolve("metrics.tsv"),"score","auc")) {
            var r=t.getRecords().get(0);
            assertEquals("NaN",r.get("score"));
            assertEquals("NaN",r.get("auc"));
            assertEquals("First",r.get("class"));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("undefined AUROC"));
    }

    @Test void thresholdStrictAndMissingMarkerRecorded() throws Exception {
        Path out=run(0,CELLS,"Only: {marker_genes: [G1, Absent]}\n","--min-expr","1");
        try (var t=AnalysisFileSupport.open(out.resolve("assignments.tsv"),"level_1")) {
            assertEquals("",t.getRecords().get(0).get("level_1"));
        }
        assertTrue(Files.readString(out.resolve("missing-markers.tsv")).contains("Absent"));
    }

    @Test void thresholdComparedAtDetectionPrecision() throws Exception {
        Path out=run(0,CELLS,"Only: {marker_genes: [G2]}\n","--min-expr","0.2");
        try (var t=AnalysisFileSupport.open(out.resolve("assignments.tsv"),"level_1")) {
            assertEquals("",t.getRecords().get(0).get("level_1"));
        }
    }
    @Test void duplicateCellRejected() throws Exception { run(2,CELLS+"a\tL\t1\t1\n",TREE); }
    @Test void negativeExpressionRejected() throws Exception { run(2,CELLS.replace("3","-1"),TREE); }
    @Test void nonfiniteRejected() throws Exception { run(2,CELLS.replace("3","NaN"),TREE); }
    @Test void emptyIntersectionRejected() throws Exception { run(2,CELLS,"X: {marker_genes: [absent]}\n"); }
    @Test void missingHierarchySkipped() throws Exception { run(3,CELLS,null); }
    @Test void duplicateYamlClassRejected() throws Exception { run(2,CELLS,TREE+TREE); }
    @Test void invalidThresholdRejected() throws Exception { run(2,CELLS,TREE,"--min-expr","1.25"); }
}
