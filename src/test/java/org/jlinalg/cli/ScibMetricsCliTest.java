/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScibMetricsCliTest {
    @TempDir Path dir;
    private int run(String op, String... args) {
        List<String> full = new ArrayList<>(List.of(op,"--edition","0.3.3","--out",dir.resolve("result").toString()));
        full.addAll(List.of(args));
        return ScibMetricsCli.run(full.toArray(String[]::new), System.out, System.err);
    }
    private String file(String name,String content) throws IOException { return Files.writeString(dir.resolve(name),content).toString(); }

    @Test void recomputesRawClassesAndDiscardsStaleAggregate() throws IOException {
        String table=file("raw.csv",",silhouette_label,other,graph_connectivity,Total\nA,0.4,,0.2,-8\nB,0.8,0.6,0.7,-9\nMetric Type,Bio conservation,Bio conservation,Batch correction,Aggregate score\n");
        assertEquals(0,run("aggregate","--table",table,"--scale","false"));
        List<String> lines=Files.readAllLines(dir.resolve("result/scores.tsv"));
        assertEquals("Embedding\tSilhouette label\tother\tGraph connectivity\tBatch correction\tBio conservation\tTotal",lines.get(0));
        assertEquals(.32,Double.parseDouble(lines.get(1).split("\t")[6]),1e-12);
        assertEquals(.7,Double.parseDouble(lines.get(2).split("\t")[6]),1e-12);
        assertEquals("Metric Type\tBio conservation\tBio conservation\tBatch correction\tAggregate score\tAggregate score\tAggregate score",lines.get(3));
    }

    @Test void constantNanAndNearConstantScaling() throws IOException {
        String table=file("raw.tsv","Embedding\tc\tn\tf\nA\t6\t1\tNaN\nB\t6\t1.0000000000000002\t0.25\nMetric Type\tBatch correction\tBio conservation\tBio conservation\n");
        assertEquals(0,run("aggregate","--table",table));
        var lines=Files.readAllLines(dir.resolve("result/scores.tsv")); var a=lines.get(1).split("\t"); var b=lines.get(2).split("\t");
        assertEquals(0,Double.parseDouble(a[1])); assertTrue(Double.isNaN(Double.parseDouble(a[3])));
        assertEquals(Math.ulp(1.),Double.parseDouble(b[2])); assertEquals(Math.ulp(1.)*.5,Double.parseDouble(b[5]));
    }

    @Test void missingClassFailsWithAction() throws IOException {
        String table=file("raw.csv","Embedding,x\nA,1\nMetric Type,Bio conservation\n");
        assertEquals(2,run("aggregate","--table",table));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("both Batch correction and Bio conservation"));
    }

    @Test void missingFileSkipsWithAction() throws IOException {
        assertEquals(3,run("aggregate","--table",dir.resolve("absent.tsv").toString()));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("Supply the --table file"));
    }

    @Test void pcrAlignsByCellAndUsesWeightedComponentVariance() throws IOException {
        String pre=file("pre.tsv","cell\tx\ty\na\t1\t1\nb\t1\t-1\nc\t-1\t1\nd\t-1\t-1\n");
        String post=file("post.tsv","cell\tu\nd\t-1\nb\t-1\nc\t1\na\t1\n");
        String meta=file("cells.tsv","cell\tbatch\nb\tA\na\tA\nd\tB\nc\tB\n");
        assertEquals(0,run("pcr","--pre",pre,"--post",post,"--metadata",meta,"--batch-col","batch","--precision","float64"));
        var lines=Files.readAllLines(dir.resolve("result/scores.tsv"));
        assertEquals(.5,Double.parseDouble(lines.get(1).split("\t")[1]),1e-12);
        assertEquals(0,Double.parseDouble(lines.get(2).split("\t")[1]),1e-12);
        assertEquals(1,Double.parseDouble(lines.get(3).split("\t")[1]),1e-12);
    }

    @Test void pcrReportsNegativeScaledAndSignedUnscaled() {
        double[][] pre={{1,2},{1,-2},{-1,2},{-1,-2}}, post={{1},{1},{-1},{-1}};
        var groups=new String[]{"x","x","y","y"}; var warnings=new ArrayList<String>();
        var clipped=ScibMetricsPcr.compare(pre,post,groups,true,null,true,true,warnings);
        assertEquals(.2,clipped.pre(),1e-5);assertEquals(1,clipped.post(),1e-5);assertEquals(0,clipped.comparison());
        assertTrue(warnings.stream().anyMatch(s->s.contains("increased")));
        var signed=ScibMetricsPcr.compare(pre,post,groups,true,null,false,true,warnings);
        assertEquals(.8,signed.comparison(),1e-5);
    }

    @Test void numericCovariateAndTruncatedPca() {
        double[][] x={{3,1},{3,-1},{-3,1},{-3,-1}};
        var r=ScibMetricsPcr.compare(x,x,new String[]{"2","2","-2","-2"},false,1,true,false,new ArrayList<>());
        assertEquals(1,r.pre(),1e-12);assertEquals(0,r.comparison(),1e-12);
    }

    @Test void rejectsMismatchedAndRepeatedCellAxes() throws IOException {
        String pre=file("pre.tsv","cell\tx\na\t1\nb\t2\n");
        String post=file("post.tsv","cell\tx\na\t1\nc\t3\n");
        String meta=file("cells.tsv","cell\tbatch\na\tA\nb\tB\n");
        assertEquals(2,run("pcr","--pre",pre,"--post",post,"--metadata",meta,"--batch-col","batch"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("missing cell b"));
        var duplicate=Path.of(file("dup.tsv","cell\tx\na\t1\na\t2\n"));
        assertThrows(IOException.class,()->ScibMetricsInputs.embedding(duplicate));
    }

    @Test void suppliedPartitionsThroughCli() throws IOException {
        String meta=file("cells.tsv","cell\ttruth\tpartition\nA\tx\tone\nB\tx\tone\nC\ty\ttwo\nD\ty\ttwo\n");
        assertEquals(0,run("agreement","--metadata",meta,"--label-col","truth","--cluster-col","partition"));
        var lines=Files.readAllLines(dir.resolve("result/scores.tsv"));
        assertEquals(1,Double.parseDouble(lines.get(1).split("\t")[1]),1e-12);
        assertEquals(1,Double.parseDouble(lines.get(2).split("\t")[1]),1e-12);
    }

    @Test void directedGraphAndStoredZeroPassThroughCli() throws IOException {
        String meta=file("cells.tsv","cell\ttype\tdonor\nc\ty\t1\nb\tx\t1\na\tx\t2\nd\ty\t2\n");
        String graph=file("g.mtx","%%MatrixMarket matrix coordinate real general\n4 4 4\n1 4 0\n4 1 1\n2 3 2\n3 2 2\n");
        assertEquals(0,run("connectivity","--cells",meta,"--metadata",meta,"--label-col","type","--distances",graph));
        assertEquals("graph_connectivity\t1.0",Files.readAllLines(dir.resolve("result/scores.tsv")).get(1));
    }

    @Test void lisiWritesRawScoresInTheSuppliedCellOrder() throws IOException {
        String meta=file("cells.tsv","cell\ttype\tdonor\nc\ty\t1\nb\tx\t1\na\tx\t2\nd\ty\t2\n");
        StringBuilder graph=new StringBuilder("%%MatrixMarket matrix coordinate real general\n4 4 16\n");
        for(int r=1;r<=4;r++) for(int c=1;c<=4;c++) graph.append(r+" "+c+" "+(r==c?0:1)+"\n");
        assertEquals(0,run("lisi","--cells",meta,"--metadata",meta,"--label-col","type","--batch-col","donor","--distances",file("g.mtx",graph.toString()),"--perplexity","2"));
        var rows=Files.readAllLines(dir.resolve("result/lisi.tsv"));
        assertEquals(List.of("cell","c","b","a","d"),rows.stream().map(s->s.split("\t")[0]).toList());
        assertEquals(3,rows.get(1).split("\t").length);
    }

    @Test void selectionCanOmitIneligibleBatchSilhouette() throws IOException {
        String x=file("x.tsv","cell\tx\na\t1\nb\t2\nc\t4\nd\t5\n");
        String meta=file("cells.tsv","cell\ttype\tdonor\na\tu\t1\nb\tu\t1\nc\tv\t2\nd\tv\t2\n");
        assertEquals(0,run("silhouettes","--embedding",x,"--metadata",meta,"--label-col","type","--batch-col","donor","--metrics","label,isolated"));
        assertEquals(3,Files.readAllLines(dir.resolve("result/scores.tsv")).size());
    }
    @Test void exactZeroBaselineUsesTheOriginalDivisionFailure() {
        double[][] pre={{-1},{1},{-1},{1}}, post={{-1},{1},{0},{2}};
        var group=new String[]{"A","A","B","B"};
        assertThrows(IllegalArgumentException.class,()->ScibMetricsPcr.compare(pre,post,group,true,1,true,true,new ArrayList<>()));
        assertEquals(0,ScibMetricsPcr.compare(pre,post,group,true,1,false,true,new ArrayList<>()).pre());
    }
    @Test void nativeRequiresTheValidatedEdition() throws IOException {
        String[] args={"aggregate","--edition","0.5.0","--out",dir.resolve("result").toString()};
        assertEquals(2,ScibMetricsCli.run(args,System.out,System.err));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("Native scoring implements edition 0.3.3"));
    }
}
