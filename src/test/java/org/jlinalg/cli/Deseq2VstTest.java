/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Deseq2Vst;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Deseq2VstTest {
    @TempDir Path tmp;
    private int serial;
    private static final String HEADER="fit\tparameter\tvalue\n";
    private static final String PARAM=HEADER+"parametric\tasymptDisp\t0.25\nparametric\textraPois\t1\n";
    private static final String INPUT="gene\ts2\ts1\nzero\t0\t0\nα\t1\t2\nβ\t4\t8\n";

    @Test void nativeEquationsIncludeZeroAndDoNotClip() {
        var f = Deseq2Vst.parametric(.25,1);
        assertEquals(1, f.applyAsDouble(0),1e-14);
        assertEquals(2, f.applyAsDouble(1),1e-14);
        assertEquals(-2, Deseq2Vst.mean(1).applyAsDouble(0),1e-14);
        assertEquals(1.3884838272612345, Deseq2Vst.mean(.25).applyAsDouble(1),1e-14);
        assertTrue(Double.isFinite(Deseq2Vst.mean(20).applyAsDouble(Double.MAX_VALUE)));
        assertEquals(30, f.applyAsDouble(1L<<30),1e-7);
    }

    @Test void rejectInvalidCountsAndFitCoefficients() {
        for (double bad : new double[]{Double.NaN,Double.POSITIVE_INFINITY,-1}) {
            assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.mean(bad));
            assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.parametric(1,bad));
            assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.mean(1).applyAsDouble(bad));
        }
        assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.mean(0));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.parametric(0,1));
    }

    @Test void strictThresholdStableOrderingAndRoundToEvenAtOneBasedIndex() {
        double[] means = {5,6,4,6,9,12};
        assertArrayEquals(new int[]{1,3,5},Deseq2Vst.subset(means,3));
        assertArrayEquals(new int[]{1},Deseq2Vst.subset(means,1));
        assertArrayEquals(new int[]{0,3,5},Deseq2Vst.subset(new double[]{6,7,8,9,10,11},3));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.subset(means,5));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.subset(means,0));
    }

    @Test void localCalibrationIncludesAllGenesAndBothExtrapolatedEnds() {
        double[] dispersion = new double[999];
        Arrays.fill(dispersion,.25);
        double[] means = {0,1,2,3,4,5,6,7,8,9,10};
        var local = Deseq2Vst.local(20,1.2,means,dispersion);
        assertEquals(Math.log(9.5)/Math.log(2),local.applyAsDouble(9.5),1e-11);
        assertEquals(Math.log(9.99)/Math.log(2),local.applyAsDouble(9.99),1e-11);
        assertTrue(local.applyAsDouble(0)<local.applyAsDouble(1));
        assertTrue(local.applyAsDouble(20)>local.applyAsDouble(19));
        assertEquals(20,Deseq2Vst.grid(20)[998],1e-12);
        assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.local(20,1,new double[]{5,5},dispersion));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.local(20,1,means,new double[998]));
        dispersion[7]=Double.NaN;
        assertThrows(IllegalArgumentException.class, () -> Deseq2Vst.local(20,1,means,dispersion));
    }

    private String write(String name,String text) throws IOException {
        return Files.writeString(tmp.resolve(name),text).toString();
    }

    private Path run(int expected,String data,String... options) throws IOException {
        Path dest = tmp.resolve("run"+(++serial));
        var args = new ArrayList<>(List.of("deseq2-normalize","vst","--counts",write("counts.tsv",data),
                "--out",dest.toString(),"--no-log","--no-config"));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        var stream = new PrintStream(bytes);
        assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),bytes::toString);
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
        if (expected != 0) {
            String label = expected==3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(label),bytes::toString);
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(label));
            try (var paths=Files.list(dest)) {
                assertTrue(paths.noneMatch(p->Files.isDirectory(p) || p.toString().endsWith(".tsv")));
            }
        }
        return dest;
    }

    @Test void suppliedFactorsPreserveIdsOrderAndAllZeroGenes() throws IOException {
        String f = write("factors.tsv","sample\tsize_factor\tselected_gene_entries\ns2\t1\t2\ns1\t2\t2\n");
        var dir = run(0,INPUT,"--trend",write("trend.tsv",PARAM),"--factors",f);
        var rows = Files.readAllLines(dir.resolve("vst.tsv"));
        assertEquals("gene\ts2\ts1",rows.get(0));
        assertEquals("zero",rows.get(1).split("\t")[0]);
        assertEquals("α",rows.get(2).split("\t")[0]);
        assertEquals("β",rows.get(3).split("\t")[0]);
        for (int i=1;i<=2;i++) {
            assertEquals(i,Double.parseDouble(rows.get(i).split("\t")[1]),1e-12);
            assertEquals(i,Double.parseDouble(rows.get(i).split("\t")[2]),1e-12);
        }
        assertFalse(Files.exists(dir.resolve("private")));
    }

    @Test void datasetPoscountsCentersFactorsWithoutChangingTheMatrixHelper() throws IOException {
        var dir = run(0,"gene\ts1\ts2\nA\t4\t0\nB\t0\t9\nC\t0\t0\n",
                "--type","poscounts","--trend",write("trend.tsv",PARAM));
        var rows = Files.readAllLines(dir.resolve("size-factors.tsv"));
        assertEquals(2/Math.sqrt(6),Double.parseDouble(rows.get(1).split("\t")[1]),1e-12);
        assertEquals(3/Math.sqrt(6),Double.parseDouble(rows.get(2).split("\t")[1]),1e-12);
    }

    @Test void nativeReplaysItsOwnTrendAndFactors() throws IOException {
        var dir=run(0,INPUT,"--trend",write("trend.tsv",HEADER+"mean\tmean\t1\n"));
        var other=run(0,INPUT,"--trend",dir.resolve("trend.tsv").toString(),
                "--factors",dir.resolve("size-factors.tsv").toString());
        assertEquals(-1,Files.mismatch(dir.resolve("vst.tsv"),other.resolve("vst.tsv")));
        assertTrue(Files.readString(dir.resolve("vst.tsv")).contains("zero\t-2.0\t-2.0"));
    }

    @Test void wrongIdsOrIllFormedInputsPublishNoMatrix() throws IOException {
        String t = write("t",PARAM);
        for (String f : List.of("s1\t1\ns2\t1\n","s2\t1\n","s2\t0\ns1\t2\n","s2\t1\ns1\tNaN\n"))
            run(2,INPUT,"--trend",t,"--factors",write("f","sample\tsize_factor\n"+f));
        for (String text : List.of(INPUT.replace("β","α"),INPUT.replace("s1","s2"),INPUT.replace("8","8.1"),
                INPUT.replace("8","-1"),INPUT.replace("8","2147483648")))
            run(2,text,"--trend",t);
        for (String text : List.of(PARAM.replace("extraPois","other"),PARAM.replace("extraPois","asymptDisp"),
                PARAM.replace("0.25","NaN"),PARAM.replace("0.25","-1"),HEADER+"local\td1\t1\n"))
            run(2,INPUT,"--trend",write("bad",text));
    }

    @Test void noSilentModeChangesOrUnavailableFallback() throws IOException {
        String t=write("trend.tsv",PARAM);
        run(2,INPUT,"--trend",t,"--fit","local");
        run(2,INPUT,"--trend",t,"--nsub","1");
        run(2,INPUT,"--trend",t,"--type","ratio","--factors",t);
        run(3,INPUT,"--fit","parametric");
        run(3,INPUT,"--fit","mean","--rscript",tmp.resolve("missing").toString());
        run(3,INPUT,"--trend",tmp.resolve("missing").toString());
        run(2,INPUT,"--fit","mean","--groups",write("groups","sample\tgroup\ns2\tA\ns1\tB\n"));
    }
}
