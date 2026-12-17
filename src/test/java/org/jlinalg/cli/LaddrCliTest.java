/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class LaddrCliTest {
    @TempDir Path dir;
    private static final String HEAD="gene_id\tbin_id\ta\tb\tc\td\n";
    private static final String A="A\tb1\t0\t2\t4\t6\n";

    Path file(String name,String value) throws Exception {
        return Files.writeString(dir.resolve(name),value);
    }

    Path run(String tag,int status,String command,Path input,String... options) throws Exception {
        var dest=dir.resolve(tag);
        var args=new ArrayList<>(List.of(command,"--input",input.toString(),"--out",dest.toString()));
        args.addAll(Arrays.asList(options));
        var log=new ByteArrayOutputStream();
        var stream=new PrintStream(log);
        assertEquals(status,LaddrCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        if (status!=0) {
            var marker=status==3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            for (String product:List.of("phenotypes","model","components","genes"))
                assertFalse(Files.exists(dest.resolve(product+".tsv")));
        }
        return dest;
    }

    Path fit(String rows,String... options) throws Exception {
        return run("fit",0,"fit",file("data.tsv",HEAD+rows),options);
    }

    double[] scores(Path dest) throws Exception {
        String[] row=Files.readAllLines(dest.resolve("phenotypes.tsv")).get(1).split("\t");
        return Arrays.stream(row).skip(2).mapToDouble(Double::parseDouble).toArray();
    }

    @Test void populationScaleAndTrainingMeanAppliedToNewSamples() throws Exception {
        Path trained=fit(A+"A\tconstant\t3\t3\t3\t3\n");
        double d=Math.sqrt(5);
        assertArrayEquals(new double[]{-3/d,-1/d,1/d,3/d},scores(trained),1e-13);
        Path input=file("holdout.tsv","gene_id\tbin_id\tq\tr\nA\tunused\t8\t8\nA\tb1\t9\t13\n");
        Path target=run("target",0,"transform",input,"--model",trained.resolve("model.tsv").toString());
        assertArrayEquals(new double[]{6/d,10/d},scores(target),1e-13);
        assertFalse(Files.exists(target.resolve("model.tsv")));
    }

    @Test void depthScalingMedianAndLog2Offset() throws Exception {
        Path depths=file("depths","sample_id\ttotal\nd\t4\na\t1\nc\t3\nb\t2\n");
        var out=fit("A\tz\t0\t6.4\t28.8\t89.6\n","--depths",depths.toString());
        double d=Math.sqrt(1.25);
        assertArrayEquals(new double[]{-1.5/d,-0.5/d,0.5/d,1.5/d},scores(out),1e-13);
    }

    @Test void cutoffUsesStrictlyAboveMinimumAndFloorsSampleFraction() throws Exception {
        var x=file("odd.tsv","gene_id\tbin_id\ta\tb\tc\td\te\n"+
                "A\t1\t3\t3\t3\t3\t4\nB\t1\t3\t3\t3\t4\t4\n");
        var out=run("out",0,"fit",x);
        var audit=Files.readString(out.resolve("genes.tsv"));
        assertTrue(audit.contains("A\t1\t1\t0\t0\t0\t0\tbelow_expression"));
        assertTrue(audit.contains("B\t1\t2\t0\t0\t1\t1\tok"));
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void repeatedSpectrumHasWarningAndCapIsOptional() throws Exception {
        var out=fit("A\tu\t-1\t-1\t1\t1\nA\tv\t-1\t1\t-1\t1\n","--variance","0","--max-pcs","0");
        var rows=Files.readAllLines(out.resolve("components.tsv"));
        assertEquals(3,rows.size());
        assertEquals(0.5,Double.parseDouble(rows.get(1).split("\t")[3]),1e-12);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("repeated"));
    }

    @Test void capped() throws Exception {
        var out=fit(A+"A\tb2\t2\t0\t0\t1\n","--max-pcs","1","--variance","1");
        assertEquals(2,Files.readAllLines(out.resolve("components.tsv")).size());
    }

    @Test void perGeneOlsRefitAndMatchingSampleNames() throws Exception {
        var x=file("x","gene_id\tbin_id\ta\tb\tc\td\te\tf\tg\th\n"+
                "A\tu\t-9\t-11\t-9\t-11\t11\t9\t11\t9\nB\tv\t0\t1\t2\t3\t4\t5\t6\t7\n");
        var k=file("k","gene_id\tphenotype_id\th\ta\tb\tc\td\te\tf\tg\nA\tk1\t1\t-1\t-1\t-1\t-1\t1\t1\t1\n");
        Path out=run("ok",0,"fit",x,"--kdp",k.toString(),"--kdp-pcs","0");
        assertArrayEquals(new double[]{1,-1,1,-1,1,-1,1,-1},scores(out),1e-12);
        assertTrue(Files.readString(out.resolve("genes.tsv")).contains("B\t1\t7\t0\t0\t1\t1\tok"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("matching KDPs"));
        run("mode",2,"transform",x,"--model",out.resolve("model.tsv").toString());
    }

    @Test void noSignificantPredictorsLeavesBinUnchanged() throws Exception {
        Path k=file("k",HEAD.replace("bin_id","phenotype_id")+"A\tp\t1\t-1\t-1\t1\n");
        var out=fit(A,"--kdp",k.toString(),"--kdp-pcs","0");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No bins were residualized"));
        assertEquals(-3/Math.sqrt(5),scores(out)[0],1e-12);
    }

    @Test void saturatedDesign() throws Exception {
        var k=file("k",HEAD.replace("bin_id","phenotype_id")+
                "A\tx\t1\t0\t0\t0\nA\ty\t0\t1\t0\t0\nA\tz\t0\t0\t1\t0\n");
        run("bad",2,"fit",file("data",HEAD+A),"--kdp",k.toString(),"--kdp-pcs","0");
    }

    @Test void rejectNegativeRawValue() throws Exception {
        var d=file("d","sample_id\ttotal\na\t1\nb\t2\nc\t3\nd\t4\n");
        run("bad",2,"fit",file("data",HEAD+"A\tx\t-1\t2\t3\t4\n"),"--depths",d.toString());
    }

    @Test void sampleIdMismatch() throws Exception {
        var k=file("k","gene_id\tphenotype_id\ta\tb\tc\te\nA\tx\t1\t2\t3\t4\n");
        run("bad",2,"fit",file("data",HEAD+A),"--kdp",k.toString(),"--kdp-pcs","0");
    }

    @Test void missingModelForOneGeneAndTargetFilter() throws Exception {
        var out=fit(A+"B\tb1\t0\t1\t2\t3\nC\tb1\t0\t1\t2\t3\n");
        var rows="B\tb1\t1\t2\t3\t4\nC\tb1\t1\t1\t1\t2\nD\tb1\t2\t3\t4\t5\n";
        var hold=run("target",0,"transform",file("hold",HEAD+rows),"--model",out.resolve("model.tsv").toString());
        var audit=Files.readString(hold.resolve("genes.tsv"));
        assertTrue(audit.contains("C\t1\t1\t0\t0\t0\t0\tbelow_expression"));
        assertTrue(audit.contains("D\t1\t3\t0\t0\t0\t0\tno_model"));
        assertEquals(1.5/Math.sqrt(1.25),scores(hold)[2],1e-13);
    }

    @Test void rejectMissingFeature() throws Exception {
        var out=fit(A);
        run("wrong",2,"transform",file("x",HEAD+A.replace("b1","b9")),"--model",out.resolve("model.tsv").toString());
    }

    @Test void rejectCorruptModel() throws Exception {
        var path=fit(A).resolve("model.tsv");
        var lines=Files.readAllLines(path);
        var data=lines.get(1).split("\t");
        data[6]="0.2";
        Path corrupt=file("bad",lines.get(0)+"\n"+String.join("\t",data)+"\n");
        run("wrong",2,"transform",dir.resolve("data.tsv"),"--model",corrupt.toString());
    }

    @Test void skipMissingInput() throws Exception { run("s",3,"fit",dir.resolve("absent")); }
    @Test void skipMissingModel() throws Exception {
        run("s",3,"transform",file("data",HEAD+A),"--model",dir.resolve("absent").toString());
    }

    @ParameterizedTest @ValueSource(strings={"","A\tb1\t0\tNaN\t1\t2\n","A\tb1\t0\tInfinity\t1\t2\n",
            "A\tb1\t1\t2\t3\n","A\tb1\t5\t5\t5\t5\n",A+A,A+"C\tb2\t1\t1\t2\t3\n"+A})
    void rejectBadMatrix(String rows) throws Exception { run("bad",2,"fit",file("data",HEAD+rows)); }

    @ParameterizedTest @ValueSource(strings={"--variance,1.2","--max-pcs,-1","--min-expressed,-0.1","--kdp-pcs,2"})
    void rejectBadParameters(String arg) throws Exception { run("bad",2,"fit",file("data",HEAD+A),arg.split(",")); }

    @ParameterizedTest @ValueSource(strings={"a\t0\n","a\t1\na\t2\n","a\t1\nb\t1\nc\t1\nx\t1\n"})
    void rejectBadTotals(String rows) throws Exception {
        run("bad",2,"fit",file("data",HEAD+A),"--depths",file("depths","sample_id\ttotal\n"+rows).toString());
    }
}
