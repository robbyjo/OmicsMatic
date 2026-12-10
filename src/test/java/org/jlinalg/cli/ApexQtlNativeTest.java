/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ApexQtlNativeTest {
    @TempDir Path root;
    private static final String HEADER="gene\tstudy\tbuild\tvariant\tn\tnull_df\tnull_rss\tscore\tvariance\n";
    private static final String COV="gene\tstudy\tvariant1\tvariant2\tcovariance\n";
    private static final String A="1:100:A:C", B="1:200:G:T", REV="1:100:C:A", EXTRA="1:300:A:T";
    private static String row(String g,String s,String key,int n,int df,double rss,double u,double v) {
        return String.join("\t",g,s,"GRCh38",key,""+n,""+df,""+rss,""+u,""+v)+"\n";
    }
    private Path file(String name,String text) throws IOException {return Files.writeString(root.resolve(name),text);}
    private Path scores() throws IOException {
        return file("scores",HEADER+row("G","A",A,101,99,198,50,50)+row("G","A",B,101,99,198,40,60)
              +row("G","A",EXTRA,101,99,198,10,20)+row("G","B",REV,71,69,207,-37.5,25)
              +row("G","B",B,71,69,207,42,40));
    }
    private Path cov() throws IOException {
        return file("cov",COV+"G\tA\t"+A+"\t"+B+"\t20\nG\tB\t"+REV+"\t"+B+"\t-10\n");
    }
    private int run(String... flags) {
        try(var out=new PrintStream(OutputStream.nullOutputStream())) {return ApexQtlCli.run(flags,out,out);}
    }
    @Test void pooledNullMseMarginalIncludesLastSharedMarkerAndAlignsAlt() throws Exception {
        Path out=root.resolve("out");
        assertEquals(0,run("marginal","--scores",scores().toString(),"--weight","ivw0","--out",out.toString()));
        List<String> lines=Files.readAllLines(out.resolve("marginal.tsv"));
        assertEquals(3,lines.size());String[] a=lines.get(1).split("\t");
        double score=0.5*50+37.5/3,v=0.5*50+25.0/3,beta=score/v;
        assertEquals(beta,Double.parseDouble(a[8]),1e-12);
        assertEquals(Math.sqrt((168-score*beta)/(167*v)),Double.parseDouble(a[9]),1e-12);
        assertEquals("167",a[6]);assertTrue(lines.get(2).contains(B));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("only some contributing studies"));
    }
    @Test void residualMseIvw1UsesStudyAlternativeVariances() throws Exception {
        Path out=root.resolve("out");
        assertEquals(0,run("marginal","--scores",scores().toString(),"--out",out.toString()));
        String[] a=Files.readAllLines(out.resolve("marginal.tsv")).get(1).split("\t");
        double w1=98.0/(198-50),w2=68.0/(207-37.5*37.5/25),den=w1*50+w2*25;
        assertEquals((w1*50+w2*37.5)/den,Double.parseDouble(a[8]),1e-12);
        assertEquals(Math.sqrt(1/den),Double.parseDouble(a[9]),1e-12);
    }
    @Test void twoSignalsUseJointCommonEffectsAndResidualDf() throws Exception {
        Path out=root.resolve("out");
        assertEquals(0,run("stepwise","--scores",scores().toString(),"--covariance",cov().toString(),
                           "--backward","--pvalue","0.2","--out",out.toString()));
        List<String> hits=Files.readAllLines(out.resolve("signals.tsv"));
        assertEquals(3,hits.size());
        double a=25+25.0/3,c=10+10.0/3,b=30+40.0/3,x=25+37.5/3,y=20+42.0/3;
        for(String line:hits.subList(1,3)) {
            String[] f=line.split("\t");boolean first=f[2].equals(A);
            assertEquals(first ? (b*x-c*y)/(a*b-c*c) : (a*y-c*x)/(a*b-c*c),Double.parseDouble(f[13]),1e-12);
            assertEquals("166",f[17]);assertEquals("true",f[18]);
        }
    }
    @Test void weakFirstLeadIsFlaggedAndPerfectLdIsPruned() throws Exception {
        String score=HEADER+row("G","A",A,52,50,60,0.1,30)+row("G","A",B,52,50,60,0.1,30);
        Path out=root.resolve("out");
        assertEquals(0,run("stepwise","--scores",file("s",score).toString(),"--covariance",
              file("c",COV+"G\tA\t"+A+"\t"+B+"\t30\n").toString(),"--out",out.toString()));
        List<String> hits=Files.readAllLines(out.resolve("signals.tsv"));
        assertEquals(2,hits.size());assertEquals(A,hits.get(1).split("\t")[2]);
        assertEquals("false",hits.get(1).split("\t")[18]);assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("first lead"));
    }
    @Test void invalidJointGramAndIncompleteOrReorientedPairsAreRejected() throws Exception {
        Path s=scores();
        for(String name:List.of("incomplete","wrong","incompatible")) {
            String c=COV+"G\tA\t"+A+"\t"+B+"\t20\n";
            if(name.equals("wrong"))c+="G\tB\t"+A+"\t"+B+"\t-10\n";
            if(name.equals("incompatible"))c+="G\tB\t"+REV+"\t"+B+"\t31.62\n";
            Path out=root.resolve(name);
            assertEquals(2,run("stepwise","--scores",s.toString(),"--covariance",file("c"+name,c).toString(),"--out",out.toString()));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));assertFalse(Files.exists(out.resolve("signals.tsv")));
        }
    }
    @Test void handlesZeroScoresAndMonomorphicIvw1AndRejectsDuplicateOrientation() throws Exception {
        Path s=file("zero",HEADER+row("G","A",A,20,18,50,0,0)+row("G","A",B,20,18,50,0,12));
        Path out=root.resolve("out");assertEquals(0,run("marginal","--scores",s.toString(),"--out",out.toString()));
        List<String> rows=Files.readAllLines(out.resolve("marginal.tsv"));
        assertTrue(rows.get(1).endsWith("ZERO_COHORT_VARIANCE"));assertEquals(1,Double.parseDouble(rows.get(2).split("\t")[10]));
        s=file("dup",HEADER+row("G","A",A,20,18,50,0,1)+row("G","A",REV,20,18,50,0,1));
        assertEquals(2,run("marginal","--scores",s.toString(),"--out",root.resolve("bad").toString()));
    }
    @Test void backwardEliminatesAProxyWhenBothCausalPredictorsEnter() throws Exception {
        String score=HEADER+row("G","A",A,102,100,250,130,100)
                +row("G","A",B,102,100,250,100,100)+row("G","A",EXTRA,102,100,250,100,100);
        String cross=COV+"G\tA\t"+A+"\t"+B+"\t65\nG\tA\t"+A+"\t"+EXTRA+"\t65\nG\tA\t"+B+"\t"+EXTRA+"\t0\n";
        Path out=root.resolve("backward");
        assertEquals(0,run("stepwise","--scores",file("scores",score).toString(),"--covariance",file("cov",cross).toString(),
                "--rsq","0.95","--pvalue","0.1","--backward","--out",out.toString()));
        List<String> trace=Files.readAllLines(out.resolve("selection.tsv"));
        assertTrue(trace.contains("G\t4\tDROP\t"+A));
        List<String> hits=Files.readAllLines(out.resolve("signals.tsv"));
        assertEquals(3,hits.size());
        for (String hit:hits.subList(1,3)) assertEquals(1.0,Double.parseDouble(hit.split("\t")[13]),1e-12);
    }
}
