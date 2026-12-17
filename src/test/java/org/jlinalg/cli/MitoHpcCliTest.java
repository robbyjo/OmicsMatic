/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class MitoHpcCliTest {
    @TempDir Path dir;
    static final String Q = "id\tdepth\tfraction\tminimum\tmean\tcopy_number\tdiscordant_max\tnumt_max\thaplocheck\tcontamination\n";
    static final String PASS = "a\t50\t0.05\t100\t500\t75\t1\t1\tYES\t0.03\n";
    static final String S = "id\tdegree\tn00\tn01\tn02\tn10\tn11\tn12\tn20\tn21\tn22\n";
    static final String ROW = "p\t2\t4\t1\t0\t2\t3\t0\t0\t0\t0\n";
    static final String C = "degree\tside\tmvs\n";
    static final String REF = C+"2\tmaternal\t0.5\n2\tmaternal\t0.8\n2\tpaternal\t0.5\n2\tpaternal\t0.4\n";
    String read(String file) throws Exception {
        return Files.readString(dir.resolve("out").resolve(file)).replace("\r\n","\n");
    }
    private void run(String op, int code, String text, String...reference) throws Exception {
        Path input=dir.resolve("in.tsv.gz");
        if (text!=null) {
            try (var f=new GZIPOutputStream(Files.newOutputStream(input))) {
                f.write(text.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        }
        Path out=dir.resolve("out");
        var args=new ArrayList<>(List.of(op,"--input",input.toString(),"--out",out.toString()));
        if(reference.length>0) {
            Path r=dir.resolve("ref.tsv");
            if(!reference[0].equals("absent")) Files.writeString(r,reference[0]);
            args.addAll(List.of("--reference",r.toString()));
        }
        var log=new ByteArrayOutputStream();
        try(var stream=new PrintStream(log)) {
            int exit=MitoHpcCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,exit,log.toString());
        }
        assertEquals(code==0,Files.exists(out.resolve("summary.tsv")));
        assertEquals(code==0,Files.exists(out.resolve(op+".tsv")));
        if(code!=0) {
            String status=code==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(status));
            assertTrue(read("WARNINGS.md").contains(status));
            assertFalse(Files.exists(out.resolve("calibration.tsv")));
        }
    }
    private String[] row(String name,int n)throws Exception {
        return read(name+".tsv").lines().toList().get(n).split("\t");
    }

    @Test void retainsLowerBoundary() throws Exception {
        run("quality",0,Q+PASS);
        assertEquals("0.05",row("quality",2)[3]);
        assertEquals("below-cutoff",row("quality",3)[2]);
        assertEquals("false",row("quality",1)[10]);
    }
    @Test void strictUpperBoundary() throws Exception {
        run("quality",0,Q+PASS.replace("0.05","0.97"));
        assertEquals("partial",row("quality",1)[2]);
        assertEquals("full",row("quality",2)[2]);
        assertEquals("1",row("quality",2)[3]);
    }
    @Test void missingDepthFailsFilter() throws Exception {
        run("quality",0,Q+PASS.replace("\t50\t","\t49\t"));
        assertEquals("low-depth",row("quality",1)[2]);
        assertEquals("NA",row("quality",1)[3]);
    }
    @Test void flaggedSummaryStillCounted() throws Exception {
        run("quality",0,Q+"x\t100\t0.4\t99\t499\t20\t2\t2\tYES\t0.051\n");
        assertArrayEquals(new String[]{"x","3","partial","0.4","true","true","true","true","true","true","true"},row("quality",1));
        assertEquals("false",row("quality",3)[9]);
        assertTrue(read("summary.tsv").contains("flagged_retained_10\t1"));
    }
    @Test void noFlagContamination()throws Exception {
        run("quality",0,Q+PASS.replace("YES\t0.03","NO\t0.5"));
        assertEquals("false",row("quality",1)[9]);
    }
    @Test void copyBoundary()throws Exception {
        run("quality",0,Q+PASS.replace("\t75\t","\t50\t"));
        assertEquals("true",row("quality",1)[6]);
        assertEquals("false",row("quality",2)[6]);
    }
    @Test void textualZeroBehavior() throws Exception {
        run("quality",0,Q+"x\t100\t0\t0\t0\t0\t0\t0\tNO\t0\ny\t100\t0.0\t0\t0.0\t0.0\t0\t0\tNO\t0\n");
        assertEquals("full",row("quality",1)[2]);
        assertEquals("false",row("quality",1)[4]);
        assertEquals("false",row("quality",1)[6]);
        assertEquals("below-cutoff",row("quality",4)[2]);
        assertEquals("true",row("quality",4)[4]);
        assertEquals("true",row("quality",4)[6]);
        assertTrue(read("WARNINGS.md").contains("Literal 0"));
    }
    @Test void twoDenominators() throws Exception {
        run("sharing",0,S+ROW);
        var r=row("sharing",1);
        assertEquals("10",r[2]); assertEquals("6",r[3]); assertEquals("3",r[4]);
        assertEquals("0.3",r[5]); assertEquals("0.5",r[6]); assertEquals("NA",r[7]);
    }
    @Test void twoNotBinary()throws Exception {
        run("sharing",0,S+"p\t3\t0\t0\t0\t0\t1\t1\t0\t2\t2\n");
        assertEquals("NA",row("sharing",1)[5]);
        assertEquals("0.5",row("sharing",1)[6]);
    }
    @Test void emptyUnion()throws Exception {
        run("sharing",0,S+"p\t2\t10\t0\t0\t0\t0\t0\t0\t0\t0\n",REF);
        assertEquals("0.0",row("sharing",1)[5]);
        assertEquals("NA",row("sharing",1)[6]);
        assertEquals("NA",row("sharing",1)[8]);
        assertTrue(read("WARNINGS.md").contains("Empty unions"));
    }
    @Test void tiedValuesIncluded()throws Exception {
        run("sharing",0,S+ROW,REF);
        assertEquals(2.0/3,Double.parseDouble(row("sharing",1)[7]),1e-15);
        assertEquals(2.0/3,Double.parseDouble(row("sharing",1)[8]),1e-15);
        assertEquals("false",row("sharing",1)[10]);
    }
    @Test void clippedTail()throws Exception {
        run("sharing",0,S+"p\t2\t0\t0\t0\t0\t1\t0\t0\t0\t0\n",REF);
        assertEquals("1.0",row("sharing",1)[7]); assertEquals("true",row("sharing",1)[10]);
    }
    @Test void outliersBySide()throws Exception {
        run("sharing",0,S+ROW,C+"2\tmaternal\t1\n".repeat(8)+"2\tmaternal\t0\n2\tpaternal\t0.4\n");
        assertEquals("8",row("calibration",1)[3]);
        assertEquals("1.0",row("sharing",1)[7]);
    }
    @Test void unevenWeights()throws Exception {
        run("sharing",0,S+ROW,C+"2\tmaternal\t0.5\n".repeat(7)+"2\tpaternal\t0.5\n");
        assertEquals("0.5",row("sharing",1)[9]);
    }
    @Test void referenceMissing()throws Exception {run("sharing",3,S+ROW,"absent");}
    @Test void noInput()throws Exception {run("quality",3,null);}
    @Test void emptyTable()throws Exception {run("sharing",2,S);}
    @Test void duplicateId()throws Exception {run("quality",2,Q+PASS+PASS);}
    @Test void missingSide()throws Exception {run("sharing",2,S+ROW,C+"2\tmaternal\t0.2\n");}
    @Test void mismatchedDegree()throws Exception {run("sharing",2,S+ROW,REF.replace("2\t","3\t"));}
    @Test void invalidMean()throws Exception {run("quality",2,Q+PASS.replace("500","99"));}
    @Test void emptyMatrix()throws Exception {run("sharing",2,S+"p\t3\t0\t0\t0\t0\t0\t0\t0\t0\t0\n");}
    @ParameterizedTest @ValueSource(strings={"NA","-2","0e-5","1.01","NaN","Infinity"})
    void invalidFraction(String s)throws Exception {run("quality",2,Q+PASS.replace("0.05",s));}
    @ParameterizedTest @ValueSource(strings={"0","1","5","bad"})
    void badDegree(String s)throws Exception {run("sharing",2,S+ROW.replaceFirst("2",s));}
}
