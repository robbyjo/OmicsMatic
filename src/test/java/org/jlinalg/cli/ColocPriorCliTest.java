/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import javax.xml.parsers.DocumentBuilderFactory;

import static org.junit.jupiter.api.Assertions.*;

class ColocPriorCliTest {
    @TempDir Path dir;
    private static final String HEADER="comparison\tnsnps\th0\th1\th2\th3\th4\tp1\tp2\tp12";
    private static final String BASE="A\t500\t.01\t.02\t.03\t.24\t.7\t1e-4\t1e-4\t1e-5";
    private static final String RULE="H4 >= 0.7";

    private Path run(int expected,String data,String... extra) throws Exception {
        Path input=dir.resolve("in.tsv"), out=dir.resolve("out");
        if (data!=null) Files.writeString(input,data);
        List<String> args=new ArrayList<>(List.of("sensitivity","--summary",input.toString(),
                "--out",out.toString(),"--no-log","--no-config"));
        args.addAll(Arrays.asList(extra));
        var captured=new ByteArrayOutputStream();
        try (var log=new PrintStream(captured)) {
            assertEquals(expected,ColocSignalsCli.run(args.toArray(String[]::new),log,log),captured.toString());
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        String w=Files.readString(out.resolve("WARNINGS.md"));
        assertFalse(Files.exists(out.resolve("work")));
        if (expected==0) {
            assertTrue(w.contains("decisions.tsv"));
            var doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(out.resolve("sensitivity.svg").toFile());
            assertEquals("svg",doc.getDocumentElement().getTagName());
        } else {
            assertTrue(w.contains(expected==2 ? "FAIL2" : "SKIP3"));
            assertFalse(Files.exists(out.resolve("decisions.tsv")));
            assertFalse(Files.exists(out.resolve("sensitivity.tsv")));
            assertFalse(Files.exists(out.resolve("sensitivity.svg")));
        }
        return out;
    }

    @Test void fullGrid() throws Exception {
        var out=run(0,HEADER+"\n"+BASE,"--rule",RULE);
        var points=Files.readAllLines(out.resolve("sensitivity.tsv"));
        assertEquals(101,points.size());
        var first=points.get(1).split("\t");
        assertEquals(1e-8,Double.parseDouble(first[4]));
        assertEquals(1e-4,Double.parseDouble(points.get(100).split("\t")[4]));
        assertEquals(1-.1-.002495-500e-8,Double.parseDouble(first[5]),1e-14);
        assertEquals(.0007/(.01*(1-.1-.002495-500e-8)/(1-.1-.002495-.005)+.02+.03+.24+.0007),
                     Double.parseDouble(first[14]),1e-14);
        assertEquals("false",first[15]);
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("0.7\ttrue\tNA\tNA\t100"));
    }

    @Test void muscleBoundary() throws Exception {
        var out=run(0,HEADER+"\tlead_r2\n"+BASE+"\t0.5\n"+BASE.replace("A","B")+"\t0.499",
                "--mode","p212","--detail","summary","--plot-row","2");
        var s=Files.readAllLines(out.resolve("decisions.tsv"));
        assertTrue(s.get(1).contains("true\t0.5\tYes"));
        assertTrue(s.get(2).contains("true\t0.499\tNo"));
        assertFalse(Files.exists(out.resolve("sensitivity.tsv")));
    }

    @Test void nonphysicalSourceRowsAreRetainedForAudit() throws Exception {
        Path out=run(0,HEADER+"\n"+BASE.replace("500","4000"),"--rule",RULE);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SOURCE_ONLY"));
        assertTrue(Files.readString(out.resolve("sensitivity.tsv")).contains("INVALID_POSTERIOR"));
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("SOURCE_ONLY"));
    }

    @Test void fixedMarginalGrid() throws Exception {
        var out=run(0,HEADER+"\n"+BASE,"--mode","p219","--detail","gzip");
        try (var in=new GZIPInputStream(Files.newInputStream(out.resolve("sensitivity.tsv.gz")))) {
            String[] s=new String(in.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8).split("\n");
            assertEquals(5,s.length);
            for (int i=1;i<=4;i++) {
                var v=s[i].split("\t");
                double shared=Double.parseDouble(v[4]);
                assertEquals(13550.0/5275301,Double.parseDouble(v[2])+shared,1e-17);
                assertEquals(63976.0/5253496,Double.parseDouble(v[3])+shared,1e-17);
                assertEquals("NA",v[5]);
            }
        }
    }

    @Test void directRecombinationDoesNotRescaleNull() throws Exception {
        var grid=Files.writeString(dir.resolve("grid.tsv"),"p1\tp2\tp12\n1e-4\t1e-4\t1e-5\n1e-4\t1e-4\t2e-5\n");
        var out=run(0,HEADER+"\n"+BASE,"--mode","recombine","--grid",grid.toString(),"--rule","H4/H3 > 3");
        var s=Files.readAllLines(out.resolve("sensitivity.tsv"));
        assertEquals(.7,Double.parseDouble(s.get(1).split("\t")[14]),1e-14);
        assertEquals(1.4/1.7,Double.parseDouble(s.get(2).split("\t")[14]),1e-14);
        assertTrue(s.get(2).endsWith("true\tOK"));
    }

    @Test void nativeAbf() throws Exception {
        var out=run(0,"field\tvalue\ncommon_variants\t500\nPP.H0.abf\t.01\nPP.H1.abf\t.02\nPP.H2.abf\t.03\n"
                +"PP.H3.abf\t.24\nPP.H4.abf\t.70\np1\t.0001\np2\t.0001\np12\t.00001\n","--rule",RULE);
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("abf\t500"));
    }

    @Test void nativeSignals() throws Exception {
        String h="group\tcomparison\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4\th4_over_h3\th4_given_h3_or_h4\tdecision";
        var out=run(0,h+"\ng\tc\t1\t2\t20\t.01\t.02\t.03\t.24\t.7\t.\t.\tfalse\n",
            "--p1","1e-4","--p2","1e-4","--p12","1e-5","--rule","H4 > .5 & H0 < .2");
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("g|c|1|2\t20"));
    }

    @Test void rSummary() throws Exception {
        var out=run(0,"nsnps\tPP.H0.abf\tPP.H1.abf\tPP.H2.abf\tPP.H3.abf\tPP.H4.abf\n"
                +"12\t.01\t.02\t.03\t.24\t.7\n","--p1","1e-4","--p2","2e-4","--p12","1e-5",
                "--rule",RULE,"--points","11");
        assertEquals(12,Files.readAllLines(out.resolve("sensitivity.tsv")).size());
    }

    @Test void labelsAreXmlText() throws Exception {
        var out=run(0,HEADER+"\n"+BASE.replace("A","<A&B>"),"--rule","H4 > .5 & H0 < .2");
        assertFalse(Files.readString(out.resolve("sensitivity.svg")).contains("<A&B>"));
    }

    @ParameterizedTest @ValueSource(strings={"1","0","-1","0.5","NA","3.0","2147483648"})
    void badN(String x)throws Exception {run(2,HEADER+"\n"+BASE.replace("500",x),"--rule",RULE);}
    @ParameterizedTest @ValueSource(strings={"NA","NaN","-1","1.01","3e-999","", "0.4","0x1.0p-2"," 0.7"})
    void badPp(String x)throws Exception {run(2,HEADER+"\n"+BASE.replace(".7",x),"--rule",RULE);}
    @ParameterizedTest @ValueSource(strings={"0","-1","1e-12","1","NA",".005"})
    void badPrior(String x)throws Exception {run(2,HEADER+"\n"+BASE.replace("1e-5",x),"--rule",RULE);}
    @Test void blankSignal()throws Exception {
        String h="group\tcomparison\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4\th4_over_h3\th4_given_h3_or_h4\tdecision";
        run(2,h+"\ng\tc\t\t2\t20\t.01\t.02\t.03\t.24\t.7\t.\t.\tfalse\n",
            "--p1","1e-4","--p2","1e-4","--p12","1e-5","--rule",RULE);
    }
    @Test void endpointAudit()throws Exception {
        var path=run(0,HEADER+"\n"+BASE.replace("1e-4","1e-5"),"--rule",RULE);
        assertTrue(Files.readString(path.resolve("WARNINGS.md")).contains("ENDPOINT ROUNDING"));
    }
    @Test void missing()throws Exception {run(3,null,"--rule",RULE);}
    @Test void partial()throws Exception {run(2,HEADER+"\n"+BASE+"\nx\t3","--rule",RULE);}
    @Test void duplicate()throws Exception {run(2,HEADER+"\n"+BASE+"\n"+BASE,"--rule",RULE);}
    @Test void upperGrid()throws Exception {run(2,HEADER+"\n"+BASE.replaceFirst("1e-4","2e-4"),"--rule",RULE);}
    @Test void missingR2()throws Exception {run(2,HEADER+"\n"+BASE,"--mode","p212");}
    @Test void badR2()throws Exception {run(2,HEADER+"\tlead_r2\n"+BASE+"\t1.2","--mode","p212");}
    @Test void missingGrid()throws Exception {run(3,HEADER+"\n"+BASE,"--mode","recombine","--grid",dir.resolve("absent").toString(),"--rule",RULE);}
    @Test void badGrid()throws Exception {
        var g=Files.writeString(dir.resolve("grid.tsv"),"p1\tp2\tp12\n.01\t.01\t.001\n.01\t.01\t.001\n");
        run(2,HEADER+"\n"+BASE,"--mode","recombine","--grid",g.toString(),"--rule",RULE);
    }
    @Test void override()throws Exception {run(2,HEADER+"\n"+BASE,"--p1",".2","--rule",RULE);}
    @Test void badRule()throws Exception {run(2,HEADER+"\n"+BASE,"--rule","H4 > system(1)");}
    @Test void badPlot()throws Exception {run(2,HEADER+"\n"+BASE,"--rule",RULE,"--plot-row","2");}
    @Test void fixedRule()throws Exception {run(2,HEADER+"\n"+BASE,"--rule",RULE,"--mode","p219");}
}
