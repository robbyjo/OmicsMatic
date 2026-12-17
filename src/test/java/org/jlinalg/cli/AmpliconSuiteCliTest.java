/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class AmpliconSuiteCliTest {
    @TempDir Path dir;
    private static final String COMMON="analysis_type\tsample_id\tamplicon_index\t";
    private static final String HEADER=COMMON+"amplicon_classification\n";
    private static final String SINGLE="single timepoint\t";
    private static final String MULTI="multi timepoint\t";
    private static final String S=SINGLE+"A\t";
    private static final String E=S+"a1\tecDNA\n", C=S+"a2\tChrAmp\n", NONE=S+"#N/A\t#N/A\n";
    private static final String PROFILE=COMMON+"invalid\tlinear\ttrivial\tnoncyclic\tcyclic\trearrangements\t"
            +"complex_content\tcyclic_content\tabove_minimum\tfoldback\tbfb_weight\tdistal\tbfb_ratio\tmaximum\t"
            +"bfb_has_ec\tec_clusters\n";
    private static final String SEG="analysis_type\tsample_id\tsubject\taxis\tstart\tend\tlog2\n";
    private static final String ONE=S+"s1\ta\t0\t50000\t2\n";
    private static final String WEIGHTS="0\t1\t0\t0\t9\t0\t0\t10001\t5001\t";
    private static final String FLAGS="0\t0\t0\t0\t4\t0\t1\n";
    private static final String VALID=S+"amp\t"+WEIGHTS+FLAGS;

    private void invoke(String op,int code,String input,String seg) throws Exception {
        Path file=dir.resolve("in.tsv"), target=dir.resolve("review");
        if(input!=null) Files.writeString(file,input);
        var args=new ArrayList<>(List.of(op,"--input",file.toString(),"--out",target.toString()));
        if(op.equals("review")){
            Path p=dir.resolve("measurements.tsv");
            if(seg!=null) Files.writeString(p,seg);
            args.addAll(List.of("--segments",p.toString()));
        }
        var log=new ByteArrayOutputStream();
        try(var stream=new PrintStream(log)){
            assertEquals(code,AmpliconSuiteCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        if(code!=0){
            String status=code==2?"FAIL2":"SKIP3";
            assertTrue(log.toString().contains(status));
            assertTrue(read("WARNINGS.md").contains(status));
            for(String name:List.of("profiles","samples","events","cohort","measurements"))
                assertFalse(Files.exists(target.resolve(name+".tsv")));
        }
    }
    private String read(String name)throws Exception {
        return Files.readString(dir.resolve("review").resolve(name)).replace("\r\n","\n");
    }
    private void review(int code,String events,String regions)throws Exception{
        invoke("review",code,PROFILE+events,SEG+regions);
    }
    private void cohort(int code,String events)throws Exception{invoke("cohort",code,HEADER+events,null);}
    @Test void mixedAndNegativeSamples()throws Exception{
        cohort(0,C+E+SINGLE+"B\t#N/A\t#N/A\n");
        assertTrue(read("cohort.tsv").contains(SINGLE+"2\t1\t1\t0\t1\t0\t1\t0\n"));
        assertTrue(read("samples.tsv").contains(S+"1\t1\t0\tecDNA"));
    }
    @Test void stratumSeparatesSameId()throws Exception{
        cohort(0,E+NONE.replace(SINGLE,MULTI));
        assertEquals(3,read("samples.tsv").lines().count());
    }
    @Test void noReports()throws Exception{cohort(2,"");}
    @Test void duplicateEvent()throws Exception{cohort(2,E+E);}
    @Test void noAmpThenEvent()throws Exception{cohort(2,NONE+E);}
    @Test void eventThenNoAmp()throws Exception{cohort(2,C+NONE);}
    @Test void duplicateNegative()throws Exception{cohort(2,NONE+NONE);}
    @Test void invalidNegative()throws Exception{cohort(2,S+"#N/A\tChrAmp\n");}
    @Test void unknownClass()throws Exception{cohort(2,S+"a\tNA\n");}
    @Test void invalidStratum()throws Exception{cohort(2,"unknown\tA\ta\tecDNA\n");}
    @Test void missingEvents()throws Exception{invoke("cohort",3,null,null);}
    @Test void missingSegments()throws Exception{invoke("review",3,PROFILE+VALID,null);}
    @Test void sharedUnionAndSeparateAxes()throws Exception{
        review(0,VALID.replace(SINGLE,MULTI),ONE.replace(SINGLE,MULTI)+MULTI+"B\ts1\ta\t40000\t90000\t2\n"
                +MULTI+"B\ts1\ta\t90000\t140000\t2\n"+MULTI+"B\ts1\tb\t0\t50000\t2\n");
        String rows=read("samples.tsv");
        assertTrue(rows.contains("ecDNA\t1\t2\t190000"));
        assertTrue(rows.contains("unresolved\t3\t2\t190000"));
        assertTrue(read("WARNINGS.md").contains("lack valid"));
    }
    @Test void unpairedWarning()throws Exception{
        review(0,VALID.replace(SINGLE,MULTI),ONE.replace(SINGLE,MULTI));
        assertTrue(read("WARNINGS.md").contains("only one specimen"));
    }
    @Test void lengthAndCopyLimits()throws Exception{
        review(0,VALID,ONE+ONE.replace("50000","49999")+ONE.replace("50000\t2","70000\t1"));
        String v=read("measurements.tsv");
        assertTrue(v.contains("50000\t8.0\ttrue"));assertTrue(v.contains("49999\t8.0\tfalse"));
        assertTrue(v.contains("70000\t4.0\tfalse"));
    }
    @Test void noEligiblePreservesEvidence()throws Exception{
        review(0,VALID,ONE.replace("50000","49999"));
        assertTrue(read("samples.tsv").contains("ecDNA\t0\t0\t0"));
        assertTrue(read("WARNINGS.md").contains("no eligible"));
    }
    @Test void emptyClusterCountPreserved()throws Exception{
        review(0,VALID.replace("4\t0\t1\n","4\t0\t0\n"),ONE);
        assertTrue(read("profiles.tsv").contains("Cyclic\tLinear amplification\tfalse\tfalse\t1\ttrue"));
        assertTrue(read("WARNINGS.md").contains("final flag"));
    }
    @Test void invalidIsUnresolved()throws Exception{
        review(0,S+"a\t"+"0\t".repeat(15)+"0\n",ONE);
        assertTrue(read("samples.tsv").contains("unresolved"));
    }
    @Test void bfbInclusiveThreshold()throws Exception{
        review(0,S+"a\t"+WEIGHTS+"0.25\t0.295\t0.5\t0.6\t4\t0\t0\n",ONE);
        assertTrue(read("profiles.tsv").contains("false\ttrue\t0\tfalse"));
    }
    @Test void combinedBfbAndEc()throws Exception{
        review(0,S+"a\t"+WEIGHTS+"0.25\t0.295\t0.5\t0.6\t4\t1\t2\n",ONE);
        assertTrue(read("profiles.tsv").contains("true\ttrue\t2\tfalse"));
    }
    @Test void inconsistentSubject()throws Exception{review(2,VALID,ONE+ONE.replace("s1","s2"));}
    @Test void contradictoryClusterCount()throws Exception{review(2,VALID.replace("10001","10000"),ONE);}
    @Test void unknownMeasurement()throws Exception{review(2,VALID,ONE.replace("\tA\t","\tB\t"));}
    @Test void negativeProfile()throws Exception{review(0,S+"#N/A\t"+"#N/A\t".repeat(15)+"#N/A\n",ONE);}
    @Test void negativeMaximum()throws Exception{review(2,VALID.replace("\t4\t","\t-1\t"),ONE);}
    @ParameterizedTest @ValueSource(strings={"-1","0","2.5","n","2147483648"})
    void badEnd(String s)throws Exception{review(2,VALID,ONE.replace("50000",s));}
    @ParameterizedTest @ValueSource(strings={"-5000","9999","NaN","Infinity"})
    void unrepresentableCopies(String s)throws Exception{review(2,VALID,ONE.replace("\t2\n","\t"+s+"\n"));}
}
