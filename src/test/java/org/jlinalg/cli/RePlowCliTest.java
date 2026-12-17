/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class RePlowCliTest {
    @TempDir Path dir;
    private static final String HEADER="id\tgroup\ttotal_1\tobserved_1\texpected_1\ttotal_2\tobserved_2\texpected_2\n";
    private static final String ROW="row\tg\t1000\t21\t1\t2000\t40\t0\n";
    private static final String BG="group\treplicate\teligible\tpositive\tgroup_positive\tsum_fraction\n"
            + "g\t1\t5000\t50\t40\t0.04\ng\t2\t1000\t30\t10\t0.025\n";
    private static final String DECISIONS="id\tjoint\tindividual_1\tindividual_2\n";
    private static final String PAIRS="BAF\tBAF_ampseq\n";
    private Path out;

    private void run(int code,String op,String input,String background,String...flags)throws Exception{
        out=dir.resolve("result");
        Path f=dir.resolve("in.tsv"), b=dir.resolve("bg.tsv");
        if(input!=null)Files.writeString(f,input);
        if(background!=null)Files.writeString(b,background);
        var args=new ArrayList<>(List.of(op,"--input",f.toString(),"--out",out.toString()));
        if(op.equals("score"))args.addAll(List.of("--background",b.toString()));
        args.addAll(List.of(flags));
        var log=new ByteArrayOutputStream();
        try(var stream=new PrintStream(log)){
            assertEquals(code,RePlowCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        assertEquals(code==0,Files.exists(out.resolve("summary.tsv")));
        if(code!=0){
            String status=code==2?"FAIL2":"SKIP3";
            assertTrue(log.toString().contains(status));
            assertTrue(read("WARNINGS.md").contains(status));
            for(String n:List.of("background","scores","decisions","pairs"))
                assertFalse(Files.exists(out.resolve(n+".tsv")));
        }
    }
    private String read(String name)throws Exception{return Files.readString(out.resolve(name)).replace("\r\n","\n");}
    private Map<String,String> stats()throws Exception{
        var v=new HashMap<String,String>();
        for(String s:read("summary.tsv").lines().skip(1).toList()){
            var p=s.split("\t");v.put(p[0],p[1]);
        }
        return v;
    }
    private String[] first()throws Exception{return read("scores.tsv").lines().toList().get(1).split("\t");}

    @Test void onePriorAndNormalOnFractionScale()throws Exception{
        run(0,"score",HEADER+ROW,BG,"--individual","component");
        var r=first();
        double a=Math.log(1/Math.sqrt(2*Math.PI*.02*.98/1000))-Math.log(1000)+20;
        double b=Math.log(1/Math.sqrt(2*Math.PI*.02*.98/2000))-Math.log(400)+8;
        assertEquals(.02,Double.parseDouble(stats().get("background_frequency")),1e-16);
        assertEquals(20,Double.parseDouble(r[2]));
        assertEquals(.02,Double.parseDouble(r[6]),1e-16);
        assertEquals(a,Double.parseDouble(r[7]),1e-13);
        assertEquals(b,Double.parseDouble(r[8]),1e-13);
        assertEquals(a+b+Math.log(.000003/.02),Double.parseDouble(r[9]),1e-13);
        assertEquals("yes",r[12]);
    }
    @Test void separateRefitsCanReverseTheFilter()throws Exception{
        run(0,"score",HEADER+ROW,BG,"--individual","standalone");
        String[] r=first();
        assertTrue(Double.parseDouble(r[9])>0);
        assertTrue(Double.parseDouble(r[10])>0);
        assertTrue(Double.parseDouble(r[11])<0);
        assertEquals("no",r[12]);
    }
    @Test void unweightedFractionsAndFractionalExpectations()throws Exception{
        run(0,"score",HEADER+ROW.replace("\t21\t1\t","\t21\t0.25\t"),BG,"--individual","component");
        assertEquals(.020375,Double.parseDouble(first()[6]),1e-16);
    }
    @Test void ratesAreGroupSpecific()throws Exception{
        String bg=BG+"h\t1\t5000\t50\t10\t.01\nh\t2\t1000\t30\t10\t.01\n";
        run(0,"score",HEADER+ROW+ROW.replace("row\tg","other\th"),bg,"--individual","component");
        var rows=read("scores.tsv").lines().toList();
        assertNotEquals(rows.get(1).split("\t")[8],rows.get(2).split("\t")[8]);
        assertEquals(2,Integer.parseInt(stats().get("rows")));
    }
    @Test void extremeDensityDoesNotUnderflow()throws Exception{
        run(0,"score",HEADER+"x\tg\t1000000\t3\t1.5\t1000000\t950000\t0\n",BG,"--individual","component");
        assertTrue(Double.parseDouble(first()[9]) < -10000);
        assertTrue(Double.isFinite(Double.parseDouble(first()[9])));
    }
    @Test void zeroSideOnlyBreaksStandalone()throws Exception{
        run(0,"score",HEADER+ROW.replace("21\t1","1\t1"),BG,"--individual","standalone");
        assertTrue(Double.isFinite(Double.parseDouble(first()[9])));
        assertEquals("NA",first()[10]);assertEquals("NA",first()[12]);
    }
    @Test void degenerateJointIsUnavailable()throws Exception{
        run(0,"score",HEADER+"a\tg\t3\t1\t1\t3\t0\t0\nb\tg\t3\t3\t0\t4\t4\t0\n",BG,"--individual","component");
        assertEquals("2",stats().get("unavailable"));
        assertEquals("NA",first()[9]);assertEquals("NA",first()[12]);
        assertTrue(read("WARNINGS.md").contains("zero model variance"));
    }
    @Test void reportedStrictSigns()throws Exception{
        run(0,"retain",DECISIONS+"a\t1\t-1\t2\nb\t1\t0\t1\nc\t0\t1\t1\nd\t1e-18\t1e-20\t1\n",null);
        assertEquals("1",stats().get("retained"));assertEquals("2",stats().get("positive_both"));
        assertEquals("3",stats().get("positive_joint"));
    }
    @Test void signedFractionsAndStrictThreshold()throws Exception{
        run(0,"fractions",PAIRS+".1\t.11\n.20\t.20\n.01\t.06\n",null);
        assertEquals("1",stats().get("above_10pct"));assertEquals("2",stats().get("ampseq_above_10pct"));
        assertEquals("1",stats().get("both_above_10pct"));
        assertEquals(-.02,Double.parseDouble(stats().get("mean_difference")),1e-16);
    }
    @Test void zeroVarianceWarns()throws Exception{
        run(0,"fractions",PAIRS+".1\t.11\n.1\t.13\n",null);
        assertEquals("NA",stats().get("pearson"));
        assertTrue(read("WARNINGS.md").contains("constant"));
    }
    @Test void noObservations()throws Exception{run(2,"fractions",PAIRS,null);}
    @Test void noInput()throws Exception{run(3,"retain",null,null);}
    @Test void missingBackground()throws Exception{run(3,"score",HEADER+ROW,null,"--individual","component");}
    @Test void duplicateRows()throws Exception{run(2,"score",HEADER+ROW+ROW,BG,"--individual","component");}
    @Test void requireChoice()throws Exception{run(2,"score",HEADER+ROW,BG);}
    @Test void badPrior()throws Exception{run(2,"score",HEADER+ROW,BG,"--individual","component","--prior","0");}
    @Test void unknownGroup()throws Exception{run(2,"score",HEADER+ROW.replace("g","z"),BG,"--individual","component");}
    @Test void duplicateBackground()throws Exception{run(2,"score",HEADER+ROW,BG+"g\t1\t5000\t50\t40\t0.04\n","--individual","component");}
    @Test void conflictingCounts()throws Exception{run(2,"score",HEADER+ROW,BG+"s\t1\t5001\t50\t40\t0.04\n","--individual","component");}
    @Test void incompleteGroup()throws Exception{run(2,"score",HEADER+ROW,BG+"s\t1\t5000\t50\t40\t0.04\n","--individual","component");}
    @ParameterizedTest @ValueSource(strings={"1.5","-1","NaN","5000","0"})
    void invalidObserved(String s)throws Exception{
        run(2,"score",HEADER+ROW.replace("21",s),BG,"--individual","component");
    }
    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","NA","-1","1.01"})
    void invalidFraction(String s)throws Exception{
        run(2,"fractions",PAIRS+"0.3\t"+s+"\n",null);
    }
}
