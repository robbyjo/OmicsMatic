/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.UUID;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class MatchRunTest {
    @TempDir Path root;

    private static final String HEADER =
            "id\trun\tsample\tset\tfraction\tcharge\tmass\ttime\tintensity\tprotein\tfeature\n";

    private static String row(String id, String run, String set, int fraction, int charge, double mass,
                              double time, double intensity, String protein, String feature) {
        return id+"\t"+run+"\ts"+run+"\t"+set+"\t"+fraction+"\t"+charge+"\t"+mass+"\t"+time
                +"\t"+intensity+"\t"+protein+"\t"+feature+"\n";
    }

    private static String direct(String id, String run, double mass, double time, String feature) {
        return row(id,run,"series",1,2,mass,time,10,"P",feature);
    }

    private static String unknown(String id, String run, double mass, double time) {
        return row(id,run,"series",1,2,mass,time,23,"","");
    }

    private Path invoke(int code, String data, String... options) throws IOException {
        Path input=root.resolve(UUID.randomUUID()+".tsv");
        if (data!=null) Files.writeString(input,HEADER+data);
        Path out=root.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of("match","--input",input.toString(),"--out",out.toString()));
        if (!List.of(options).contains("--alignment")) args.addAll(List.of("--min-anchors","2"));
        args.addAll(List.of(options));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int actual=MaxLfqCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,actual,log::toString);
        }
        if (code!=0) {
            String signal=code==3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(signal),log::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(signal));
            try (var files=Files.walk(out)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private record Match(String status, String component, double time, String donor, String protein, String feature) {}

    private static Map<String,Match> read(Path out) throws IOException {
        var result=new HashMap<String,Match>();
        try (var table=AnalysisFileSupport.open(out.resolve("matches.tsv"),"id","run","component",
                "aligned_time","status","donor","protein","feature")) {
            for (var r:table) {
                assertTrue(r.isConsistent());
                var m=new Match(r.get("status"),r.get("component"),Double.parseDouble(r.get("aligned_time")),
                        r.get("donor"),r.get("protein"),r.get("feature"));
                assertNull(result.put(r.get("id"),m));
            }
        }
        return result;
    }

    private Map<String,Match> aligned(String data) throws IOException {
        return read(invoke(0,data,"--alignment","none"));
    }

    @Test void transfersIdentityButPreservesTargetSignalAndSumsDuplicateDirectRows() throws IOException {
        Path out=invoke(0,unknown("q","B",500.001,12.2)+direct("d","A",500,12,"X")
                +direct("e","A",500,14,"X"),"--alignment","none");
        var m=read(out);
        assertEquals(3,m.size());
        assertEquals("DIRECT",m.get("d").status());
        assertEquals("DIRECT",m.get("e").status());
        assertEquals("TRANSFER",m.get("q").status());
        assertEquals("d",m.get("q").donor());
        assertEquals("P",m.get("q").protein());
        assertEquals("X",m.get("q").feature());
        assertEquals(12.2,m.get("q").time(),1e-10);
        var seen=new HashMap<String,String>();
        try (var rows=AnalysisFileSupport.open(out.resolve("measurements.tsv"),
                "protein","feature","run","sample","intensity","msms")) {
            for (var r:rows) {
                String run=r.get("run");
                assertEquals("P",r.get("protein"));
                assertEquals("s"+run,r.get("sample"));
                assertEquals(run.equals("A") ? 20 : 23,Double.parseDouble(r.get("intensity")),1e-12);
                assertNull(seen.put(run,r.get("msms")));
            }
        }
        assertEquals(Map.of("A","1","B","0"),seen);
    }

    @Test void massThresholdIncludesEqualityAndUsesSmallerMass() throws IOException {
        // 5 ppm of 3125 is exactly 1/64. The larger denominator would also admit the last pair.
        var m=aligned(direct("a","A",3125,10,"X")+unknown("x","B",3125.015625,10)
                +direct("b","A",3125.015625,20,"Y")+unknown("y","B",3125,20)
                +direct("c","A",3125.01562504,30,"Z")+unknown("z","B",3125,30));
        assertEquals("TRANSFER",m.get("x").status());
        assertEquals("TRANSFER",m.get("y").status());
        assertEquals("NO_MATCH",m.get("z").status());
    }

    @Test void timeWindowIsOpenAtBothBoundaries() throws IOException {
        var m=aligned(direct("d","A",500,7,"X")+unknown("l","B",500,6.5)
                +unknown("r","B",500,7.5)+unknown("in","B",500,7.4999));
        assertEquals("NO_MATCH",m.get("l").status());
        assertEquals("NO_MATCH",m.get("r").status());
        assertEquals("TRANSFER",m.get("in").status());
    }

    @Test void chargeSetFractionAndSameRunRestrictDonors() throws IOException {
        var m=aligned(direct("d","A",500,10,"X")
                +row("same","A","series",1,2,500,10,23,"","")
                +row("charge","B","series",1,3,500,10,23,"","")
                +row("set","C","other",1,2,500,10,23,"","")
                +row("adjacent","D","series",2,2,500,10,23,"","")
                +row("distant","E","series",3,2,500,10,23,"",""));
        for (String id:List.of("charge","set","distant","same"))
            assertEquals("NO_MATCH",m.get(id).status(),id);
        assertEquals("TRANSFER",m.get("adjacent").status());
    }

    @Test void transferredRowsCannotDonateToAnotherRun() throws IOException {
        var m=aligned(direct("a","A",800,10,"X")+unknown("b","B",800,10.3)
                +unknown("c","C",800,10.6));
        assertEquals("TRANSFER",m.get("b").status());
        assertEquals("NO_MATCH",m.get("c").status());
    }

    @Test void differentIdentitiesStayAmbiguousEvenWhenOneIsCloser() throws IOException {
        var m=aligned(direct("a","A",800,10,"X")+direct("b","B",800.001,10.1,"Y")
                +unknown("q","C",800,10));
        assertEquals("AMBIGUOUS",m.get("q").status());
    }

    @Test void donorsWithTheSameIdentitySupportOneTransfer() throws IOException {
        var m=aligned(direct("a","A",900,10,"X")+direct("b","B",900.001,10.1,"X")
                +unknown("q","C",900,10.1));
        assertEquals("TRANSFER",m.get("q").status());
        assertEquals("X",m.get("q").feature());
    }

    @Test void existingDirectIdentityInTargetRunIsNotCountedTwice() throws IOException {
        var m=aligned(direct("a","A",900,10,"X")+direct("b","B",900,10.1,"X")
                +unknown("q","B",900,10.2));
        assertEquals("DIRECT",m.get("b").status());
        assertEquals("PRESENT",m.get("q").status());
    }

    @Test void competingTargetsAreBothWithheldRegardlessOfOrder() throws IOException {
        String a=direct("a","A",550,6,"X");
        String b=unknown("q1","B",550,6.3), c=unknown("q2","B",550,6);
        for (String data:List.of(a+b+c,c+b+a)) {
            var m=aligned(data);
            assertEquals("COMPETING",m.get("q1").status());
            assertEquals("COMPETING",m.get("q2").status());
        }
    }

    @Test void automaticAlignmentRecoversConstantShiftWithoutRequiringTargetLabels() throws IOException {
        var data=new StringBuilder();
        for (int i=1;i<=6;i++) {
            data.append(direct("a"+i,"A",500+i*50,5*i,"F"+i));
            data.append(direct("b"+i,"B",500+i*50,5*i+3,"F"+i));
        }
        data.append(direct("source","A",660,16,"Z")).append(unknown("target","B",660,19));
        assertEquals("NO_MATCH",aligned(data.toString()).get("target").status());
        var m=read(invoke(0,data.toString()));
        assertEquals("TRANSFER",m.get("target").status());
        assertEquals(m.get("source").component(),m.get("target").component());
        assertEquals(m.get("source").time(),m.get("target").time(),1e-6);
    }

    @Test void rejectCalibrationOptionsWhenInputTimesAreFinal() throws IOException {
        invoke(2,direct("d","A",700,9,"X")+unknown("q","B",700,9),
                "--alignment","none","--min-anchors","2");
    }

    @Test void missingInputSkipsWithNoTables() throws IOException {
        invoke(3,null);
    }

    @Test void invalidNumericFieldsAndIncompleteLabelsFailWithNoTables() throws IOException {
        String d=direct("d","A",700,9,"X");
        for (String invalid:List.of(unknown("d","B",700,9), unknown("q","B",0,9),
                unknown("q","B",700,-1),unknown("q","B",Double.NaN,9),
                row("q","B","series",1,0,700,9,23,"",""),
                row("q","B","series",0,2,700,9,23,"",""),
                row("q","B","series",1,2,700,9,0,"",""),
                row("q","B","series",1,2,700,9,23,"P",""),
                row("q","B","series",1,2,700,9,23,"","X")))
            invoke(2,d+invalid,"--alignment","none");
        invoke(2,d+unknown("q","A",700,9),"--alignment","none");
    }
}
