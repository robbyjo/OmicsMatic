/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AdmixToolsCliTest {
    @TempDir Path dir;

    @Test void bindsHistoricalProgramsAndExactOriginalParameters() throws Exception {
        var q=AdmixToolsMethod.of("qpdstat-original");
        assertEquals("712",q.versions.get(q.release("2017-06-12")));
        assertEquals("970",q.versions.get(q.release("7.0.1")));
        assertEquals("YES",q.parameters(Map.of("f4mode","true"),0,new ArrayList<>()).get("f4mode"));
        assertFalse(q.options().contains("allsnps"));
        var graph=AdmixToolsMethod.GRAPH;
        assertEquals("YES",graph.parameters(Map.of("allsnps","true"),0,new ArrayList<>()).get("useallsnps"));
        var warnings=new ArrayList<String>();
        assertEquals("YES",graph.parameters(Map.of("hires","true"),2,warnings).get("hires"));
        assertEquals(1,warnings.size());
        assertThrows(IOException.class,()->AdmixToolsMethod.THREE.parameters(Map.of("outgroupmode","true"),0,warnings));
        assertThrows(IOException.class,()->q.parameters(Map.of("blgsize","0"),0,warnings));
    }

    Path log(String s) throws IOException {return Files.writeString(dir.resolve("source.log"),s);}
    @Test void preservesOrderedFourPopulationTestsAndCappedZ() throws Exception {
        var warnings=new ArrayList<String>();var g=List.of(List.of("B","A","D","C"),List.of("A","B","C","D"));
        var info=AdmixToolsReport.verify(AdmixToolsMethod.DSTAT,log("## qpDstat version: 970\nresult: B A D C 0.000123 0.000001 100.000 22 44 358\n##end of qpDstat: cpu\n"),
                dir,Map.of("printsd","YES","f4mode","YES"),g,warnings);
        assertEquals(1,info.get("omitted_input_rows"));assertEquals(2,warnings.size());
        String output=Files.readString(dir.resolve("results.tsv"));assertTrue(output.startsWith("population1\tpopulation2\tpopulation3\tpopulation4\tf4"));
        assertTrue(output.contains("0.000123\t0.000001\t100.000"));
    }
    @Test void rejectsFailedAndPartialReportsWithMissingStatisticalEvidence() {
        var m=AdmixToolsMethod.THREE;var g=List.of(List.of("X","Y","Z"));
        assertThrows(IOException.class,()->AdmixToolsReport.verify(m,log("## qp3Pop version: 412\nno data X Y Z nan nan nan -1\n##end of qp3Pop\n"),dir,Map.of(),g,new ArrayList<>()));
        assertThrows(IOException.class,()->AdmixToolsReport.verify(m,log("## qp3Pop version: 412\nresult: X Y Z -0.001 0.002 -0.5 125\n"),dir,Map.of(),g,new ArrayList<>()));
        assertThrows(IOException.class,()->AdmixToolsReport.verify(m,log("## qp3Pop version: 412\nresult: X A Z -0.001 0.002 -0.5 125\n##end of qp3Pop\n"),dir,Map.of(),g,new ArrayList<>()));
    }
    @Test void checksSuppressedSampleSizesWithoutRejectingTrueZeroEffects() throws Exception {
        String header="## qpDstat version: 970\n",end="##end of qpDstat: cpu\n";
        String zero="result: A B C D 0.0000 0.000",empty="result: A B B2 C 0.0000 0.000";
        Path primary=log(header+zero+"\n"+empty+"\n"+end);
        var request=AdmixToolsSnpAudit.ambiguous(primary,false);
        assertEquals(2,request.size());
        Path audit=dir.resolve("checked.log");
        Files.writeString(audit,header+zero+" 10 10 408\n"+empty+" 0 0 0\n## end of run\n");
        var counts=AdmixToolsSnpAudit.readCounts(audit,request);
        var order=List.copyOf(request.keySet());
        var warnings=new ArrayList<String>();
        var analysis=AdmixToolsReport.verify(AdmixToolsMethod.DSTAT,primary,dir,Map.of("printssize","NO"),order,warnings,counts);
        assertEquals(1L,analysis.get("rows_with_reportable_primary_statistic"));
        assertTrue(warnings.stream().anyMatch(x->x.contains("A B B2 C")));
        assertEquals(6,Files.readAllLines(dir.resolve("results.tsv")).get(1).split("\t").length);
        Files.writeString(audit,header+zero+" 1 2 0\n"+end);
        assertThrows(IOException.class,()->AdmixToolsSnpAudit.readCounts(audit,request));
        Files.writeString(audit,header+zero.replace("0.0000","0.0020")+" 2 4 23\n"+empty+" 0 0 0\n"+end);
        assertThrows(IOException.class,()->AdmixToolsSnpAudit.readCounts(audit,request));
        Files.writeString(primary,header+zero.replace("0.0000","-0.0001")+"\n"+end);
        assertTrue(AdmixToolsSnpAudit.ambiguous(primary,false).isEmpty());
        Files.writeString(primary,header+zero.replace("0.0000","0.000000 1.000000")+"\n"+end);
        assertEquals(1,AdmixToolsSnpAudit.ambiguous(primary,true).size());
    }
    @Test void mapsAdmixtureCoefficientAndErrorByOriginalSourceOrder() throws Exception {
        var groups=List.of(List.of("Target"),List.of("SourceB"),List.of("SourceA"));
        String content="## qpAdm version: 810\nf4rank: 1 dof: 2 chisq: 0.536 tail: 0.764 dofdiff: 1 chisqdiff: 0.2 taildiff: 0.7\nbest coefficients: 1.019 -0.019\n   std. errors: 0.045 0.045\n## end of run\n";
        var warnings=new ArrayList<String>();AdmixToolsReport.verify(AdmixToolsMethod.ADM,log(content),dir,Map.of(),groups,warnings);
        assertTrue(Files.readString(dir.resolve("coefficients.tsv")).replace("\r\n","\n").contains("Target\tSourceB\t1.019\t0.045\nTarget\tSourceA\t-0.019\t0.045"));
        assertTrue(warnings.get(0).contains("infeasible"));
        assertThrows(IOException.class,()->AdmixToolsReport.verify(AdmixToolsMethod.ADM,log(content.replace("0.045 0.045","0.045")),dir,Map.of(),groups,new ArrayList<>()));
    }
    @Test void requiresActualGraphOutputsAndRetainsNominalScore() throws Exception {
        Path report=log("## qpGraph version: 7365\n final score: 10.523 dof: 1 nominal p-val 0.001180\n## end of qpGraph time: 0.2\n");
        assertThrows(IOException.class,()->AdmixToolsReport.verify(AdmixToolsMethod.GRAPH,report,dir,Map.of(),List.of(),new ArrayList<>()));
        Files.writeString(dir.resolve("graph.txt"),"root R\n");Files.writeString(dir.resolve("graph.dot"),"digraph G {}\n");
        var v=AdmixToolsReport.verify(AdmixToolsMethod.GRAPH,report,dir,Map.of(),List.of(),new ArrayList<>());
        assertEquals(1L,v.get("scientific_rows"));
        assertEquals("final_score\tdof\tnominal_p\n10.523\t1\t0.001180\n",Files.readString(dir.resolve("results.tsv")).replace("\r\n","\n"));
    }
    @Test void stagesSpaceContainingInputsAndPreservesPlinkExtension() throws Exception {
        Path p=Files.writeString(dir.resolve("a b.bed"),"abc");Path w=Files.createDirectory(dir.resolve("work"));
        String key=AdmixToolsCli.stageInput(p,w,"geno");assertEquals("geno.bed",key);assertEquals("abc",Files.readString(w.resolve(key)));
        Path l=Files.writeString(dir.resolve("pops"),"# order matters\nA\tB C # text\n");
        assertEquals(List.of(List.of("A","B","C")),AdmixToolsCli.groups(l,3));
        assertThrows(IOException.class,()->AdmixToolsCli.groups(l,4));
    }
    @Test void missingEngineWritesActionableSkipAndExistingOutSurvives() throws Exception {
        Path dest=dir.resolve("new");String[] args={"qpdstat-original","--release","5.1","--runtime-dir",dir.resolve("absent").toString(),"--out",dest.toString()};
        try(var print=new PrintStream(OutputStream.nullOutputStream())){
            assertEquals(3,AdmixToolsCli.run(args,print,print));assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
            assertFalse(Files.exists(dest.resolve("results.tsv")));Files.writeString(dest.resolve("keep"),"input");
            assertEquals(2,AdmixToolsCli.run(args,print,print));assertEquals("input",Files.readString(dest.resolve("keep")));
        }
    }
}
