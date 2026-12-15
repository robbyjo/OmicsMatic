/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class StudyStatsEnFusionTest {
    @TempDir Path dir;
    private static final String HEADER="sample\tgene1\tchr1\tpos1\tstrand1\tgene2\tchr2\tpos2\tstrand2\tcaller\tsupporting_reads\tbackground_frequency\n";
    private static String evidence(String sample,String chr,long pos,String strand,String frequency,String support) {
        var s=new StringBuilder();
        for(String caller:List.of("arriba","CICERO","starFusion"))
            s.append(String.join("\t",sample,"A","chr01","1","+","B",chr,Long.toString(pos),strand,caller,support,frequency)).append('\n');
        return s.toString();
    }
    private int run(String name,String observations,boolean known) throws Exception {
        Path input=Files.writeString(dir.resolve(name+".tsv"),HEADER+observations);
        var args=new ArrayList<>(List.of("enfusion","--input",input.toString(),"--out",dir.resolve(name).toString()));
        if(known){Path f=Files.writeString(dir.resolve("known.tsv"),"gene1\tgene2\nA\tB\n");args.addAll(List.of("--known-pairs",f.toString()));}
        var stream=new PrintStream(new ByteArrayOutputStream());
        return StudyStatsEnFusion.run(args.toArray(String[]::new),stream,stream);
    }
    private Map<String,Map<String,String>> events(String name) throws Exception {
        var result=new LinkedHashMap<String,Map<String,String>>();
        try(var r=Files.newBufferedReader(dir.resolve(name+"/events.tsv"));var c=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(r)){
            for(var row:c) result.put(row.get("sample"),row.toMap());
        }
        return result;
    }
    @Test void thresholdsUseStrictRecurrenceAndDistanceAndInclusiveSupport() throws Exception {
        String s=evidence("pass","1",200002,"+","0.099999999999","4")
                +evidence("near","1",200001,"+","0","4")
                +evidence("common","2",2,".","0.100","4")
                +evidence("opposite","1",2,"-","0.001","4")
                +evidence("lowReads","2",2,".",".05","3")
                +evidence("unresolved","1",200001,"NA","NA","NA");
        assertEquals(0,run("rules",s,false));var result=events("rules");
        assertEquals("criteria_passed",result.get("pass").get("decision"));
        assertEquals("fail",result.get("near").get("distance_rule"));assertEquals("fail",result.get("common").get("frequency_rule"));
        assertEquals("criteria_passed",result.get("opposite").get("decision"));assertEquals("fail",result.get("lowReads").get("reads_rule"));
        assertEquals("incomplete",result.get("unresolved").get("decision"));
        assertEquals("1",result.get("pass").get("chr1"));
        assertTrue(Files.readString(dir.resolve("rules/WARNINGS.md")).contains("incomplete criterion evidence"));
    }
    @Test void preservesCallerSpellingsCountsDistinctAlgorithmsAndRequiresDirectedKnownPair() throws Exception {
        String row="s\tA\tchr1\t1\t+\tB\t1\t2\t+\tarriba\t2\t0.10\n";
        String input=row+row.replace("chr1","01").replace("arriba","Arriba")+row.replace("s\tA","rev\tB").replace("\tB\t1\t2","\tA\t1\t2");
        assertEquals(0,run("override",input,true));var result=events("override");
        assertEquals("known_pair",result.get("s").get("decision"));assertEquals("criteria_failed",result.get("rev").get("decision"));
        assertEquals("1",result.get("s").get("caller_count"));assertEquals("2",result.get("s").get("input_observations"));
        assertEquals("Arriba,arriba",result.get("s").get("caller_spellings"));
        assertEquals("fail",result.get("s").get("reads_rule"));
    }
    @Test void oneSupportingCallerIsEnoughAndBreakpointsRemainSeparate() throws Exception {
        String a=evidence("s","2",10,"+","0.09","1").replace("CICERO\t1","CICERO\t4");
        assertEquals(0,run("coordinates",a+a.replace("\t2\t10\t","\t2\t11\t"),false));
        List<String> rows=Files.readAllLines(dir.resolve("coordinates/events.tsv"));
        assertEquals(3,rows.size());assertTrue(rows.get(1).endsWith("criteria_passed"));assertTrue(rows.get(2).endsWith("criteria_passed"));
    }
    @Test void invalidCallerConflictAndNegativeQuantitiesFail() throws Exception {
        String s=evidence("sample","2",2,".","0.04","4");
        assertEquals(2,run("unknown",s.replace("starFusion","undocumentedCaller"),false));
        assertEquals(2,run("conflict",s.replaceFirst("0.04","0.06"),false));
        assertEquals(2,run("bad",s.replaceFirst("arriba\\t4","arriba\t-1"),false));
        assertEquals(2,run("fraction",s.replaceFirst("arriba\\t4","arriba\t4.5"),false));
    }
}
