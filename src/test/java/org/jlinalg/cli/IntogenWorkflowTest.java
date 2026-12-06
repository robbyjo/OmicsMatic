/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

class IntogenWorkflowTest {
    @TempDir Path root;
    private Path file(String name,String text) throws IOException {
        return Files.writeString(root.resolve(name),text);
    }
    private Path packed(String name,String text) throws IOException {
        Path p=root.resolve(name);
        try(var stream=new GZIPOutputStream(Files.newOutputStream(p))) {stream.write(text.getBytes(StandardCharsets.UTF_8));}
        return p;
    }
    private Path weights(String row) throws IOException {
        return packed("cohort.step2",String.join("\t",IntogenTables.METHODS)+"\tObjective_Function\n"+row+"\t0.7\n");
    }

    @Test void trimsBeforeWeightingAndKeepsTheOriginalStoufferTail() {
        assertEquals(1e-16,IntogenStouffer.combine(new double[]{0,1,Double.NaN},new double[]{1,8,3}),2e-29);
        assertEquals(.05,IntogenStouffer.combine(new double[]{.05,1},new double[]{-2,1}),5e-15);
        assertTrue(Double.isNaN(IntogenStouffer.combine(new double[]{.01,1},new double[]{0,1})));
        assertTrue(Double.isNaN(IntogenStouffer.combine(new double[]{1,Double.NaN},new double[]{1,1})));
    }

    @Test void sourceStepTablesHaveGzipMagicAndDistinctBhFamilies() throws Exception {
        String header="SYMBOL\t"+String.join("\t",IntogenTables.METHODS.stream().map(x->"PVALUE_"+x).toList())+"\n";
        var pv=packed("cohort.step1b",header+"A\t.01\t1\t1\t1\t1\t1\t1\nB\t.04\t1\t1\t1\t1\t1\t1\nC\t.08\t1\t1\t1\t1\t1\t1\nD\t1\t1\t1\t1\t1\t1\t1\n");
        var fml=file("fml.tsv","SYMBOL\tQ_VALUE\tSAMPLES\tMUTS\tMUTS_RECURRENCE\nA\t.2\t3\t4\t2\nA\t.4\t4\t5\t2\nC\t\t1\t1\t1\n");
        var cgc=file("cgc.tsv","Gene Symbol\nA\nC\n");
        Path out=Files.createDirectory(root.resolve("weighted"));
        var result=IntogenStouffer.run(Map.of("pvalues",pv.toString(),"weights",weights("1\t0\t0\t0\t0\t0\t0").toString(),
                "cgc",cgc.toString(),"fml",fml.toString()),out);
        assertEquals(3,result.get("finite_combined_genes"));
        assertEquals(2,result.get("fml_family"));
        try(var table=IntogenTables.open(out.resolve("stouffer.tsv"),List.of("SYMBOL"))) {
            var rows=table.getRecords();
            assertEquals(List.of("A","A","B","C"),rows.stream().map(r->r.get("SYMBOL")).toList());
            assertEquals(.01,Double.parseDouble(rows.get(0).get("QVALUE_stouffer_w")),1e-14);
            assertEquals(.02,Double.parseDouble(rows.get(0).get("QVALUE_CGC_stouffer_w")),1e-14);
            assertEquals(.03,Double.parseDouble(rows.get(0).get("QVALUE_before_fml")),1e-14);
            assertEquals("",rows.get(3).get("QVALUE_stouffer_w"));
        }
        assertTrue(Files.readString(out.resolve("excluded.tsv")).contains("D\tnonfinite"));
    }

    @Test void originalIntegerFmlArrayTruncatesUnlikeFloatOrAnUnmatchedGene() throws Exception {
        String header="SYMBOL\t"+String.join("\t",IntogenTables.METHODS.stream().map(x->"PVALUE_"+x).toList())+"\n";
        var p=packed("integers.step1b",header+"A\t.02\t1\t1\t1\t1\t1\t1\nB\t.04\t1\t1\t1\t1\t1\t1\nC\t.2\t1\t1\t1\t1\t1\t1\n");
        var w=weights("1\t0\t0\t0\t0\t0\t0");
        for (String mode:List.of("integer","floating","unmatched")) {
            String value=mode.equals("floating")?"1.0":"1";
            String tail=mode.equals("unmatched")?"":"C\t"+value+"\t1\t1\t1\n";
            var f=file("fml-"+mode,"SYMBOL\tQ_VALUE\tSAMPLES\tMUTS\tMUTS_RECURRENCE\nA\t0\t1\t1\t1\nB\t"+value+"\t1\t1\t1\n"+tail);
            var out=Files.createDirectory(root.resolve(mode));
            IntogenStouffer.run(Map.of("pvalues",p.toString(),"weights",w.toString(),"fml",f.toString()),out);
            try (var table=IntogenTables.open(out.resolve("stouffer.tsv"),List.of("SYMBOL"))) {
                var rows=table.getRecords();
                assertEquals(switch(mode){case "integer"->0;case "floating"->.06;default->.04;},
                        Double.parseDouble(rows.get(0).get("QVALUE_stouffer_w")),1e-14);
            }
        }
    }

    @Test void electionRespectsMissingVotesTiesAndTheSourceBordaScoringRule() throws Exception {
        var ballots=file("ballots.tsv","METHOD\tSYMBOL\tRANK\noncodriveclustl\tA\t1\noncodriveclustl\tB\t1\n"
                +"oncodriveclustl\tC\t3\ndndscv\tB\t1\ndndscv\tA\t3\noncodrivefml\tC\t1\n");
        Path out=Files.createDirectory(root.resolve("election"));
        IntogenElection.run(Map.of("ballots",ballots.toString(),"weights",weights("1\t2\t1\t0\t0\t0\t0").toString()),out);
        try(var table=IntogenTables.open(out.resolve("ranking.tsv"),List.of("SYMBOL"))) {
            var rows=table.getRecords();
            assertEquals(List.of("B","A","C"),rows.stream().map(r->r.get("SYMBOL")).toList());
            assertEquals(List.of("76","74","74"),rows.stream().map(r->r.get("SCORE_BORDA")).toList());
            assertEquals(List.of("1","2","2"),rows.stream().map(r->r.get("RANKING_BORDA")).toList());
            assertEquals("dndscv,oncodriveclustl",rows.get(0).get("Highest_Bidder"));
        }
    }

    @Test void actualSourceExportsAndUnavailableOriginalsPublishOnlyDiagnostics() throws Exception {
        var err=new ByteArrayOutputStream();
        Path out=root.resolve("source");
        assertEquals(0,IntogenCli.run(new String[]{"export-source","--out",out.toString()},System.out,new PrintStream(err)));
        assertTrue(Files.isRegularFile(out.resolve("v2023/intogen.nf")));
        assertTrue(Files.isRegularFile(out.resolve("v2023/build/containers/dndscv/dndscv.R")));
        Path attempt=root.resolve("skip");
        assertEquals(3,IntogenCli.run(new String[]{"run-original","--input",file("input.tsv","data\n").toString(),
                "--datasets",root.toString(),"--containers",root.toString(),"--out",attempt.toString()},System.out,new PrintStream(err)));
        assertTrue(Files.readString(attempt.resolve("WARNINGS.md")).contains("intogen-combination.simg"));
        assertFalse(Files.exists(attempt.resolve("results")));
        assertFalse(Files.exists(attempt.resolve("work")));
        assertTrue(Files.isRegularFile(attempt.resolve("analysis-status.json")));
    }
}
