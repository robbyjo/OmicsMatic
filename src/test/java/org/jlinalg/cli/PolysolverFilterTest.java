/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.UUID;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PolysolverFilterTest {
    @TempDir Path tmp;
    private static final String RAW="contig\tposition\tt_ref_count\tt_alt_count\tn_ref_count\tn_alt_count\tjudgement";
    private static final String ANNOTATED="individual\t"+RAW+"\tprotein_change\n";
    private static final String ID="PRIVATE_CASE";

    private static String call(String sample,String allele,int count,String change) {
        return sample+"\t"+allele+"\t19\t12\t"+count+"\t4\t0\tKEEP\t"+change+"\n";
    }

    private Path invoke(int expected,Path input) throws IOException {
        Path dir=tmp.resolve(UUID.randomUUID().toString());
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(expected,PolysolverCli.run(new String[]{"filter","--input",input.toString(),
                    "--out",dir.toString()},stream,stream),log::toString);
        }
        assertFalse(log.toString().contains(ID));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertFalse(Files.readString(dir.resolve("WARNINGS.md")).contains(ID));
        if (expected!=0) for (var name:List.of("filtered","ambiguous","synonymous","nonsynonymous","decisions","summary"))
            assertFalse(Files.exists(dir.resolve(name+".tsv")));
        return dir;
    }

    private Path run(int expected,String content) throws IOException {
        return invoke(expected,Files.writeString(tmp.resolve("input.tsv"),content));
    }

    private static String read(Path dir,String name) throws IOException {
        return Files.readString(dir.resolve(name+".tsv"));
    }

    @Test void rawMuTectCountGateIsNotAnAnnotation() throws IOException {
        String pass="a\t19\t5\t7\t15\t0\tKEEP\n";
        String lower="a\t20\t4\t2\t14\t0\tKEEP\n";
        Path dir=run(0,"##MuTect:1.1.6\n"+RAW+"\n"+pass+lower+
                "b\t21\t6\t1\t2\t0\tKEEP\nc\t22\t1\t9\t6\t1\tKEEP\nd\t23\t2\t3\t6\t0\tREJECT\n");
        assertEquals(RAW+"\n"+pass+lower,read(dir,"filtered"));
        assertEquals(RAW+"\n",read(dir,"ambiguous"));
        assertTrue(read(dir,"summary").contains("count_pass\t2\n"));
        assertTrue(read(dir,"decisions").contains("3\tCOUNT_SCREEN_ONLY\tno\tNA\n"));
        assertTrue(read(dir,"decisions").contains("5\tLOW_TUMOR_ALT"));
        assertTrue(read(dir,"decisions").contains("6\tNORMAL_ALT"));
        assertTrue(read(dir,"decisions").contains("7\tNOT_KEEP"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("COUNT SCREEN ONLY"));
        assertFalse(Files.exists(dir.resolve("nonsynonymous.tsv")));
    }

    @Test void removeEveryDuplicateOnlyAfterFiltering() throws IOException {
        String eligible=call(ID,"a",2,"p.L12Q");
        String another=call("other","b",3,"p.L12Q");
        Path dir=run(0,ANNOTATED+eligible+call(ID,"a",1,"p.G11R")+call(ID,"a",6,"intron")+
                call(ID,"b",5,"p.L12Q")+call(ID,"b",7,"p.T17A")+another);
        assertEquals(ANNOTATED+eligible+another,read(dir,"filtered"));
        assertEquals(2,read(dir,"decisions").lines().filter(x->x.contains("MULTIPLE_PER_ALLELE")).count());
        assertTrue(read(dir,"decisions").contains("INTRON"));
        assertTrue(read(dir,"summary").contains("count_pass\t4\n"));
    }

    @Test void compareAllelesWithinIndividualAndPreserveGroupOrder() throws IOException {
        String first=call(ID,"a",3,"p.A12Q");
        String other=call("other","b",2,"p.A12Q");
        String second=call(ID,"c",4,"p.R45T");
        String best=call(ID,"d",8,"p.A12Q");
        Path dir=run(0,ANNOTATED+first+other+second+best);
        assertEquals(ANNOTATED+best+second+other,read(dir,"filtered"));
        assertEquals(read(dir,"filtered"),read(dir,"nonsynonymous"));
        assertEquals(ANNOTATED,read(dir,"ambiguous"));
        assertTrue(read(dir,"decisions").contains("2\tLOWER_SUPPORT\tno"));
    }

    @Test void firstMaximumSurvivesAndAllContendersAreReported() throws IOException {
        String low=call(ID,"a",3,"p.A12Q");
        String best1=call(ID,"b",7,"p.A12Q");
        String best2=call(ID,"c",7,"p.A12Q");
        for (String[] pair:List.of(new String[]{best1,best2},new String[]{best2,best1})) {
            String text=ANNOTATED+low+pair[0]+pair[1];
            Path dir=run(0,text);
            assertEquals(ANNOTATED+pair[0],read(dir,"filtered"));
            assertEquals(text,read(dir,"ambiguous"));
            assertTrue(read(dir,"decisions").contains("2\tLOWER_SUPPORT\tyes"));
            assertTrue(read(dir,"decisions").contains("3\tTIED_FIRST\tyes"));
            assertTrue(read(dir,"decisions").contains("4\tTIED_OTHER\tyes"));
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("Tied support"));
        }
    }

    @Test void preserveSynonymousExclusionsAndStopLabels() throws IOException {
        String syn=call(ID,"s",2,"p.Q12Q");
        String nonsyn=call(ID,"n",2,"p.R35*");
        String specials=call(ID,"a",2,"p.A269A")+call(ID,"b",3,"p.T214T")+call(ID,"c",4,"p.T238T");
        Path dir=run(0,ANNOTATED+syn+specials+nonsyn);
        assertEquals(ANNOTATED+syn+specials+nonsyn,read(dir,"filtered"));
        assertEquals(ANNOTATED+syn,read(dir,"synonymous"));
        assertEquals(ANNOTATED+nonsyn,read(dir,"nonsynonymous"));
        assertTrue(read(dir,"summary").contains("excluded\t3\n"));
    }

    @Test void warnOnUnparsedChangeAndWholeLineKeep() throws IOException {
        String record=call("KEEP_case","a",2,"unknown").replace("\tKEEP\t","\tREJECT\t");
        Path dir=run(0,ANNOTATED+record);
        assertEquals(ANNOTATED+record,read(dir,"synonymous"));
        assertTrue(read(dir,"summary").contains("judgement_disagreements\t1\n"));
        assertTrue(read(dir,"summary").contains("unparsed_changes\t1\n"));
        String warnings=Files.readString(dir.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("whole-line KEEP"));
        assertTrue(warnings.contains("Unparsed"));
    }

    @Test void namedColumnsGzipAndEmptyUnusedValues() throws IOException {
        String text="position\tcontig\tjudgement\tt_alt_count\tn_alt_count\tn_ref_count\tt_ref_count\tunused\n"
                +"12\tchr6\tKEEP\t3\t0\t6\t19\t\n";
        Path input=tmp.resolve("calls.tsv.gz");
        try (var gz=new GZIPOutputStream(Files.newOutputStream(input))) {
            gz.write(text.replace("\n","\r\n").getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(text,read(invoke(0,input),"filtered"));
    }

    @Test void skippedOrEmpty() throws IOException {
        invoke(3,tmp.resolve("absent"));
        for (String text:List.of(ANNOTATED,ANNOTATED+call(ID,"a",1,"p.R2Q"))) {
            Path dir=run(0,text);
            assertEquals(ANNOTATED,read(dir,"filtered"));
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("NO_RESULT"));
        }
    }

    @Test void invalidInputsNeverPublishPartialResults() throws IOException {
        String valid=ANNOTATED+call(ID,"a",3,"p.P12L");
        String row=call(ID,"b",2,"p.Y23R");
        for (String invalid:List.of("##Empty file\n",RAW+"\tindividual\n",RAW+"\tprotein_change\n",
                RAW+"\tposition\n",RAW.replace("t_alt_count","x")+"\n",valid+"bad\n",
                valid+row.replace("\t2\t","\t-1\t"),valid+row.replace("\t4\t","\tN/A\t"),
                valid+row.replace("\t19\t","\t0\t"),valid+row.replace("p.Y23R",""),
                valid+row.replace("\t2\t","\t9223372036854775808\t"))) run(2,invalid);
    }
}
