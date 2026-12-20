/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.UUID;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PolysolverBenchmarkTest {
    @TempDir Path root;

    private static final String HEAD="sample\ttruth_a1\ttruth_a2\ttruth_b1\ttruth_b2\ttruth_c1\ttruth_c2"
            +"\tcall_a1\tcall_a2\tcall_b1\tcall_b2\tcall_c1\tcall_c2\n";
    private static final String LINKED=HEAD.replace("sample\t","sample\tperson\t");
    private static final String MIXED="A*01:01\tA*02:01\tB*07:02\tB*08:01\tC*01:02\tC*02:02";
    private static final String HOM=MIXED.replace("A*02:01","A*01:01");
    private static final String REVERSED="A*02:01\tA*01:01\tB*08:01\tB*07:02\tC*02:02\tC*01:02";

    private static String row(String id,String truth,String call) {
        return id+"\t"+truth+"\t"+call+"\n";
    }

    private Path invoke(int code,Path input) throws IOException {
        Path out=root.resolve(UUID.randomUUID().toString());
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(code,PolysolverCli.run(new String[]{"benchmark","--input",input.toString(),
                    "--out",out.toString()},stream,stream),log::toString);
        }
        assertFalse(log.toString().contains("PRIVATE_"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).contains("PRIVATE_"));
        if (code!=0) for (String name:List.of("summary","loci","samples"))
            assertFalse(Files.exists(out.resolve(name+".tsv")));
        return out;
    }

    private Path run(int code,String text) throws IOException {
        return invoke(code,Files.writeString(root.resolve("input.tsv"),text));
    }

    private static Map<String,String> metrics(Path out) throws IOException {
        var result=new HashMap<String,String>();
        try (var t=AnalysisFileSupport.open(out.resolve("summary.tsv"),"metric","value")) {
            for (var item:t) {
                assertTrue(item.isConsistent());
                assertNull(result.put(item.get("metric"),item.get("value")));
            }
        }
        return result;
    }

    private static Map<String,String> item(Path out,String table,String key,String name) throws IOException {
        try (var t=AnalysisFileSupport.open(out.resolve(table+".tsv"),key)) {
            for (var r:t) {
                assertTrue(r.isConsistent());
                if (name.equals(r.get(key))) return r.toMap();
            }
        }
        throw new AssertionError("Missing row");
    }

    private static double number(Map<String,String> m,String key) {
        return Double.parseDouble(m.get(key));
    }

    @Test void reversedPairsAreUnphasedAndNoHomozygousDenominator() throws IOException {
        var out=run(0,HEAD+row("PRIVATE_ONE",MIXED,REVERSED));
        var m=metrics(out);
        assertEquals("1",m.get("persons"));
        assertEquals("6",m.get("correct_copies"));
        assertEquals("6",m.get("correct_species"));
        assertEquals("1",m.get("perfect_accuracy"));
        assertEquals("NA",m.get("homozygous_success"));
        assertEquals(1,number(m,"mean_precision"));
        var sample=item(out,"samples","sample","PRIVATE_ONE");
        assertEquals("PRIVATE_ONE",sample.get("person"));
        assertEquals("1",sample.get("perfect_sensitivity"));
        assertEquals("0",sample.get("missed_species"));
    }

    @Test void heterozygoteCalledAsHomozygote() throws IOException {
        var out=run(0,HEAD+row("s",MIXED,HOM));
        var m=metrics(out);
        assertEquals("5",m.get("called_species"));
        assertEquals("5",m.get("correct_copies"));
        assertEquals("1",m.get("missed_species"));
        assertEquals("0",m.get("incorrect_species"));
        assertEquals("1",m.get("perfect_precision"));
        assertEquals("0",m.get("perfect_sensitivity"));
        assertEquals(5.0/6,number(m,"sensitivity"));
        assertEquals(.5,number(item(out,"loci","locus","A"),"accuracy"));
        assertEquals(1,number(item(out,"loci","locus","B"),"accuracy"));
    }

    @Test void homozygousTruthAndHeterozygousCall() throws IOException {
        var out=run(0,HEAD+row("s",HOM,MIXED));
        var m=metrics(out);
        assertEquals("1",m.get("perfect_sensitivity"));
        assertEquals("0",m.get("perfect_precision"));
        assertEquals("0",m.get("perfect_accuracy"));
        assertEquals("1",m.get("homozygous"));
        assertEquals("0",m.get("correct_homozygous"));
        assertEquals(0,number(m,"homozygous_success"));
        assertEquals(5.0/6,number(m,"precision"));
    }

    @Test void duplicateNovelAlleleCostsOneSpeciesAndTwoCopies() throws IOException {
        var out=run(0,HEAD+row("s",HOM,HOM.replace("A*01:01","A*03:01")));
        var m=metrics(out);
        assertEquals("1",m.get("incorrect_species"));
        assertEquals("1",m.get("missed_species"));
        assertEquals("4",m.get("correct_copies"));
        assertEquals("0",item(out,"loci","locus","A").get("correct_species"));
    }

    @Test void repeatedPersonAndDistinctAggregationRules() throws IOException {
        var out=run(0,LINKED+row("s1\tPRIVATE_PERSON",MIXED,HOM)+row("s2\tPRIVATE_PERSON",HOM,MIXED));
        var m=metrics(out);
        assertEquals("2",m.get("samples"));
        assertEquals("1",m.get("persons"));
        assertEquals("12",m.get("total_copies"));
        assertEquals("10",m.get("correct_species"));
        assertEquals(10.0/11,number(m,"sensitivity"));
        assertEquals(10.0/11,number(m,"precision"));
        assertEquals(11.0/12,number(m,"mean_sensitivity"),1e-14);
        assertEquals(11.0/12,number(m,"mean_precision"),1e-14);
        assertEquals(5.0/6,number(m,"accuracy"));
        assertEquals(.5,number(m,"perfect_precision_fraction"));
        assertEquals(.5,number(m,"perfect_sensitivity_fraction"));
        assertEquals(0,number(m,"perfect_accuracy_fraction"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Repeated persons"));
    }

    @Test void gzipAndThreeDigitFields() throws IOException {
        var file=root.resolve("calls.tsv.gz");
        var sample=HOM.replace("A*01:01","A*01:123");
        try (var stream=new GZIPOutputStream(Files.newOutputStream(file))) {
            stream.write((HEAD+row("s",sample,sample)).getBytes(StandardCharsets.UTF_8));
        }
        var m=metrics(invoke(0,file));
        assertEquals("1",m.get("correct_homozygous"));
        assertEquals(1,number(m,"homozygous_success"));
        assertEquals("5",m.get("true_species"));
    }

    @Test void oneCorrectCopyPerLocusCannotCountTwice() throws IOException {
        var m=metrics(run(0,HEAD+row("s",MIXED,"A*02:01\tA*02:01\tB*08:01\tB*08:01\tC*02:02\tC*02:02")));
        assertEquals("3",m.get("correct_copies"));
        assertEquals(1,number(m,"precision"));
        assertEquals(.5,number(m,"sensitivity"));
        assertEquals(.5,number(m,"accuracy"));
    }

    @Test void emptyCohortWithHeaderIsNotPerfect() throws IOException {
        var out=run(0,LINKED);
        var m=metrics(out);
        assertEquals("0",m.get("samples"));
        assertEquals("0",m.get("persons"));
        assertEquals("NA",m.get("precision"));
        assertEquals("NA",m.get("mean_accuracy"));
        assertEquals("NA",m.get("perfect_accuracy_fraction"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void duplicateAndMissingIdentifiersFailAtomically() throws IOException {
        String valid=row("PRIVATE_ONE",MIXED,REVERSED);
        run(2,HEAD+valid+valid);
        run(2,HEAD+valid+row("",MIXED,MIXED));
        run(2,LINKED+row("s\tNA",MIXED,MIXED));
        run(2,HEAD+row(" bad ",MIXED,MIXED));
    }

    @Test void rejectAmbiguityUnexpectedLocusSuffixAndExtraFields() throws IOException {
        for (String bad:List.of("A*01","A*1:01","A*01:01:01","A*01:01G","A*01:01,A*02:01",
                "B*01:01","a*01:01","NA","", "A*01:01 ")) {
            run(2,HEAD+row("s",MIXED,MIXED.replace("A*01:01",bad)));
        }
        run(2,HEAD+row("s",MIXED.replace("C*02:02","B*01:02"),MIXED));
        run(2,HEAD+row("s",MIXED,MIXED+"\textra"));
        run(2,HEAD.replace("call_b2","call_b1")+row("s",MIXED,MIXED));
        run(2,HEAD+row("s",MIXED,MIXED)+"\n");
    }

    @Test void missingInputSkipped() throws IOException {
        invoke(3,root.resolve("missing.tsv"));
    }
}
