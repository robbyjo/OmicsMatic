/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.junit.jupiter.api.Assertions.*;

class Yap168MappingTest {
    @TempDir Path temp;
    private Map<String,Object> example()throws IOException {
        var result=new LinkedHashMap<String,Object>();for(var row:object(SimpleJson.parse(utf8(Yap168Runtime.asset("mapping-request-example.json")))).entrySet())result.put(text(row.getKey()),row.getValue());
        for(String key:List.of("bismark_runtime_binding","yap_runtime_binding","reference_fasta","chromosome_sizes"))result.put(key,temp.resolve(key).toString());
        result.put("cells",List.of(Map.of("id","literal α cell ","read1",temp.resolve("r1").toString(),"read2",temp.resolve("r2").toString())));return result;
    }
    private Yap168Request.Request parse(Map<String,Object> value)throws IOException{return Yap168Request.parse(value);}
    @Test void preservesExplicitSourceEngineAndSignedSlicing()throws Exception {
        var d=example();d.put("splitting",Map.of("trim_b",Long.MIN_VALUE,"size_l",0,"size_r",Long.MAX_VALUE,"size_m",-1));var r=parse(d);
        assertTrue(r.twoPass());assertEquals("bowtie-1.3.1",r.aligner());assertEquals(Long.MIN_VALUE,r.split().trimBoth());assertEquals("literal α cell ",r.cells().get(0).id());
        d.put("aligner_profile","bowtie2-2.3.0");assertThrows(IOException.class,()->parse(d));d.put("engine_basis","METHODS_BOWTIE2");assertEquals("bowtie2-2.3.0",parse(d).aligner());
    }
    @Test void onePassCannotQuietlyRetainContactOrBismarkDedupSettings()throws Exception {
        var d=example();d.put("mode","SNMC_ONE_PASS");d.put("aligner_profile","bowtie2-2.3.0");assertThrows(IOException.class,()->parse(d));
        d.put("splitting",null);d.put("contacts",null);assertFalse(parse(d).twoPass());d.put("deduplication","BISMARK_PER_SAMPLE_BEFORE_GROUPS");assertThrows(IOException.class,()->parse(d));
    }
    @Test void rejectsUnresolvedPatchesDuplicateCellsAndImplicitSettings()throws Exception {
        var d=example();d.put("bismark_release_tag","0.20");assertThrows(NextflowProcess.Unavailable.class,()->parse(d));d.put("bismark_release_tag","0.20.1");
        var cell=list(d.get("cells")).get(0);d.put("cells",List.of(cell,cell));assertThrows(IOException.class,()->parse(d));d.put("cells",List.of(cell));d.remove("read_names");assertThrows(IOException.class,()->parse(d));
    }
    @Test void rejectsFloatSliceAndIncompleteContactWitnessPolicy()throws Exception {
        var d=example();d.put("splitting",Map.of("trim_b",1.0,"size_l",40,"size_r",40,"size_m",30));assertThrows(IOException.class,()->parse(d));
        var bad=example();bad.put("contacts",Map.of("min_gap",2500,"keep_source_split_tables",false));assertThrows(IOException.class,()->parse(bad));
    }
    private Path gzip(String name,String value)throws IOException {
        Path file=temp.resolve(name);try(var stream=new GZIPOutputStream(Files.newOutputStream(file))){stream.write(value.getBytes(StandardCharsets.UTF_8));}return file;
    }
    @Test void wholeAllcCountsAndConcatenatedMembersAreRetained()throws Exception {
        Path file=gzip("allc.gz","chr1\t1\t+\tCGN\t1\t2\t1\n");Path second=gzip("second.gz","chr1\t2\t-\tCGN\t3\t4\t1\n");Files.write(file,Files.readAllBytes(second),StandardOpenOption.APPEND);
        var result=Yap168Outputs.allc(file,Map.of("chr1",100L),parse(example()).limits(),()->{});assertEquals(2,result.rows());assertEquals(4,result.methylated());assertEquals(6,result.coverage());
    }
    @Test void invalidLastAllcRowAndGzipTrailerAreNotAdmittedAsPrefix()throws Exception {
        var limits=parse(example()).limits();Path bad=gzip("last.gz","chr1\t1\t+\tCGN\t1\t2\t1\nchr1\t2\t-\tCGN\t9\t4\t1\n");assertThrows(IOException.class,()->Yap168Outputs.allc(bad,Map.of("chr1",100L),limits,()->{}));
        Path truncated=gzip("truncated.gz","chr1\t1\t+\tCGN\t1\t2\t1\n");byte[] bytes=Files.readAllBytes(truncated);Files.write(truncated,Arrays.copyOf(bytes,bytes.length-3));assertThrows(IOException.class,()->Yap168Outputs.allc(truncated,Map.of("chr1",100L),limits,()->{}));
    }
    @Test void literalContactStrictGapAndDuplicatesArePreserved()throws Exception {
        var limits=parse(example()).limits();String row="1\tchr1\t10\t0\t0\tchr1\t2511\t1\n";Path good=gzip("contact.gz",row+row);
        assertEquals(2,Yap168Outputs.contacts(good,Map.of("chr1",10000L),2500,limits,()->{}).rows());
        Path boundary=gzip("boundary.gz",row.replace("2511","2510"));assertThrows(IOException.class,()->Yap168Outputs.contacts(boundary,Map.of("chr1",10000L),2500,limits,()->{}));
    }
    @Test void completeCutadaptReportMustCoverActualPopulation()throws Exception {
        Path report=Files.writeString(temp.resolve("trim.txt"),"status\tin_reads\tout_reads\nOK\t10\t9\n");assertEquals(9,Yap168Outputs.trim(report,10).output());assertThrows(IOException.class,()->Yap168Outputs.trim(report,9));
        Files.writeString(report,"status\tin_reads\tout_reads\nWARN\t10\t9\n");assertTrue(Yap168Outputs.trim(report,10).warning());assertEquals("WARN",Yap168Outputs.trim(report,10).status());
        Files.writeString(report,"status\tin_reads\tout_reads\nOK\t10\t9\nstatus\tin_reads\tout_reads\nOK\t1\t1\n");assertThrows(IOException.class,()->Yap168Outputs.trim(report,100));
    }
    @Test void setupExportIsSeparateAndExistingOutputIsPreserved()throws Exception {
        var out=new PrintStream(new ByteArrayOutputStream());Path root=temp.resolve("setup");assertEquals(0,Yap168ToolsCli.run(new String[]{"--export-setup",root.toString()},out,out));
        assertTrue(Files.isRegularFile(root.resolve("yap168-runtime/prepare_runtime.py")));assertArrayEquals(Yap168Runtime.asset("original_contacts.py"),Files.readAllBytes(root.resolve("yap168-runtime/original_contacts.py")));assertFalse(Files.exists(root.resolve("COMPLETED.json")));
        var before=tree(root,1000,10000000,10000000,()->{});assertEquals(2,Yap168ToolsCli.run(new String[]{"--export-setup",root.toString()},out,out));assertEquals(before,tree(root,1000,10000000,10000000,()->{}));
    }
    @Test void existingAnalysisOutputIsNotClaimedEvenWhenRuntimeIsUnavailable()throws Exception {
        Path root=Files.createDirectory(temp.resolve("existing"));Files.writeString(root.resolve("keep"),"unique");var stream=new PrintStream(new ByteArrayOutputStream());
        assertEquals(2,Yap168ToolsCli.run(new String[]{"--request",temp.resolve("missing").toString(),"--out",root.toString()},stream,stream));assertEquals("unique",Files.readString(root.resolve("keep")));assertFalse(Files.exists(root.resolve("FAILURE.json")));
    }
}
