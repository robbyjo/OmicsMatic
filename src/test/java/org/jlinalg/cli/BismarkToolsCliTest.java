/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.FastaIndexes;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.junit.jupiter.api.Assertions.*;

class BismarkToolsCliTest {
    @TempDir Path temp;
    record Fixture(Path request,Path coverage,Path genome) { }
    Fixture fixture(boolean badSecond,boolean cgOnly)throws IOException {
        Path fasta=temp.resolve("reference.fa");Files.writeString(fasta,">one\nACGTA\n");FastaIndexes.build(fasta).write(Path.of(fasta+".fai"));
        Path coverage=temp.resolve("coverage.txt"),genome=temp.resolve("genome.txt"),other=temp.resolve("other.txt");
        Files.writeString(coverage,"one\t2\t2\t25\t1\t3\none\t3\t3\t75\t3\t1\n");
        Files.writeString(genome,"one\t2\t+\t1\t3\tCG\tCGT\none\t3\t-\t3\t1\tCG\tCGT\n");
        Files.writeString(other,badSecond?"one\t2\t+\t3\t1\tCG\tCGT\none\t3\t-\t1\t3\tCG\tCGT\n":Files.readString(genome));
        var request=new LinkedHashMap<String,Object>();request.put("schema_version",2);request.put("reference",Map.of("fasta",fasta.toRealPath(),"fai",Path.of(fasta+".fai").toRealPath()));
        request.put("coordinates",Map.of("coverage","ONE_BASED","genome_wide","ONE_BASED"));request.put("contexts",cgOnly?"CG_ONLY":"ALL_CX");
        request.put("limits",Map.of("report_pairs",2,"records_per_report",100,"file_bytes",1000000,"total_input_bytes",10000000,"contig_bases",100));
        request.put("report_pairs",List.of(Map.of("id","sample-A","bismark_release_tag","0.16.2","coverage",coverage.toRealPath(),"genome_wide",genome.toRealPath()),Map.of("id","sample-B","bismark_release_tag","0.16.2","coverage",coverage.toRealPath(),"genome_wide",other.toRealPath())));
        Path file=temp.resolve("request.json");writeJson(file,request);return new Fixture(file,coverage,genome);
    }
    int run(Path request,Path output,ByteArrayOutputStream errors) {
        return BismarkToolsCli.run(new String[]{"--audit-request",request.toString(),"--out",output.toString()},new PrintStream(new ByteArrayOutputStream(),true,StandardCharsets.UTF_8),new PrintStream(errors,true,StandardCharsets.UTF_8));
    }
    @Test void completeCohortRetainsExactInputsAndReportsExplicitNativeScope()throws Exception {
        var f=fixture(false,true);Path out=temp.resolve("audit");var errors=new ByteArrayOutputStream();assertEquals(0,run(f.request,out,errors),()->errors.toString(StandardCharsets.UTF_8));
        var completed=object(json(out.resolve("COMPLETED.json"),1000000));assertEquals("COMPLETE_NATIVE_BISMARK_REPORT_COHORT_AUDIT",completed.get("status"));assertEquals(2L,integer(completed.get("report_pairs"),0,10));assertEquals(Boolean.FALSE,completed.get("upstream_adapter_qualified"));
        assertEquals(2,list(json(out.resolve("REPORTS.json"),1000000)).size());assertArrayEquals(Files.readAllBytes(f.coverage),Files.readAllBytes(out.resolve("inputs/pair-000001-coverage")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("CG_ONLY"));assertFalse(Files.exists(out.resolve("FAILURE.json")));
    }
    @Test void laterPairMismatchCannotProduceACompletePrefixOrRepairOriginalCounts()throws Exception {
        var f=fixture(true,false);byte[] original=Files.readAllBytes(temp.resolve("other.txt"));Path out=temp.resolve("failure");var errors=new ByteArrayOutputStream();
        assertEquals(2,run(f.request,out,errors));assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertFalse(Files.exists(out.resolve("REPORTS.json")));
        assertTrue(Files.exists(out.resolve("FAILURE.json")));assertTrue(errors.toString(StandardCharsets.UTF_8).contains("FAIL2 - NO COMPLETE RESULT"));assertArrayEquals(original,Files.readAllBytes(temp.resolve("other.txt")));assertArrayEquals(original,Files.readAllBytes(out.resolve("inputs/pair-000002-genome")));
    }
    @Test void wholeCohortCapacityAndReferenceIndexMismatchAreRefused()throws Exception {
        var f=fixture(false,false);String original=Files.readString(f.request);Files.writeString(f.request,original.replace("\"report_pairs\":2","\"report_pairs\":1"));
        Path out=temp.resolve("capacity");assertEquals(2,run(f.request,out,new ByteArrayOutputStream()));assertFalse(Files.exists(out.resolve("COMPLETED.json")));
        Files.writeString(f.request,original);Files.writeString(temp.resolve("reference.fa.fai"),"one\t5\t0\t5\t6\n");Path bad=temp.resolve("index");assertEquals(2,run(f.request,bad,new ByteArrayOutputStream()));assertFalse(Files.exists(bad.resolve("COMPLETED.json")));
    }
    @Test void existingOutputsAndUnknownRequestFieldsRemainUntouched()throws Exception {
        var f=fixture(false,false);Path out=Files.createDirectory(temp.resolve("existing"));Path marker=out.resolve("unique.txt");Files.writeString(marker,"keep exact");
        assertEquals(2,run(f.request,out,new ByteArrayOutputStream()));assertEquals("keep exact",Files.readString(marker));assertEquals(1,Objects.requireNonNull(out.toFile().list()).length);
        String text=Files.readString(f.request);Files.writeString(f.request,text.replaceFirst("\\{","{\"silent_repair\":true,"));Path unknown=temp.resolve("unknown");assertEquals(2,run(f.request,unknown,new ByteArrayOutputStream()));assertFalse(Files.exists(unknown.resolve("COMPLETED.json")));
    }
    @Test void setupExportDoesNotInstallOrRunUpstreamSoftware()throws Exception {
        Path out=temp.resolve("setup");assertEquals(0,BismarkToolsCli.run(new String[]{"--export-setup",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream())));
        var exported=object(json(out.resolve("EXPORT.json"),1000000));assertEquals(Boolean.FALSE,exported.get("installation_performed"));assertEquals(Boolean.FALSE,exported.get("analysis_performed"));
        assertTrue(Files.readString(out.resolve("SETUP.txt")).contains("SKIP3"));assertTrue(Files.exists(out.resolve("prepare_runtime.py")));assertFalse(Files.exists(out.resolve("runtime-binding.json")));
    }
    @Test void exactSource020BoundaryOmissionHasProminentRetainedCountWarning()throws Exception {
        var f=fixture(false,false);Path fasta=temp.resolve("reference.fa");Files.writeString(fasta,">one\nACG\n");Files.delete(Path.of(fasta+".fai"));FastaIndexes.build(fasta).write(Path.of(fasta+".fai"));
        Files.writeString(f.coverage,"one\t3\t3\t50\t1\t1\n");Files.writeString(f.genome,"");Files.writeString(temp.resolve("other.txt"),"");Files.writeString(f.request,Files.readString(f.request).replace("0.16.2","0.20.1"));Path out=temp.resolve("source020");var errors=new ByteArrayOutputStream();
        assertEquals(0,run(f.request,out,errors),()->errors.toString(StandardCharsets.UTF_8));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("covered final-base calls retained"));
        var report=object(list(json(out.resolve("REPORTS.json"),1000000)).get(0));assertEquals(1L,integer(object(report.get("coverage")).get("source_excluded_boundary_rows"),0,10));
        Files.writeString(f.request,Files.readString(f.request).replace("0.20.1","0.20"));assertEquals(2,run(f.request,temp.resolve("ambiguous"),new ByteArrayOutputStream()));
    }
}
