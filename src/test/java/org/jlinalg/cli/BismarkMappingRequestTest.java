/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.junit.jupiter.api.Assertions.*;

class BismarkMappingRequestTest {
    @TempDir Path temp;
    Map<String,Object> sample(String id,String cell,String layout) {
        var lane=new LinkedHashMap<String,Object>();lane.put("read1",temp.resolve(id.hashCode()+"-r1.fq").toString());lane.put("read2",layout.equals("PAIRED_DIRECTIONAL")?temp.resolve(id.hashCode()+"-r2.fq").toString():null);
        return new LinkedHashMap<>(Map.of("id",id,"cell_type",cell,"layout",layout,"lanes",List.of(lane)));
    }
    Map<String,Object> group(String id,String cell,List<String> members){return new LinkedHashMap<>(Map.of("id",id,"cell_type",cell,"sample_ids",members,"header_policy","FIRST_HEADER_WITH_IDENTICAL_SQ_RG"));}
    Map<String,Object> request() {
        var process=Map.ofEntries(Map.entry("wall_ms",300000),Map.entry("address_space_bytes",8589934592L),Map.entry("cpu_seconds",300),Map.entry("file_bytes",1000000000L),Map.entry("open_files",256),Map.entry("workspace_bytes",4000000000L),Map.entry("file_count",10000),Map.entry("processes",32),Map.entry("threads",64),Map.entry("sampled_rss_bytes",2147483648L),Map.entry("monitor_ms",50));
        var limits=Map.ofEntries(Map.entry("cohort_wall_ms",1800000),Map.entry("maximum_samples",10),Map.entry("maximum_lanes",20),Map.entry("maximum_groups",10),Map.entry("reads_per_lane",1000000),Map.entry("report_rows",1000000),Map.entry("file_bytes",1000000000L),Map.entry("total_input_bytes",2000000000L),Map.entry("contig_bases",10000000),Map.entry("record_characters",1000000),Map.entry("process",process));
        return new LinkedHashMap<>(Map.ofEntries(Map.entry("schema_version",1),Map.entry("runtime_binding",temp.resolve("missing/runtime-binding.json").toString()),Map.entry("bismark_release_tag","0.16.2"),Map.entry("aligner_profile","bowtie2-2.4.1"),Map.entry("reference_fasta",temp.resolve("original.fa").toString()),Map.entry("samples",List.of(sample("donor A ","oRG","PAIRED_DIRECTIONAL"),sample("donor-B","oRG","PAIRED_DIRECTIONAL"))),Map.entry("groups",List.of(group("same-cell-type","oRG",List.of("donor-B","donor A ")))),Map.entry("contexts","ALL_CX"),Map.entry("deduplication","BISMARK_PER_SAMPLE_BEFORE_GROUPS"),Map.entry("limits",limits)));
    }
    @Test void preservesLiteralSampleIdentityDeclaredLaneAndReplicateOrder()throws Exception {
        var parsed=BismarkMappingRequest.parse(request());assertEquals("donor A ",parsed.samples().get(0).id());assertEquals(List.of(1,0),parsed.groups().get(0).samples());assertTrue(parsed.groups().get(0).paired());
        assertEquals(2,parsed.samples().size());assertEquals(1,parsed.samples().get(0).lanes().size());
    }
    @Test void omittedUnknownOrMultiplyAssignedSamplesNeverBecomeACompleteSubset() {
        for(List<?> groups:List.of(List.of(group("g","oRG",List.of("donor A "))),List.of(group("g","oRG",List.of("unknown","donor-B"))),List.of(group("g","oRG",List.of("donor A ","donor-B")),group("g2","oRG",List.of("donor-B"))))) {
            var value=request();value.put("groups",groups);assertThrows(IOException.class,()->BismarkMappingRequest.parse(value));
        }
    }
    @Test void cellTypeAndExtractionPairingCannotBeSilentlyMixed() {
        var cell=request();cell.put("groups",List.of(group("g","vRG",List.of("donor A ","donor-B"))));assertThrows(IOException.class,()->BismarkMappingRequest.parse(cell));
        var layout=request();layout.put("samples",List.of(sample("donor A ","oRG","PAIRED_DIRECTIONAL"),sample("donor-B","oRG","SINGLE_PBAT")));assertThrows(IOException.class,()->BismarkMappingRequest.parse(layout));
    }
    @Test void wrongDedupOrderImplicitHeaderRepairAndUnqualifiedVersionCouplingsAreRefused() {
        var order=request();order.put("deduplication","DEDUP_AFTER_MERGE");assertThrows(IOException.class,()->BismarkMappingRequest.parse(order));
        var header=request();var g=group("g","oRG",List.of("donor A ","donor-B"));g.put("header_policy","RENAME_IDS");header.put("groups",List.of(g));assertThrows(IOException.class,()->BismarkMappingRequest.parse(header));
        var profile=request();profile.put("aligner_profile","bowtie-1.3.1");assertThrows(NextflowProcess.Unavailable.class,()->BismarkMappingRequest.parse(profile));
    }
    @Test void yapCannotBeSubstitutedByWgbsAndEveryCapacityIsExplicit() {
        var yap=request();yap.put("samples",List.of(sample("donor A ","oRG","YAP_TWO_PASS")));assertThrows(IOException.class,()->BismarkMappingRequest.parse(yap));
        var capacity=request();var limits=new LinkedHashMap<String,Object>();((Map<?,?>)capacity.get("limits")).forEach((k,v)->limits.put((String)k,v));limits.put("maximum_samples",1);capacity.put("limits",limits);assertThrows(IOException.class,()->BismarkMappingRequest.parse(capacity));
        var extra=request();extra.put("arbitrary_mapper_flags","--upto 1");assertThrows(IOException.class,()->BismarkMappingRequest.parse(extra));
    }
    @Test void missingOrForbiddenRuntimeSkipsBeforeOriginalAnalysisWithRequiredAction()throws Exception {
        Path file=temp.resolve("request.json");writeJson(file,request());Path out=temp.resolve("skipped");var errors=new ByteArrayOutputStream();int code=BismarkToolsCli.run(new String[]{"--request",file.toString(),"--out",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(errors,true,StandardCharsets.UTF_8));
        assertEquals(3,code,()->errors.toString(StandardCharsets.UTF_8));assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertFalse(Files.exists(out.resolve("workspace")));assertEquals("SKIP3",object(json(out.resolve("FAILURE.json"),1000000)).get("status"));assertTrue(errors.toString(StandardCharsets.UTF_8).contains("SKIP3 - ANALYSIS SKIPPED"));
    }
}
