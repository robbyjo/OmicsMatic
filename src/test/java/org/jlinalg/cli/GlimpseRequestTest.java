/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class GlimpseRequestTest {
    private static String path(String name) { return Path.of("build","glimpse-request-only",name).toAbsolutePath().normalize().toString(); }
    private static Map<String,Object> variants(String name) {
        return new LinkedHashMap<>(Map.of("file",path(name+".bcf"),"index",path(name+".bcf.csi"),"format","BCF2_2","index_format","CSI"));
    }
    private static Map<String,Object> reads() {
        return new LinkedHashMap<>(Map.of("mapq",30,"baseq",30,"max_depth",40,"call_indels",false,
                "keep_orphan_reads",false,"ignore_orientation",false,"check_proper_pairing",false,
                "keep_failed_qc",false,"keep_duplicates",false,"illumina13",false));
    }
    private static Map<String,Object> settings(boolean one,boolean reads) {
        var m=new LinkedHashMap<String,Object>();m.put("seed",15052011);m.put("threads",1);
        m.put("chunk_mode",one?"RECURSIVE":"SEQUENTIAL");m.put("chunk",new LinkedHashMap<>());
        m.put("phase",new LinkedHashMap<>(Map.of("main",15)));m.put("likelihood_field",reads?"NOT_APPLICABLE":"PL");
        for(String k:List.of("impute_reference_only_variants","exclude_matching_reference_samples","keep_monomorphic_reference_sites","use_gl_indels"))m.put(k,false);
        m.put("initialization_file",null);m.put("sparse_maf",one?null:new NextflowParameters.NumberToken("0.0010000000000001"));
        m.put("read_filters",reads?reads():null);return m;
    }
    private static Map<String,Object> alignment(String name) {
        return new LinkedHashMap<>(Map.of("file",path(name+".bam"),"index",path(name+".bam.bai"),"format","BAM","index_format","BAI","sample",name,"ploidy",2));
    }
    private static Map<String,Object> request(boolean one,boolean reads) {
        var task=new LinkedHashMap<String,Object>();task.put("id","literal cohort task");task.put("contig","chr22");task.put("genome_build","GRCh38");
        task.put("reference",variants("reference"));task.put("genetic_map",path("map.gz"));task.put("map_policy","SUPPLIED");task.put("fasta",null);task.put("reference_allele_policy","UNASSESSED");
        var target=new LinkedHashMap<String,Object>();target.put("kind",reads?"READS":"LIKELIHOODS");
        if(reads)target.put("alignments",new ArrayList<>(List.of(alignment("sample-A"),alignment("sample-B"))));
        else { target.put("variants",variants("likelihoods"));target.put("samples",new ArrayList<>(List.of(new LinkedHashMap<>(Map.of("id","sample-A","ploidy",2)),new LinkedHashMap<>(Map.of("id","sample-B","ploidy",1))))); }
        task.put("target",target);task.put("settings",settings(one,reads));
        var process=new LinkedHashMap<String,Object>();
        process.put("wall_ms",120000);process.put("address_space_bytes",4294967296L);process.put("cpu_seconds",120);process.put("file_bytes",1073741824L);
        process.put("open_files",512);process.put("workspace_bytes",8589934592L);process.put("file_count",10000);process.put("processes",16);process.put("threads",128);process.put("sampled_rss_bytes",2147483648L);process.put("monitor_ms",25);
        var l=new LinkedHashMap<String,Object>();
        for(String k:List.of("input_bytes","file_bytes","decoded_bytes","variants","genotype_cells","alignment_records","retained_bytes","report_rows"))l.put(k,1000000000L);
        l.put("wall_ms",120000);l.put("tasks",10);l.put("samples",10000);l.put("line_characters",1000000);l.put("header_characters",1000000);l.put("chunks",10000);l.put("process",process);
        return new LinkedHashMap<>(Map.of("schema_version",1,"runtime_binding",path("runtime-binding.json"),"edition",one?"1.1.1":"2.0.1","tasks",new ArrayList<>(List.of(task)),"limits",l));
    }
    @SuppressWarnings("unchecked") private static Map<String,Object> object(Object value) { return (Map<String,Object>)value; }
    @SuppressWarnings("unchecked") private static List<Object> list(Object value) { return (List<Object>)value; }
    private static Map<String,Object> task(Map<String,Object> r) { return object(list(r.get("tasks")).get(0)); }
    private static Map<String,Object> settings(Map<String,Object> r) { return object(task(r).get("settings")); }
    private static Map<String,Object> target(Map<String,Object> r) { return object(task(r).get("target")); }

    @Test void retainsOrderedExplicitMixedPloidyLikelihoodCohort()throws Exception {
        var r=GlimpseRequest.parse(request(true,false));var t=r.tasks().get(0);
        assertEquals("1.1.1",r.edition());assertEquals("chr22",t.contig());assertEquals("GRCh38",t.genomeBuild());
        assertEquals(List.of(new GlimpseRequest.Sample("sample-A",2),new GlimpseRequest.Sample("sample-B",1)),t.target().samples());
        assertThrows(UnsupportedOperationException.class,()->r.tasks().clear());
        assertThrows(UnsupportedOperationException.class,()->t.target().samples().clear());
    }
    @Test void retainsCompleteReadPopulationAndExplicitQualitySettings()throws Exception {
        var r=GlimpseRequest.parse(request(false,true));var t=r.tasks().get(0);
        assertEquals(2,t.target().alignments().size());assertEquals("sample-B",t.target().samples().get(1).id());
        assertEquals("30",t.settings().readFilters().get("mapq"));assertEquals("30",t.settings().readFilters().get("baseq"));
        assertEquals("0.0010000000000001",t.settings().sparseMaf());
    }
    @Test void generationOneCannotSilentlyBecomeAReadCallerOrSequentialChunker() {
        assertThrows(NextflowProcess.Unavailable.class,()->GlimpseRequest.parse(request(true,true)));
        var r=request(true,false);settings(r).put("chunk_mode","SEQUENTIAL");
        assertThrows(NextflowProcess.Unavailable.class,()->GlimpseRequest.parse(r));
    }
    @Test void arbitraryCommandsAndEditionSpecificAliasesAreRefused() {
        var r=request(false,false);object(settings(r).get("phase")).put("input-GL",true);
        assertThrows(IOException.class,()->GlimpseRequest.parse(r));
        var q=request(true,false);object(settings(q).get("phase")).put("Kinit",1000);
        assertThrows(IOException.class,()->GlimpseRequest.parse(q));
        var shell=request(false,false);settings(shell).put("command","other-program");
        assertThrows(IOException.class,()->GlimpseRequest.parse(shell));
    }
    @Test void unusedModeSettingsNeverDisappearSilently() {
        var r=request(false,false);settings(r).put("read_filters",reads());assertThrows(IOException.class,()->GlimpseRequest.parse(r));
        var q=request(false,true);settings(q).put("likelihood_field","PL");assertThrows(IOException.class,()->GlimpseRequest.parse(q));
        var p=request(true,false);settings(p).put("keep_monomorphic_reference_sites",true);assertThrows(IOException.class,()->GlimpseRequest.parse(p));
    }
    @Test void stateSelectionCanBeDisabledOnlyWithAnExplicitStateList()throws Exception {
        var r=request(false,false);object(settings(r).get("phase")).put("Kpbwt",0);
        assertThrows(IOException.class,()->GlimpseRequest.parse(r));
        settings(r).put("initialization_file",path("complete-state-list.txt"));
        assertEquals("0",GlimpseRequest.parse(r).tasks().get(0).settings().phase().get("Kpbwt"));
    }
    @Test void scientificNumberTokensArePreservedAndNonfiniteOrUnderflowedDomainsRefused()throws Exception {
        var r=request(false,false);object(settings(r).get("phase")).put("err-imp",new NextflowParameters.NumberToken("1.0000000000000000001e-12"));
        assertEquals("1.0000000000000000001e-12",GlimpseRequest.parse(r).tasks().get(0).settings().phase().get("err-imp"));
        for(Object value:List.of("0.01",Double.NaN,Double.POSITIVE_INFINITY,new NextflowParameters.NumberToken("1e-100"),2)) {
            var q=request(false,false);object(settings(q).get("phase")).put("err-imp",value);assertThrows(IOException.class,()->GlimpseRequest.parse(q));
        }
    }
    @Test void duplicatedOrSexDerivedSamplesAndEmptyTargetsAreRefused() {
        var r=request(true,false);list(target(r).get("samples")).add(new LinkedHashMap<>(Map.of("id","sample-A","ploidy",2)));
        assertThrows(IOException.class,()->GlimpseRequest.parse(r));
        var q=request(true,false);object(list(target(q).get("samples")).get(0)).put("ploidy","M");assertThrows(IOException.class,()->GlimpseRequest.parse(q));
        var empty=request(false,true);list(target(empty).get("alignments")).clear();assertThrows(IOException.class,()->GlimpseRequest.parse(empty));
    }
    @Test void cramRequiresDeclaredLocalReferenceAndCompressedFastaRequiresGzi()throws Exception {
        var r=request(false,true);var a=object(list(target(r).get("alignments")).get(0));a.put("format","CRAM");a.put("index_format","CRAI");
        assertThrows(NextflowProcess.Unavailable.class,()->GlimpseRequest.parse(r));
        var fasta=new LinkedHashMap<String,Object>(Map.of("file",path("genome.fa.gz"),"fai",path("genome.fa.gz.fai"),"format","FASTA_BGZF"));fasta.put("gzi",null);
        task(r).put("fasta",fasta);task(r).put("reference_allele_policy","REQUIRE_MATCH");assertThrows(IOException.class,()->GlimpseRequest.parse(r));
        fasta.put("gzi",path("genome.fa.gz.gzi"));assertEquals("FASTA_BGZF",GlimpseRequest.parse(r).tasks().get(0).fasta().format());
    }
    @Test void implicitMapAndFastaPoliciesAreRefused() {
        var r=request(true,false);task(r).put("genetic_map",null);assertThrows(IOException.class,()->GlimpseRequest.parse(r));
        var q=request(true,false);task(q).put("reference_allele_policy","REQUIRE_MATCH");assertThrows(IOException.class,()->GlimpseRequest.parse(q));
    }
    @Test void lateInvalidTaskAndWholeCohortCapacitiesRefuseTheRequest() {
        var r=request(false,true);var late=new LinkedHashMap<>(task(r));late.put("id","late-task");late.put("contig","chr:22");list(r.get("tasks")).add(late);
        assertThrows(IOException.class,()->GlimpseRequest.parse(r));
        var q=request(true,false);list(q.get("tasks")).add(new LinkedHashMap<>(task(q)));object(list(q.get("tasks")).get(1)).put("id","second-task");object(q.get("limits")).put("tasks",1);
        assertThrows(IOException.class,()->GlimpseRequest.parse(q));
        var p=request(false,true);object(p.get("limits")).put("samples",1);assertThrows(IOException.class,()->GlimpseRequest.parse(p));
    }
    @Test void sourceParameterAndLiteralIdentityBoundariesAreEnforced() {
        for(int depth:new int[]{0,9}) { var r=request(false,true);object(settings(r).get("read_filters")).put("max_depth",depth);assertThrows(IOException.class,()->GlimpseRequest.parse(r)); }
        var r=request(true,false);object(settings(r).get("phase")).put("main",16);assertThrows(IOException.class,()->GlimpseRequest.parse(r));
        var q=request(false,true);object(list(target(q).get("alignments")).get(0)).put("sample","needs renaming");assertThrows(IOException.class,()->GlimpseRequest.parse(q));
        var index=request(false,false);object(task(index).get("reference")).put("index_format","TBI");assertThrows(IOException.class,()->GlimpseRequest.parse(index));
        var version=request(false,false);version.put("edition","latest");assertThrows(NextflowProcess.Unavailable.class,()->GlimpseRequest.parse(version));
        var sparse=request(false,false);settings(sparse).put("sparse_maf",0.5);assertThrows(IOException.class,()->GlimpseRequest.parse(sparse));
    }
}
