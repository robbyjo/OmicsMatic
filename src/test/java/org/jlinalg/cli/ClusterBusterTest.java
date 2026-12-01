package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class ClusterBusterTest {
    @TempDir Path temporary;
    private static Map<?,?> reference()throws IOException {
        try(var in=ClusterBusterTest.class.getResourceAsStream("/org/jlinalg/omics/clusterbuster/ORIGINAL-REFERENCE.json")){
            if(in==null)throw new IOException("Original reference fixture missing");return object(SimpleJson.parse(utf8(in.readAllBytes())));
        }
    }
    private static byte[] decoded(Object value)throws IOException {return Base64.getDecoder().decode(text(value));}
    private static Map<String,Object> capacities(){
        var b=new LinkedHashMap<String,Object>();
        b.put("maximum_input_bytes",10_000_000);b.put("maximum_sequences",10000);b.put("maximum_total_bases",10_000_000);b.put("maximum_sequence_bases",1_000_000);b.put("maximum_groups",10000);b.put("maximum_motifs",100000);b.put("maximum_motif_width",10000);b.put("maximum_scan_cells",1_000_000_000_000L);b.put("maximum_output_rows",1_000_000);b.put("maximum_output_bytes",100_000_000);b.put("maximum_member_bytes",50_000_000);b.put("maximum_files",10000);b.put("timeout_seconds",120);return b;
    }
    private static Map<String,Object> options(){
        var o=new LinkedHashMap<String,Object>();o.put("cluster_score",0);o.put("motif_score",3);o.put("expected_gap",null);o.put("local_range",100);o.put("background_padding",0);o.put("mask_lowercase",false);o.put("pseudocount",0.375);o.put("keep_top",0);o.put("genomic_coordinates",null);o.put("tau",0);o.put("output_format",5);return o;
    }
    private Map<String,Object> request(Path root,Object options){
        var r=new LinkedHashMap<String,Object>();r.put("schema_version",1);r.put("operation",ClusterBusterData.OPERATION);r.put("runtime",root.resolve("runtime-binding.json").toString());r.put("fasta",root.resolve("inputs/sequences.fa").toString());r.put("groups",List.of(Map.of("label","same literal group label","matrices",root.resolve("inputs/group-0.cb").toString())));r.put("options",options);r.put("capacities",capacities());return r;
    }
    private Path inputs(String label,Map<?,?> c)throws IOException {
        Path root=temporary.resolve(label);Files.createDirectory(root);Files.createDirectory(root.resolve("inputs"));Files.write(root.resolve("inputs/sequences.fa"),decoded(c.get("fasta_base64")));Files.write(root.resolve("inputs/group-0.cb"),decoded(c.get("matrices_base64")));return root;
    }
    private void original(Path root,Map<?,?> c,Map<?,?> fixture)throws Exception {
        var build=object(fixture.get("build_record"));writeJson(root.resolve("runtime-binding.json"),Map.of("schema_version",1,"profile",ClusterBusterRuntime.PROFILE,"executable","Z:/absent/original/cbust.exe","binary",build.get("binary"),"system",fixture.get("system"),"source_lock",build.get("source_lock"),"build",build,"binding_scope","Relocated offline fixture; source is not run by these parser tests"));
        var req=ClusterBusterData.request(request(root,c.get("options")));Path group=root.resolve("source/group-0");Files.createDirectories(group.resolve("worker"));Files.write(group.resolve("worker/stdout.log"),decoded(c.get("original_stdout_base64")));Files.write(group.resolve("worker/stderr.log"),decoded(c.get("original_stderr_base64")));writeJson(group.resolve("PROCESS.json"),Map.of("process_exit_code",0));
        writeJson(root.resolve("SOURCE-EXECUTION.json"),Map.of("status","COMPLETE_ORIGINAL_CLUSTERBUSTER_BATCH","profile",ClusterBusterRuntime.PROFILE,"source_system",fixture.get("system"),"source_commit",ClusterBusterRuntime.COMMIT,"binary",build.get("binary"),"group_count",1,"sequence_count",c.get("complete_sequences"),"options",c.get("options"),"original_source_patched",false,"author_recipe_reproduced",false));
        ClusterBusterAudit.preflight(root,req,text(fixture.get("system")));ClusterBusterAudit.audit(root,req,true);ClusterBusterAudit.audit(root,req,false);
    }
    @Test void everyOriginalCaseAndOutputFormatReplaysWithoutSourceExecution()throws Exception {
        var f=reference();assertFalse((Boolean)f.get("java_used_to_generate_references"));assertEquals(12,list(f.get("cases")).size());
        for(Object raw:list(f.get("cases"))){var c=object(raw);Path root=inputs(text(c.get("case")),c);original(root,c,f);}
    }
    @Test void completeSequenceTraceMatchesActualOriginalReaderIncludingCommentsMaskingAndDuplicateNames()throws Exception {
        for(Object raw:list(reference().get("cases"))){var c=object(raw);Path root=inputs(text(c.get("case")),c);var r=ClusterBusterData.request(request(root,c.get("options")));
            var seqs=ClusterBusterInputs.sequences(root.resolve("inputs/sequences.fa"),r.bounds(),true,Boolean.TRUE.equals(r.options().get("mask_lowercase")));
            assertEquals(integer(c.get("complete_sequences"),0,10000),seqs.size());String expected=seqs.stream().map(s->"Scanning "+s.sourceName()+" ("+s.bases()+" bp)...\r\n").reduce("",String::concat)+"\r\n";
            assertArrayEquals(expected.getBytes(StandardCharsets.US_ASCII),decoded(c.get("original_stderr_base64")));
            var matrices=ClusterBusterInputs.matrices(root.resolve("inputs/group-0.cb"),r.bounds(),true,0.375);assertEquals(integer(c.get("complete_motifs"),0,100000),matrices.motifs().size());
        }
    }
    @Test void literalHeadersAndOriginalFirstWordIdentifiersAreKeptSeparately()throws Exception {
        var c=object(list(reference().get("cases")).get(0));Path root=inputs("names",c);var r=ClusterBusterData.request(request(root,c.get("options")));var seqs=ClusterBusterInputs.sequences(root.resolve("inputs/sequences.fa"),r.bounds(),true,false);
        assertNotEquals(seqs.get(0).originalHeader(),seqs.get(1).originalHeader());assertEquals(seqs.get(0).sourceName(),seqs.get(1).sourceName());assertNotEquals(seqs.get(0).index(),seqs.get(1).index());
    }
    @Test void duplicateMotifNamesWeightsGapAndEverySourceMatrixRemain()throws Exception {
        var c=object(list(reference().get("cases")).get(8));Path root=inputs("weighted",c);var r=ClusterBusterData.request(request(root,c.get("options")));var rows=ClusterBusterInputs.matrices(root.resolve("inputs/group-0.cb"),r.bounds(),true,0.375).motifs();
        assertEquals(3,rows.size());assertEquals("repeat",rows.get(0).sourceName());assertEquals("repeat",rows.get(1).sourceName());assertEquals(2.5f,rows.get(0).weight());assertEquals(0f,rows.get(1).weight());assertEquals(2.25f,rows.get(2).gap());
    }
    @Test void noHitSequencesAreRetainedWithoutInsertingZeroScores()throws Exception {
        var f=reference();var c=object(list(f.get("cases")).get(11));Path root=inputs("none",c);original(root,c,f);var result=object(json(root.resolve("native/group-0.json"),1_000_000));
        assertEquals(0,list(result.get("source_rows_or_lines")).size());assertEquals(2,list(result.get("sequence_indices_without_printed_clusters")).size());assertEquals(Boolean.FALSE,result.get("unreported_sequence_scores_inserted"));
    }
    @Test void rankingAndBedKeepTheirDifferentOriginalOrdinalConventions()throws Exception {
        var f=reference();for(int format:List.of(4,5)){var c=object(list(f.get("cases")).get(format));Path root=inputs("f"+format,c);original(root,c,f);var data=object(json(root.resolve("native/group-0.json"),1_000_000));var row=object(list(data.get("source_rows_or_lines")).get(0));var raw=list(row.get("original_fields"));
            assertEquals(0,integer(row.get("sequence_index"),0,1000));assertEquals(format==4?"0":"1",raw.get(format==4?2:9));}
    }
    @Test void everyOriginalFieldAndPrintedScoreStringRemainsInBedRows()throws Exception {
        var f=reference();var c=object(list(f.get("cases")).get(5));Path root=inputs("bed",c);original(root,c,f);var data=object(json(root.resolve("native/group-0.json"),1_000_000));
        int count=0;for(Object raw:list(data.get("source_rows_or_lines"))){var row=object(raw);assertEquals(16,list(row.get("original_fields")).size());count++;}assertEquals(6,count);assertEquals(3,integer(data.get("original_printed_score_significant_digits"),1,10));
    }
    @Test void changedDerivedTablesFailSemanticReplayEvenWithoutRerunningSource()throws Exception {
        var f=reference();var c=object(list(f.get("cases")).get(5));Path root=inputs("tamper",c);original(root,c,f);Files.writeString(root.resolve("native/group-0.json"),"{}\n");var r=ClusterBusterData.request(request(root,c.get("options")));
        assertThrows(IOException.class,()->ClusterBusterAudit.audit(root,r,false));
    }
    @Test void missingOriginalSequenceTraceCannotAdmitACompletePopulation()throws Exception {
        var f=reference();var c=object(list(f.get("cases")).get(5));Path root=inputs("trace",c);original(root,c,f);Files.writeString(root.resolve("source/group-0/worker/stderr.log"),"Scanning none (100 bp)...\r\n\r\n");var r=ClusterBusterData.request(request(root,c.get("options")));
        assertThrows(IOException.class,()->ClusterBusterAudit.audit(root,r,false));
    }
    @Test void originalEmptySequenceFailureAndIncompleteMatrixPrefixAreBothRefusedBeforeScanning()throws Exception {
        var f=reference();for(Object raw:list(f.get("invalid_original_controls"))){var c=object(raw);Path root=inputs(text(c.get("case")),c);var r=ClusterBusterData.request(request(root,c.get("options")));
            assertThrows(IOException.class,()->ClusterBusterAudit.preflight(root,r,"Windows"));}
        assertNotEquals(0,integer(object(list(f.get("invalid_original_controls")).get(0)).get("original_exit"),0,100));
    }
    @Test void completeSequenceBaseMotifAndWorkCapacitiesNeverAdmitPrefixes()throws Exception {
        var c=object(list(reference().get("cases")).get(0));for(String field:List.of("maximum_sequences","maximum_total_bases","maximum_sequence_bases","maximum_motifs","maximum_motif_width","maximum_scan_cells")){
            Path root=inputs(field,c);var req=request(root,c.get("options"));var caps=capacities();caps.put(field,1);req.put("capacities",caps);var r=ClusterBusterData.request(req);assertThrows(IOException.class,()->ClusterBusterAudit.preflight(root,r,"Windows"));}
    }
    @Test void unsupportedOperationsNonfiniteOptionsAndUnknownRequestFieldsAreRefused()throws Exception {
        var r=request(temporary,options());r.put("operation","GENERIC_PWM_SUM");assertThrows(ClusterBusterData.Unavailable.class,()->ClusterBusterData.request(r));
        var other=request(temporary,options());other.put("extra",true);assertThrows(IOException.class,()->ClusterBusterData.request(other));
        var o=options();o.put("cluster_score",Double.NaN);assertThrows(IOException.class,()->ClusterBusterData.request(request(temporary,o)));
    }
    @Test void commandRetainsEveryOriginalOptionAndLeavesFileGapUnforced()throws Exception {
        var r=ClusterBusterData.request(request(temporary,options()));var args=ClusterBusterData.arguments(r,0,temporary.resolve("cbust"));assertFalse(args.contains("-g"));assertTrue(args.contains("-e"));assertEquals("../../../inputs/sequences.fa",args.get(args.size()-1));assertEquals("3",args.get(args.indexOf("-m")+1));
    }
    @Test void runtimeAbsenceIsProminentSkip3AndExistingOutputsArePreserved()throws Exception {
        Path req=temporary.resolve("request.json");writeJson(req,request(temporary,options()));var errors=new ByteArrayOutputStream();int code=ClusterBusterToolsCli.run(new String[]{"--request",req.toString(),"--out",temporary.resolve("skip").toString()},System.out,new PrintStream(errors,true,StandardCharsets.UTF_8));
        assertEquals(3,code);assertTrue(errors.toString(StandardCharsets.UTF_8).contains("SKIP3 ANALYSIS SKIPPED"));assertFalse(Files.exists(temporary.resolve("skip/COMPLETED.json")));
        Path keep=temporary.resolve("keep");Files.createDirectory(keep);Files.writeString(keep.resolve("unique.txt"),"keep exact bytes");assertEquals(2,ClusterBusterToolsCli.run(new String[]{"--export-preparation",keep.toString()},System.out,new PrintStream(new ByteArrayOutputStream())));assertEquals("keep exact bytes",Files.readString(keep.resolve("unique.txt")));
    }
    @Test void preparationExportContainsOnlyOwnedHelperAndSourceIdentities()throws Exception {
        Path out=temporary.resolve("prep");assertEquals(0,ClusterBusterToolsCli.run(new String[]{"--export-preparation",out.toString()},new PrintStream(new ByteArrayOutputStream()),System.err));assertTrue(Files.isRegularFile(out.resolve("prepare_runtime.py")));assertTrue(Files.isRegularFile(out.resolve("source-lock.json")));try(var files=Files.list(out)){assertTrue(files.noneMatch(p->p.toString().endsWith(".cpp")||p.toString().endsWith(".exe")));}
    }
    @Test void interruptedNativeInputWorkDoesNotReturnAPrefix()throws Exception {
        var c=object(list(reference().get("cases")).get(0));Path root=inputs("interrupt",c);var r=ClusterBusterData.request(request(root,c.get("options")));Thread.currentThread().interrupt();try{assertThrows(InterruptedIOException.class,()->ClusterBusterInputs.sequences(root.resolve("inputs/sequences.fa"),r.bounds(),true,false));}finally{Thread.interrupted();}
    }
}
