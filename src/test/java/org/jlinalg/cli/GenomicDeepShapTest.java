/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.omics.ml.GenomicDeepShap;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class GenomicDeepShapTest {
    @TempDir Path temporary;
    private static Map<?,?> reference()throws Exception {
        try(var in=GenomicDeepShapTest.class.getResourceAsStream("/org/jlinalg/omics/deepshap/GENOMIC-REFERENCE.json")) {
            assertNotNull(in);byte[] raw=in.readAllBytes();assertEquals("a26d4dcf9392cd1566fff6ad2fae9b079fe6c223caedd908d70b27934e11e0b6",sha(raw));return object(SimpleJson.parse(new String(raw,StandardCharsets.UTF_8)));
        }
    }
    private static byte[] tokens(String sequence){byte[] result=new byte[sequence.length()];for(int i=0;i<result.length;i++)result[i]=(byte)"ACGTN".indexOf(sequence.charAt(i));return result;}
    private static double[][] matrix(Object raw)throws Exception {var rows=list(raw);double[][] result=new double[rows.size()][];for(int i=0;i<result.length;i++)result[i]=TreeShapData.numbers(rows.get(i),false);return result;}
    private static Map<String,Integer> dinucs(byte[] row){var result=new TreeMap<String,Integer>();for(int i=1;i<row.length;i++)result.merge(row[i-1]+","+row[i],1,Integer::sum);return result;}
    private static void close(double[][] expected,double[][] actual){assertEquals(expected.length,actual.length);for(int i=0;i<expected.length;i++)assertArrayEquals(expected[i],actual[i],1e-12);}

    @Test void every_one_of_1200_original_references_matches_including_complete1001_base_sequences()throws Exception {
        var source=reference();assertEquals("COMPLETE_ORIGINAL_NUMPY_GENOMIC_CONTROLS",source.get("status"));int cases=0,rows=0;
        for(Object raw:list(source.get("reference_cases"))) {
            var record=object(raw);byte[] original=tokens(text(record.get("sequence"))),unchanged=original.clone();
            byte[][] actual=GenomicDeepShap.shuffle(original,100,integer(record.get("seed"),0,0xffff_ffffL),1_000_000);
            var expected=list(record.get("references"));assertEquals(100,actual.length);assertEquals(100,expected.size());
            for(int i=0;i<100;i++){assertArrayEquals(tokens(text(expected.get(i))),actual[i],record.get("name")+" reference "+i);rows++;}assertArrayEquals(unchanged,original);cases++;
        }
        assertEquals(12,cases);assertEquals(1200,rows);
    }
    @Test void independent_dinucleotide_endpoints_and_complete_lengths_are_preserved()throws Exception {
        for(Object raw:list(reference().get("reference_cases"))) {
            var row=object(raw);byte[] original=tokens(text(row.get("sequence")));var expected=dinucs(original);
            for(byte[] shuffled:GenomicDeepShap.shuffle(original,100,integer(row.get("seed"),0,0xffff_ffffL),1_000_000)){assertEquals(original.length,shuffled.length);assertEquals(original[0],shuffled[0]);assertEquals(original[original.length-1],shuffled[shuffled.length-1]);assertEquals(expected,dinucs(shuffled));}
        }
    }
    @Test void complete_original_hypothetical_callback_matches_without_changing_multipliers_or_references()throws Exception {
        var fixture=object(reference().get("hypothetical_case"));var raw=list(fixture.get("multipliers"));double[][][] multipliers=new double[raw.size()][][];for(int i=0;i<multipliers.length;i++)multipliers[i]=matrix(raw.get(i));
        var refs=list(fixture.get("references"));byte[][] references=new byte[refs.size()][];for(int r=0;r<references.length;r++){var values=list(refs.get(r));references[r]=new byte[values.size()];for(int i=0;i<values.size();i++)references[r][i]=(byte)integer(values.get(i),0,4);}
        String before=NextflowJson.json(multipliers)+NextflowJson.json(references);close(matrix(fixture.get("expected_hypothetical")),GenomicDeepShap.hypothetical(multipliers,references,1_000_000));assertEquals(before,NextflowJson.json(multipliers)+NextflowJson.json(references));
    }
    @Test void observed_projection_matches_every_original_ieee_bit_including_absent_base_signed_zero()throws Exception {
        var fixture=object(reference().get("hypothetical_case"));double[][] actual=GenomicDeepShap.project(matrix(fixture.get("expected_hypothetical")),tokens(text(fixture.get("sequence"))));var expected=list(fixture.get("expected_contributions_hex"));
        for(int i=0;i<actual.length;i++){var row=list(expected.get(i));for(int base=0;base<4;base++)assertEquals(Double.doubleToRawLongBits(Double.valueOf(text(row.get(base)))),Double.doubleToRawLongBits(actual[i][base]));}
    }
    @Test void all_six_and_ten_fold_results_have_original_equal_means()throws Exception {
        var fixture=object(reference().get("hypothetical_case"));byte[] sequence=tokens(text(fixture.get("sequence")));
        for(Object raw:list(fixture.get("model_means"))){var record=object(raw);var hypotheses=new ArrayList<double[][]>();var observed=new ArrayList<double[][]>();for(Object value:list(record.get("hypotheses"))){double[][] model=matrix(value);hypotheses.add(model);observed.add(GenomicDeepShap.project(model,sequence));}assertEquals(integer(record.get("models"),1,10),hypotheses.size());close(matrix(record.get("expected_hypothetical")),GenomicDeepShap.mean(hypotheses,1_000_000));close(matrix(record.get("expected_contributions")),GenomicDeepShap.mean(observed,1_000_000));}
    }
    @Test void literal_full_duplicate_headers_lowercase_and_N_zero_tokens_are_retained()throws Exception {
        Path fasta=temporary.resolve("input.fa");Files.writeString(fasta,">same header\nacgtn\n>same header\nNNACG\n");var data=GenomicDeepShap.readFasta(fasta,1024,2,5);
        assertEquals(List.of("same header","same header"),data.labels());assertArrayEquals(new byte[]{0,1,2,3,4},data.row(0));assertEquals(3,data.unknownBases());byte[] changed=data.row(0);changed[0]=4;assertEquals(0,data.row(0)[0]);assertThrows(UnsupportedOperationException.class,()->data.labels().set(0,"renamed"));
    }
    @Test void native_token_and_all_reference_files_contain_every_row()throws Exception {
        Path fasta=temporary.resolve("input.fa");Files.writeString(fasta,">x\nACGTACGT\n>x\nACGTACGT\n");var data=GenomicDeepShap.readFasta(fasta,1024,2,8);Path t=temporary.resolve("tokens"),r=temporary.resolve("refs");data.writeTokens(t);data.writeReferences(r,100,1234,1600);assertEquals(16,Files.size(t));assertEquals(1600,Files.size(r));byte[] bytes=Files.readAllBytes(r);assertArrayEquals(Arrays.copyOfRange(bytes,0,800),Arrays.copyOfRange(bytes,800,1600));
    }
    @Test void byte_row_length_and_reference_capacities_refuse_whole_input_not_a_prefix()throws Exception {
        Path fasta=temporary.resolve("input.fa");Files.writeString(fasta,">a\nACGT\n>b\nACGT\n");assertThrows(IOException.class,()->GenomicDeepShap.readFasta(fasta,4,10,10));assertThrows(IOException.class,()->GenomicDeepShap.readFasta(fasta,100,1,10));assertThrows(IOException.class,()->GenomicDeepShap.readFasta(fasta,100,10,3));assertThrows(IOException.class,()->GenomicDeepShap.shuffle(tokens("ACGT"),100,1234,399));
    }
    @Test void invalid_late_bases_empty_records_mixed_lengths_and_bad_utf8_do_not_admit()throws Exception {
        for(String content:List.of("", "ACGT\n", ">x\n>x\nA\n", ">a\nACGT\n>b\nACG\n", ">a\nACGT\n>b\nACG-\n", ">a\nAC GT\n")){Path f=temporary.resolve(UUID.randomUUID()+".fa");Files.writeString(f,content);assertThrows(IOException.class,()->GenomicDeepShap.readFasta(f,1024,10,10));}
        Path invalid=temporary.resolve("invalid.fa");Files.write(invalid,new byte[]{'>','x','\n',(byte)0xff});assertThrows(IOException.class,()->GenomicDeepShap.readFasta(invalid,1024,10,10));
    }
    @Test void nonfinite_scores_including_absent_bases_fail_without_repair() {
        assertThrows(IOException.class,()->GenomicDeepShap.project(new double[][]{{1,Double.NaN,3,4}},new byte[]{0}));assertThrows(IOException.class,()->GenomicDeepShap.hypothetical(new double[][][]{{{1,2,Double.POSITIVE_INFINITY,4}}},new byte[][]{{0}},100));assertThrows(IOException.class,()->GenomicDeepShap.mean(List.of(new double[][]{{1,2,3,Double.NaN}},new double[][]{{1,2,3,4}}),100));
    }
    @Test void incomplete_axes_invalid_tokens_and_seeds_are_rejected() {
        assertThrows(IOException.class,()->GenomicDeepShap.shuffle(new byte[]{5},100,1234,10000));assertThrows(IOException.class,()->GenomicDeepShap.shuffle(tokens("A"),100,-1,10000));assertThrows(IOException.class,()->GenomicDeepShap.shuffle(tokens("A"),100,0x1_0000_0000L,10000));
        assertThrows(IOException.class,()->GenomicDeepShap.project(new double[][]{{1,2,3}},new byte[]{0}));assertThrows(IOException.class,()->GenomicDeepShap.mean(List.of(new double[][]{{1,2,3,4}},new double[][]{{1,2,3,4},{1,2,3,4}}),100));
    }
    @Test void interruption_excludes_a_complete_reference_result() {
        Thread.currentThread().interrupt();try{assertThrows(InterruptedIOException.class,()->GenomicDeepShap.shuffle(tokens("ACGT"),100,1234,10000));}finally{Thread.interrupted();}
    }
    @Test void missing_original_interpreter_and_existing_output_are_prominent_refusals()throws Exception {
        var errors=new ByteArrayOutputStream();Path out=temporary.resolve("missing");int code=DeepShapToolsCli.run(new String[]{"--bind-runtime",temporary.resolve("missing-python").toString(),"--fork-source",temporary.resolve("missing-fork").toString(),"--out",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(errors));assertEquals(3,code);assertTrue(errors.toString(StandardCharsets.UTF_8).contains("SKIP3"));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("skip dependent assessment"));assertFalse(Files.exists(out.resolve("COMPLETED.json")));
        Files.writeString(out.resolve("unique.txt"),"keep");assertEquals(2,DeepShapToolsCli.run(new String[]{"--export-preparation",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(errors)));assertEquals("keep",Files.readString(out.resolve("unique.txt")));
    }
    @Test void preparation_exports_licensed_sources_without_installing_or_running_a_model()throws Exception {
        Path out=temporary.resolve("preparation");assertEquals(0,DeepShapToolsCli.run(new String[]{"--export-preparation",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream())));assertTrue(Files.readString(out.resolve("LICENSE-shap.txt")).contains("Scott Lundberg"));assertTrue(Files.readString(out.resolve("LICENSE-deeplift.txt")).contains("Kundaje Lab"));var marker=object(json(out.resolve("PREPARATION-EXPORTED.json"),1048576));assertEquals(Boolean.FALSE,marker.get("installation_performed"));assertEquals(Boolean.FALSE,marker.get("analysis_executed"));assertFalse(Files.exists(out.resolve("COMPLETED.json")));
    }
    private Map<String,Object> request(int models,String averaging) {
        var entries=new ArrayList<Object>();for(int i=0;i<models;i++)entries.add(Map.of("label","fold "+i,"architecture",temporary.resolve("model-"+i+".json").toString(),"weights",temporary.resolve("model-"+i+".h5").toString()));
        var caps=new LinkedHashMap<String,Object>();for(String key:List.of("maximum_input_bytes","maximum_reference_cells","maximum_result_values","maximum_model_values","maximum_member_bytes","maximum_capture_bytes"))caps.put(key,1000000L);
        caps.put("maximum_rows",100);caps.put("maximum_sequence_length",1001);caps.put("maximum_models",10);caps.put("maximum_outputs",2);caps.put("maximum_files",1000);caps.put("timeout_seconds",60);
        return new LinkedHashMap<>(Map.of("schema_version",1,"operation",DeepShapData.OPERATION,"runtime",temporary.resolve("binding.json").toString(),"fasta",temporary.resolve("sequences.fa").toString(),"models",entries,"output_names",List.of("class","class"),"averaging",averaging,"seed",1234,"capacities",caps));
    }
    @Test void reported_fold_profiles_require_every_ten_or_six_declared_models()throws Exception {
        assertEquals(10,DeepShapData.request(request(10,"P067_TEN_FOLDS")).models().size());assertEquals(6,DeepShapData.request(request(6,"P138_SIX_RESULTS_PER_TISSUE")).models().size());
        assertThrows(IOException.class,()->DeepShapData.request(request(9,"P067_TEN_FOLDS")));assertThrows(IOException.class,()->DeepShapData.request(request(5,"P138_SIX_RESULTS_PER_TISSUE")));
    }
    @Test void method_substitution_and_unbounded_or_unreported_request_fields_are_refused()throws Exception {
        var raw=request(1,"EXPLICIT_MODELS_EQUAL_MEAN");assertEquals(List.of("class","class"),DeepShapData.request(raw).outputs());raw.put("operation","TREE_PATH_DEPENDENT");assertThrows(DeepShapData.Unavailable.class,()->DeepShapData.request(raw));
        var unknown=request(1,"EXPLICIT_MODELS_EQUAL_MEAN");unknown.put("automatic_background",true);assertThrows(IOException.class,()->DeepShapData.request(unknown));
        var invalid=request(1,"EXPLICIT_MODELS_EQUAL_MEAN");invalid.put("seed",-1);assertThrows(IOException.class,()->DeepShapData.request(invalid));
    }
    @Test void saved_requests_rebase_captured_files_without_opening_original_foreign_paths()throws Exception {
        var raw=request(1,"EXPLICIT_MODELS_EQUAL_MEAN");raw.put("runtime","/foreign/provenance/runtime.json");raw.put("fasta","Z:/foreign/provenance/sequences.fa");raw.put("models",List.of(Map.of("label","original label","architecture","/foreign/model.json","weights","Z:/foreign/model.h5")));
        writeJson(temporary.resolve("request.json"),raw);var saved=DeepShapData.saved(temporary);assertEquals(temporary.resolve("inputs/sequences.fa"),saved.fasta());assertEquals(temporary.resolve("inputs/model-0.h5"),saved.models().get(0).weights());assertEquals("original label",saved.models().get(0).label());assertFalse(Files.exists(saved.fasta()));
    }
}
