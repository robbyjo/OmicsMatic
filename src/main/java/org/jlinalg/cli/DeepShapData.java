/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.ml.GenomicDeepShap;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete, literal genomic Deep SHAP requests and portable binary interchange. */
final class DeepShapData {
    private DeepShapData() { }
    static final String OPERATION="GENOMIC_DEEP_SHAP_DINUC100";
    static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message){super(message);}
        Unavailable(String message,Throwable cause){super(message,cause);}
    }
    record Model(String label,Path architecture,Path weights) { }
    record Bounds(long inputBytes,int rows,int length,int models,int outputs,long referenceCells,long resultValues,
                  long modelValues,long memberBytes,long captureBytes,int files,int timeout) {
        Map<String,Object> process(){return Map.of("limits",Map.of("maximum_member_bytes",memberBytes,"maximum_output_bytes",captureBytes,"maximum_files",files,"timeout_seconds",timeout));}
    }
    record Request(Path runtime,Path fasta,List<Model> models,List<String> outputs,String averaging,long seed,Bounds bounds) { }
    static Request request(Path file)throws IOException {return request(object(json(file,4_194_304)));}
    /** Rebase captured inputs without interpreting original producer path syntax. */
    static Request saved(Path root)throws IOException {return request(replayRequest(root,root.resolve("runtime-binding.json")));}
    static Map<String,Object> replayRequest(Path root,Path binding)throws IOException {
        var original=object(json(root.resolve("request.json"),4_194_304));var rebased=new LinkedHashMap<String,Object>();
        for(var entry:original.entrySet())rebased.put(text(entry.getKey()),entry.getValue());
        text(original.get("runtime"));text(original.get("fasta"));rebased.put("runtime",binding.toString());rebased.put("fasta",root.resolve("inputs/sequences.fa").toString());
        var models=new ArrayList<Object>();int index=0;
        for(Object raw:list(original.get("models"))){var model=object(raw);keys(model,"label","architecture","weights");text(model.get("architecture"));text(model.get("weights"));models.add(Map.of("label",text(model.get("label")),"architecture",root.resolve("inputs/model-"+index+".json").toString(),"weights",root.resolve("inputs/model-"+index+".h5").toString()));index++;}
        rebased.put("models",models);return rebased;
    }
    static Request request(Map<?,?> value)throws IOException {
        keys(value,"schema_version","operation","runtime","fasta","models","output_names","averaging","seed","capacities");integer(value.get("schema_version"),1,1);
        if(!OPERATION.equals(value.get("operation")))throw new Unavailable("Unsupported attribution method; provide the exact genomic fork operation rather than substituting a tree/background method");
        var c=object(value.get("capacities"));keys(c,"maximum_input_bytes","maximum_rows","maximum_sequence_length","maximum_models","maximum_outputs","maximum_reference_cells","maximum_result_values","maximum_model_values","maximum_member_bytes","maximum_capture_bytes","maximum_files","timeout_seconds");
        var b=new Bounds(number(c,"maximum_input_bytes",1,1_000_000_000_000L),(int)number(c,"maximum_rows",1,10_000_000),(int)number(c,"maximum_sequence_length",1,100_000_000),
            (int)number(c,"maximum_models",1,10000),(int)number(c,"maximum_outputs",1,100000),number(c,"maximum_reference_cells",1,Long.MAX_VALUE),number(c,"maximum_result_values",1,Long.MAX_VALUE),
            number(c,"maximum_model_values",1,Long.MAX_VALUE),number(c,"maximum_member_bytes",1,1_000_000_000_000L),number(c,"maximum_capture_bytes",1,1_000_000_000_000L),
            (int)number(c,"maximum_files",8,1_000_000),(int)number(c,"timeout_seconds",1,604800));
        List<String> outputs=TreeShapData.strings(value.get("output_names"));if(outputs.isEmpty()||outputs.size()>b.outputs())throw new IOException("Complete named output population exceeds capacity or is empty");
        var models=new ArrayList<Model>();for(Object raw:list(value.get("models"))){var m=object(raw);keys(m,"label","architecture","weights");models.add(new Model(text(m.get("label")),path(m.get("architecture")),path(m.get("weights"))));}
        if(models.isEmpty()||models.size()>b.models())throw new IOException("Complete original model population exceeds capacity or is empty");
        String average=text(value.get("averaging"));if(!Set.of("P067_TEN_FOLDS","P138_SIX_RESULTS_PER_TISSUE","EXPLICIT_MODELS_EQUAL_MEAN").contains(average))throw new Unavailable("Unsupported model aggregation; supply an explicit equal-fold/replicate profile");
        if(average.equals("P067_TEN_FOLDS")&&models.size()!=10||average.equals("P138_SIX_RESULTS_PER_TISSUE")&&models.size()!=6)throw new IOException("The complete ten-fold or six-result population is required; no model prefix admitted");
        return new Request(path(value.get("runtime")),path(value.get("fasta")),List.copyOf(models),outputs,average,integer(value.get("seed"),0,0xffff_ffffL),b);
    }
    private static long number(Map<?,?> map,String key,long low,long high)throws IOException{return integer(map.get(key),low,high);}
    static Path path(Object raw)throws IOException {Path result=Path.of(text(raw));if(!result.isAbsolute()||!result.normalize().equals(result))throw new IOException("Explicit normalized absolute input paths required");return result;}
    static void copy(Path source,Path destination,long maximum)throws IOException {
        if(!Files.exists(source,LinkOption.NOFOLLOW_LINKS))throw new Unavailable("Required original input is missing: "+source);
        Pin before=pin(source,maximum,()->{});Files.copy(source,destination);if(!pin(source,maximum,()->{}).equals(before)||!pin(destination,maximum,()->{}).equals(before))throw new IOException("Original input changed during complete capture: "+source);
    }
    static GenomicDeepShap.Sequences capture(Request r,Path root)throws IOException {
        var originals=new LinkedHashMap<Path,Pin>();var sourcePaths=new LinkedHashSet<Path>();sourcePaths.add(r.fasta());for(var model:r.models()){sourcePaths.add(model.architecture());sourcePaths.add(model.weights());}
        for(Path file:sourcePaths){if(!Files.exists(file,LinkOption.NOFOLLOW_LINKS))throw new Unavailable("Required original input is missing: "+file);originals.put(file,pin(file,r.bounds().inputBytes(),()->{}));}
        Files.createDirectory(root.resolve("inputs"));copy(r.fasta(),root.resolve("inputs/sequences.fa"),r.bounds().inputBytes());
        long total=Files.size(root.resolve("inputs/sequences.fa"));
        for(int i=0;i<r.models().size();i++){
            var m=r.models().get(i);Path model=root.resolve("inputs/model-"+i+".json"),weights=root.resolve("inputs/model-"+i+".h5");
            copy(m.architecture(),model,Math.min(r.bounds().inputBytes(),4_194_304));copy(m.weights(),weights,Math.min(r.bounds().inputBytes(),r.bounds().memberBytes()));total=Math.addExact(total,Math.addExact(Files.size(model),Files.size(weights)));
            if(total>r.bounds().inputBytes())throw new IOException("Complete model/sequence input byte capacity exceeded; no model omitted");
        }
        for(var entry:originals.entrySet())if(!pin(entry.getKey(),r.bounds().inputBytes(),()->{}).equals(entry.getValue()))throw new IOException("Original model/sequence population changed during the complete cohort capture");
        var sequences=GenomicDeepShap.readFasta(root.resolve("inputs/sequences.fa"),r.bounds().inputBytes(),r.bounds().rows(),r.bounds().length());
        long entries=Math.multiplyExact(Math.multiplyExact((long)sequences.rows(),sequences.length()),4);
        if(Math.multiplyExact(entries,100)>r.bounds().referenceCells()||Math.multiplyExact(Math.multiplyExact(entries,r.models().size()),r.outputs().size())>r.bounds().resultValues())throw new IOException("Complete reference/output population exceeds capacity; no row/base/model/class subset admitted");
        sequences.writeTokens(root.resolve("inputs/tokens.u8"));sequences.writeReferences(root.resolve("inputs/references.u8"),100,r.seed(),r.bounds().referenceCells()/4);
        writeJson(root.resolve("inputs/identities.json"),Map.of("row_labels",sequences.labels(),"output_names",r.outputs(),"model_labels",r.models().stream().map(Model::label).toList(),"rows",sequences.rows(),"sequence_length",sequences.length(),"unknown_bases",sequences.unknownBases(),"duplicates_retained_by_position",true));
        return sequences;
    }
    static Map<String,Object> workerRequest(Request r,Path root,Path fork,GenomicDeepShap.Sequences sequences) {
        var models=new ArrayList<Object>();for(int i=0;i<r.models().size();i++)models.add(Map.of("label",r.models().get(i).label(),"architecture",root.resolve("inputs/model-"+i+".json").toString(),"weights",root.resolve("inputs/model-"+i+".h5").toString()));
        var result=new LinkedHashMap<String,Object>();result.put("fork_root",fork.toString());result.put("rows",sequences.rows());result.put("sequence_length",sequences.length());result.put("output_names",r.outputs());result.put("reference_count",100);result.put("seed",r.seed());
        result.put("tokens",root.resolve("inputs/tokens.u8").toString());result.put("references",root.resolve("inputs/references.u8").toString());result.put("source_out",root.resolve("source").toString());result.put("models",models);result.put("maximum_model_values",r.bounds().modelValues());return result;
    }
    static double[] readDoubles(Path file,int size)throws IOException {
        if(size<0||Files.size(file)!=Math.multiplyExact((long)size,8))throw new IOException("Complete original FP64 file population differs: "+file);
        double[] result=new double[size];try(var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))){for(int i=0;i<size;i++){if(Thread.currentThread().isInterrupted())throw new InterruptedIOException("Genomic score input interrupted");result[i]=Double.longBitsToDouble(Long.reverseBytes(in.readLong()));if(!Double.isFinite(result[i]))throw new IOException("Original genomic score is nonfinite; no replacement");}if(in.read()!=-1)throw new IOException("Original score file grew during complete read");}return result;
    }
    static void doubles(Path file,double[] values)throws IOException {
        try(var out=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(file,StandardOpenOption.CREATE_NEW)))){for(double value:values){if(!Double.isFinite(value))throw new IOException("Nonfinite genomic result; no repair");out.writeLong(Long.reverseBytes(Double.doubleToRawLongBits(value)));}}
    }
}
