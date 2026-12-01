/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.ml.GenomicDeepShap;
import static org.jlinalg.cli.NextflowFiles.*;

/** Recompute complete native preparation/projection/means from captured original neural outputs. */
final class DeepShapNativeAudit {
    private DeepShapNativeAudit() { }
    static void nativeInputs(Path root,DeepShapData.Request r,GenomicDeepShap.Sequences sequences)throws IOException {
        try(var tokens=new BufferedInputStream(Files.newInputStream(root.resolve("inputs/tokens.u8")));var refs=new BufferedInputStream(Files.newInputStream(root.resolve("inputs/references.u8")))) {
            for(int row=0;row<sequences.rows();row++) {
                byte[] original=sequences.row(row);if(!Arrays.equals(original,tokens.readNBytes(original.length)))throw new IOException("Complete captured original sequence tokens differ");
                for(byte[] expected:GenomicDeepShap.shuffle(original,100,r.seed(),r.bounds().referenceCells()/4))if(!Arrays.equals(expected,refs.readNBytes(expected.length)))throw new IOException("Complete native reference replay differs");
            }
            if(tokens.read()!=-1||refs.read()!=-1)throw new IOException("Unaccounted original sequence/reference suffix");
        }
        DeepShapRuntime.same(Map.of("row_labels",sequences.labels(),"output_names",r.outputs(),"model_labels",r.models().stream().map(DeepShapData.Model::label).toList(),"rows",sequences.rows(),"sequence_length",sequences.length(),"unknown_bases",sequences.unknownBases(),"duplicates_retained_by_position",true),json(root.resolve("inputs/identities.json"),16_777_216),"Literal input/output/model identity population changed");
    }
    static Map<String,Object> audit(Path root,DeepShapData.Request r,boolean write)throws IOException {
        if(Files.exists(root.resolve("source/SOURCE-FAILURE.json")))throw new IOException("Original source failure admits no result prefix");
        var sequences=GenomicDeepShap.readFasta(root.resolve("inputs/sequences.fa"),r.bounds().inputBytes(),r.bounds().rows(),r.bounds().length());nativeInputs(root,r,sequences);
        int n=sequences.rows(),length=sequences.length(),outputs=r.outputs().size(),models=r.models().size();
        long complete=Math.multiplyExact(Math.multiplyExact(Math.multiplyExact((long)n,length),4),outputs);
        if(Math.multiplyExact(complete,models)>r.bounds().resultValues()||Math.multiplyExact(Math.multiplyExact((long)n,length),400)>r.bounds().referenceCells())throw new IOException("Complete captured source/result population exceeds declared capacity");
        int size=Math.toIntExact(complete),predSize=Math.multiplyExact(n,outputs);double[] hypoMean=new double[size],contributionMean=new double[size],predictionMean=new double[predSize],baselineMean=new double[predSize];double maximumResidual=0;
        var source=object(json(root.resolve("source/SOURCE-COMPLETED.json"),16_777_216));
        if(!"COMPLETE_ORIGINAL_GENOMIC_DEEP_SHAP".equals(source.get("status"))||!Boolean.FALSE.equals(source.get("source_patched"))||!Boolean.FALSE.equals(source.get("model_trained"))||!Boolean.FALSE.equals(source.get("source_outputs_modified"))||!Boolean.FALSE.equals(source.get("author_recipe_reproduced"))||!Boolean.TRUE.equals(source.get("native_references_compared_to_original")))throw new IOException("Original source completion scope differs");
        if(integer(source.get("rows"),1,Integer.MAX_VALUE)!=n||integer(source.get("sequence_length"),1,Integer.MAX_VALUE)!=length||integer(source.get("reference_count"),100,100)!=100||integer(source.get("seed"),0,0xffff_ffffL)!=r.seed())throw new IOException("Original source population or reference recipe changed");
        DeepShapRuntime.same(r.outputs(),source.get("output_names"),"Complete original class/output identity differs");
        var binding=object(json(root.resolve("runtime-binding.json"),33_554_432));DeepShapRuntime.same(binding.get("probe"),source.get("runtime"),"Original source runtime differs from captured binding");
        var all=list(source.get("all_models"));if(all.size()!=models)throw new IOException("Complete fold/replicate population differs");
        var perModel=new ArrayList<Object>();
        for(int model=0;model<models;model++) {
            var record=object(all.get(model));if(integer(record.get("index"),0,models-1)!=model||!r.models().get(model).label().equals(record.get("label"))||integer(record.get("reference_callbacks"),1,Long.MAX_VALUE)!=Math.multiplyExact((long)n,outputs)||!Boolean.TRUE.equals(record.get("inference_phase")))throw new IOException("Original model/class/reference callback population differs");
            var files=object(record.get("files"));keys(files,"hypothetical","predictions","background-mean");
            double[] values=sourceValues(root,files,"hypothetical","model-"+model+"-hypothetical.f64le",List.of(outputs,n,length,4),size,r.bounds().memberBytes());
            double[] predictions=sourceValues(root,files,"predictions","model-"+model+"-predictions.f64le",List.of(n,outputs),predSize,r.bounds().memberBytes());
            double[] baseline=sourceValues(root,files,"background-mean","model-"+model+"-background-mean.f64le",List.of(n,outputs),predSize,r.bounds().memberBytes());
            double largest=0;
            for(int output=0;output<outputs;output++)for(int row=0;row<n;row++) {
                byte[] sequence=sequences.row(row);double observedSum=0;
                for(int position=0;position<length;position++)for(int base=0;base<4;base++){
                    int index=(((output*n)+row)*length+position)*4+base;double hypothetical=values[index],observed=hypothetical*(sequence[position]==base?1.0:0.0);
                    hypoMean[index]+=hypothetical;contributionMean[index]+=observed;observedSum+=observed;
                }
                double residual=predictions[row*outputs+output]-baseline[row*outputs+output]-observedSum;if(!Double.isFinite(residual))throw new IOException("Original Deep SHAP diagnostic overflow; no completed result");largest=Math.max(largest,Math.abs(residual));
            }
            for(int i=0;i<predSize;i++){predictionMean[i]+=predictions[i];baselineMean[i]+=baseline[i];}
            maximumResidual=Math.max(maximumResidual,largest);perModel.add(Map.of("model_index",model,"label",r.models().get(model).label(),"maximum_absolute_additivity_residual",largest));
        }
        for(double[] values:List.of(hypoMean,contributionMean,predictionMean,baselineMean))for(int i=0;i<values.length;i++){values[i]/=models;if(!Double.isFinite(values[i]))throw new IOException("Complete fold/replicate mean overflow; no repair");}
        if(write)Files.createDirectory(root.resolve("native"));
        result(root.resolve("native/hypothetical-mean.f64le"),hypoMean,write);result(root.resolve("native/contributions-mean.f64le"),contributionMean,write);result(root.resolve("native/predictions-mean.f64le"),predictionMean,write);result(root.resolve("native/background-mean.f64le"),baselineMean,write);
        var summary=new LinkedHashMap<String,Object>();summary.put("status","PASS_COMPLETE_NATIVE_GENOMIC_PROJECTION_AND_EQUAL_MODEL_MEAN");summary.put("rows",n);summary.put("sequence_length",length);summary.put("output_names",r.outputs());summary.put("model_labels",r.models().stream().map(DeepShapData.Model::label).toList());summary.put("averaging",r.averaging());summary.put("original_model_results",models);summary.put("reference_count_per_sequence",100);summary.put("seed_reset_per_sequence",r.seed());summary.put("unknown_bases_zero_encoded",sequences.unknownBases());
        summary.put("source_hypothetical_values",Math.multiplyExact(complete,models));summary.put("native_hypothetical_and_contribution_values",Math.multiplyExact(complete,2));summary.put("maximum_absolute_original_additivity_residual",maximumResidual);summary.put("per_model_diagnostics",perModel);
        summary.put("diagnostic_scope","Original callable DeepExplainer has no global expected_value and this fork applies no additivity gate. Retain every per-sequence reference baseline and residual; inspect them before downstream use. Mean predictions/baselines are explicit FP64 diagnostics, without probability/logit transformation.");
        summary.put("source_reexecuted_by_saved_native_verify",false);summary.put("whole_shap_package_admitted",false);summary.put("author_recipe_reproduced",false);
        if(write)writeJson(root.resolve("native/SUMMARY.json"),summary);else DeepShapRuntime.same(summary,json(root.resolve("native/SUMMARY.json"),16_777_216),"Complete native genomic semantic summary differs");return summary;
    }
    private static double[] sourceValues(Path root,Map<?,?> files,String key,String name,List<Integer> shape,int size,long maximum)throws IOException {
        var record=object(files.get(key));keys(record,"name","shape","pin");if(!name.equals(record.get("name")))throw new IOException("Unexpected original source output path");DeepShapRuntime.same(shape,record.get("shape"),"Complete source output shape differs");
        Path file=root.resolve("source/"+name);if(!pin(file,maximum,()->{}).equals(fingerprint(record.get("pin"),maximum)))throw new IOException("Original source output changed: "+name);return DeepShapData.readDoubles(file,size);
    }
    private static void result(Path file,double[] expected,boolean write)throws IOException {
        if(write){DeepShapData.doubles(file,expected);return;}double[] actual=DeepShapData.readDoubles(file,expected.length);for(int i=0;i<actual.length;i++)if(Double.doubleToRawLongBits(actual[i])!=Double.doubleToRawLongBits(expected[i]))throw new IOException("Complete native genomic semantic value differs, including IEEE signed zero: "+file+" index "+i);
    }
}
