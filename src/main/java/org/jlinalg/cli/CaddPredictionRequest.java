/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.CaddConsequenceHierarchy;
import static org.jlinalg.cli.NextflowFiles.*;

/** Closed whole-input prediction request; no hidden input/reference/model subsampling or assembly inference. */
final class CaddPredictionRequest {
    private CaddPredictionRequest() { }
    record Artifact(String file,Pin pin) { }
    record Request(String assembly,boolean annotations,String input,Artifact runtime,Artifact reference,
                   long fileBytes,long rows,long featureValues,long decodedCharacters,long outputBytes,
                   long workspaceBytes,long inputLines,long inputAlleles,int lineCharacters,long groupRows,
                   long groupCharacters,long sortMemoryBytes,int sortParts,NextflowProcess.Limits process) {
        CaddPredictionInput.Limits inputLimits(){return new CaddPredictionInput.Limits(fileBytes,decodedCharacters,outputBytes,workspaceBytes,inputLines,inputAlleles,lineCharacters,sortMemoryBytes,sortParts);}
        CaddConsequenceHierarchy.Limits hierarchy(){return new CaddConsequenceHierarchy.Limits(decodedCharacters,groupCharacters,lineCharacters,Math.toIntExact(groupRows));}
        CaddPredictAllJoin.Limits join(){return new CaddPredictAllJoin.Limits(Math.multiplyExact(fileBytes,2),outputBytes,workspaceBytes,rows,lineCharacters,sortMemoryBytes,sortParts);}
        CaddPredictionAudit.Limits audit(){return new CaddPredictionAudit.Limits(fileBytes,rows,featureValues,decodedCharacters,outputBytes,hierarchy(),join());}
    }
    static Request read(Path file)throws IOException{return parse(object(NextflowParameters.parse(utf8(bytes(file,4194304)),4194304,100000)));}
    static Request parse(Map<?,?> p)throws IOException {
        keys(p,"schema_version","version","mode","assembly","include_annotations","input_vcf","runtime_setup","reference_setup","maximum_file_bytes","maximum_source_rows","maximum_feature_values","maximum_decoded_characters","maximum_output_bytes","maximum_workspace_bytes","maximum_input_lines","maximum_input_alleles","maximum_line_characters","maximum_hierarchy_group_rows","maximum_hierarchy_group_characters","sort_memory_bytes","sort_maximum_parts","process_limits");
        integer(p.get("schema_version"),1,1);
        if(!"1.6".equals(p.get("version")))throw new NextflowProcess.Unavailable("Exact CADD prediction version is not represented; use the qualified original1.6 source/model setup or skip the dependent analysis. No alternative model is substituted.");
        if(!"PREDICT_ALL".equals(p.get("mode")))throw new IOException("Select explicit PREDICT_ALL: every source-eligible allele uses full annotation and the original complete model; precomputed-score shortcuts are not inferred");
        String assembly=text(p.get("assembly"));CaddPredictionProfiles.assembly(assembly);
        if(!(p.get("include_annotations")instanceof Boolean annotations))throw new IOException("Select include_annotations=true or false explicitly");
        try {
            var result=new Request(assembly,annotations,path(p.get("input_vcf")),artifact(p.get("runtime_setup")),artifact(p.get("reference_setup")),
                integer(p.get("maximum_file_bytes"),1,1000000000000L),integer(p.get("maximum_source_rows"),1,1000000000L),integer(p.get("maximum_feature_values"),1,2000000000000L),
                integer(p.get("maximum_decoded_characters"),1,2000000000000L),integer(p.get("maximum_output_bytes"),1,2000000000000L),integer(p.get("maximum_workspace_bytes"),1,1000000000000L),
                integer(p.get("maximum_input_lines"),1,1000000000L),integer(p.get("maximum_input_alleles"),1,1000000000L),(int)integer(p.get("maximum_line_characters"),256,1000000),
                integer(p.get("maximum_hierarchy_group_rows"),1,1000000000L),integer(p.get("maximum_hierarchy_group_characters"),1,2000000000000L),integer(p.get("sort_memory_bytes"),1048576,1073741824),(int)integer(p.get("sort_maximum_parts"),2,100000),process(object(p.get("process_limits"))));
            result.inputLimits();result.audit();return result;
        }catch(IllegalArgumentException|ArithmeticException invalid){throw new IOException("Invalid complete CADD input/model/hierarchy/sort/process capacities; no subset or relaxed guard is selected",invalid);}
    }
    private static Artifact artifact(Object raw)throws IOException {
        var value=object(raw);keys(value,"file","bytes","sha256");return new Artifact(path(value.get("file")),fingerprint(value,67108864));
    }
    static String path(Object raw)throws IOException {
        String path=text(raw);
        if(path.length()<2||!path.startsWith("/")||path.endsWith("/")||path.indexOf('\\')>=0||path.chars().anyMatch(c->c<32||c==127))throw new IOException("Declare a complete absolute Linux path; portable verification preserves producer paths as metadata");
        for(String part:path.substring(1).split("/",-1))if(part.isEmpty()||part.equals(".")||part.equals(".."))throw new IOException("Declare literal canonical Linux path components, without inferred normalization");
        NextflowParameters.unicode(path);return path;
    }
    private static NextflowProcess.Limits process(Map<?,?> p)throws IOException {
        keys(p,"wall_millis","address_space_bytes","cpu_seconds","file_bytes","open_files","workspace_bytes","file_count","processes","threads","sampled_rss_bytes","monitor_millis");
        return new NextflowProcess.Limits(integer(p.get("wall_millis"),1,604800000),integer(p.get("address_space_bytes"),16777216,1099511627776L),integer(p.get("cpu_seconds"),1,604800),integer(p.get("file_bytes"),1,1000000000000L),
            (int)integer(p.get("open_files"),8,1048576),integer(p.get("workspace_bytes"),1,1000000000000L),(int)integer(p.get("file_count"),4,1000000),(int)integer(p.get("processes"),1,4096),(int)integer(p.get("threads"),1,1048576),integer(p.get("sampled_rss_bytes"),1,1099511627776L),(int)integer(p.get("monitor_millis"),1,1000));
    }
}
