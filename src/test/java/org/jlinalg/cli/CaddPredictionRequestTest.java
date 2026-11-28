/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class CaddPredictionRequestTest {
    static Map<String,Object> request(){
        var p=new LinkedHashMap<String,Object>();p.put("schema_version",1);p.put("version","1.6");p.put("mode","PREDICT_ALL");p.put("assembly","GRCh38");p.put("include_annotations",true);p.put("input_vcf","/data/original input.vcf");
        for(String kind:List.of("runtime","reference"))p.put(kind+"_setup",new LinkedHashMap<>(Map.of("file","/setup/"+kind+".json","bytes",100,"sha256","0".repeat(64))));
        for(String name:List.of("maximum_file_bytes","maximum_decoded_characters","maximum_output_bytes","maximum_workspace_bytes","maximum_hierarchy_group_characters"))p.put(name,100000000L);
        for(String name:List.of("maximum_source_rows","maximum_input_lines","maximum_input_alleles","maximum_hierarchy_group_rows"))p.put(name,100000L);
        p.put("maximum_feature_values",1000000000L);p.put("maximum_line_characters",100000);p.put("sort_memory_bytes",16777216);p.put("sort_maximum_parts",8192);
        var process=new LinkedHashMap<String,Object>();process.put("wall_millis",3600000);process.put("address_space_bytes",34359738368L);process.put("cpu_seconds",3600);process.put("file_bytes",1000000000);process.put("open_files",4096);process.put("workspace_bytes",20000000000L);process.put("file_count",100000);process.put("processes",256);process.put("threads",1024);process.put("sampled_rss_bytes",17179869184L);process.put("monitor_millis",250);p.put("process_limits",process);return p;
    }
    @Test void fullExplicitRequestBuildsCompleteMethodCapacities()throws Exception {
        var r=CaddPredictionRequest.parse(request());assertEquals("GRCh38",r.assembly());assertTrue(r.annotations());assertEquals("/data/original input.vcf",r.input());assertEquals(1028,NextflowFiles.integer(CaddPredictionProfiles.assembly(r.assembly()).get("features"),1,10000));assertEquals(100000,r.inputLimits().alleles());assertEquals(100000,r.audit().rows());assertEquals(1000000000L,r.audit().featureValues());assertEquals(100000000,r.hierarchy().maximumGroupCharacters());assertEquals(100000,r.hierarchy().maximumLineCharacters());assertEquals(100000,r.hierarchy().maximumGroupRows());
    }
    @Test void assemblyAndModelEditionsCannotBeSubstituted()throws Exception {
        for(var pair:List.of(Map.entry("assembly","hg38"),Map.entry("assembly","GRCh37 "),Map.entry("version","1.7"))){var p=request();p.put(pair.getKey(),pair.getValue());assertThrows(NextflowProcess.Unavailable.class,()->CaddPredictionRequest.parse(p));}
        var p=request();p.put("assembly","GRCh37");p.put("include_annotations",false);assertFalse(CaddPredictionRequest.parse(p).annotations());
    }
    @Test void noImplicitModeOutputOrUnreportedSubsamplingOptions()throws Exception {
        var p=request();p.put("mode","LOOKUP");assertThrows(IOException.class,()->CaddPredictionRequest.parse(p));var missing=request();missing.remove("include_annotations");assertThrows(IOException.class,()->CaddPredictionRequest.parse(missing));
        for(String option:List.of("sample_rows","subset_reference","repair_ids","extra_arguments")){var changed=request();changed.put(option,1);assertThrows(IOException.class,()->CaddPredictionRequest.parse(changed));}
    }
    @Test void artifactHashAndFullSetupPopulationFieldsAreClosed()throws Exception {
        for(Object bad:List.of(Map.of("file","/setup/runtime.json","bytes",100,"sha256","wrong"),Map.of("file","/setup/runtime.json","bytes",100,"sha256","0".repeat(64),"skip_missing_packages",true))){var p=request();p.put("runtime_setup",bad);assertThrows(IOException.class,()->CaddPredictionRequest.parse(p));}
    }
    @Test void capacitiesAreWholePositiveExactIntegers()throws Exception {
        for(String name:List.of("maximum_file_bytes","maximum_source_rows","maximum_feature_values","maximum_input_lines","maximum_input_alleles","maximum_hierarchy_group_rows","sort_memory_bytes","sort_maximum_parts")){var p=request();p.put(name,0);assertThrows(IOException.class,()->CaddPredictionRequest.parse(p));}
        var p=request();p.put("maximum_source_rows",1.5);assertThrows(IOException.class,()->CaddPredictionRequest.parse(p));
    }
    @Test void literalUnicodeInputFilenamesSurviveAndUnsafePathsAreRejected()throws Exception {
        var p=request();p.put("input_vcf","/data/研究 original.vcf");assertEquals("/data/研究 original.vcf",CaddPredictionRequest.parse(p).input());
        for(String path:List.of("relative.vcf","D:\\input.vcf","/data/../input.vcf","/data//input.vcf","/data/input\n.vcf")){var changed=request();changed.put("input_vcf",path);assertThrows(IOException.class,()->CaddPredictionRequest.parse(changed));}
    }
    @Test void processCapacitiesAndUnknownProcessOptionsCannotBeIgnored()throws Exception {
        var p=request();var limits=processCopy(p);limits.put("threads",0);p.put("process_limits",limits);assertThrows(IOException.class,()->CaddPredictionRequest.parse(p));
        var changed=request();limits=processCopy(changed);limits.put("relax_guards",true);changed.put("process_limits",limits);assertThrows(IOException.class,()->CaddPredictionRequest.parse(changed));
    }
    private static Map<String,Object> processCopy(Map<String,Object> request)throws IOException {var result=new LinkedHashMap<String,Object>();for(var e:NextflowFiles.object(request.get("process_limits")).entrySet())result.put(NextflowFiles.text(e.getKey()),e.getValue());return result;}
}
