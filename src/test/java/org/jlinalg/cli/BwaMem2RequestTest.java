/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class BwaMem2RequestTest {
    Map<String,Object> artifact(String path){return Map.of("file",path,"bytes",1L,"sha256","0".repeat(64));}
    Map<String,Object> definition(boolean align){
        var p=new LinkedHashMap<String,Object>();p.put("schema_version",1L);p.put("mode",align?"ALIGN":"INDEX");p.put("release","2.3");p.put("runtime_root","/native/runtime");p.put("reference",align?null:artifact("/input/complete reference.fa.gz"));p.put("index",align?artifact("/input/index/index-manifest.json"):null);p.put("read1",align?artifact("/input/read1.fastq.gz"):null);p.put("read2",align?artifact("/input/read2.fastq.gz"):null);p.put("threads",1L);
        var a=new LinkedHashMap<String,Object>();a.put("read_group","original.RG");a.put("sample","original.sample");a.put("library",null);a.put("soft_clip_supplementary",true);a.put("mark_shorter_split_secondary",false);a.put("seed_length",null);a.put("minimum_score",null);a.put("insert_size",null);p.put("alignment",align?a:null);
        var c=new LinkedHashMap<String,Object>();for(String key:List.of("file_bytes","decoded_bytes","line_bytes","reference_bases","reference_contigs","reference_ambiguity_runs","read_bases","reads","read_total_bases","sam_records","bundle_bytes","bundle_members"))c.put(key,1000000L);p.put("capacities",c);
        p.put("process_limits",Map.ofEntries(Map.entry("wall_millis",60000L),Map.entry("address_space_bytes",1073741824L),Map.entry("cpu_seconds",60L),Map.entry("file_bytes",1000000L),Map.entry("open_files",1000L),Map.entry("workspace_bytes",10000000L),Map.entry("file_count",10000L),Map.entry("processes",64L),Map.entry("threads",128L),Map.entry("sampled_rss_bytes",1073741824L),Map.entry("monitor_millis",100L)));return p;
    }
    @Test void indexUsesEntireExplicitReferenceAndNoInferredAssemblyOrReadSettings()throws Exception {
        var request=BwaMem2Request.parse(definition(false));assertEquals("INDEX",request.mode());assertEquals("/input/complete reference.fa.gz",request.reference().file());assertNull(request.alignment());assertEquals(List.of("/native/runtime/bwa-mem2","index","-p","/output/index/reference","/output/captures/reference.input"),BwaMem2Workflow.command(request,"/output",request.runtime()));
    }
    @Test void alignmentKeepsOriginalOptionalDefaultsAndLiteralInsertSizeTokens()throws Exception {
        var p=definition(true);var defaults=BwaMem2Request.parse(p);assertNull(defaults.alignment().seedLength());assertNull(defaults.alignment().minimumScore());assertTrue(defaults.alignment().softClip());
        @SuppressWarnings("unchecked")var a=(Map<String,Object>)p.get("alignment");a.put("insert_size",List.of("4e2","20.0","500","300"));var request=BwaMem2Request.parse(p);var command=BwaMem2Workflow.command(request,"/output",request.runtime());assertTrue(command.contains("4e2,20.0,500,300"));assertTrue(command.contains("-Y"));assertFalse(command.contains("-k"));assertFalse(command.contains("-T"));
    }
    @Test void unknownFieldsAndPartiallySpecifiedBiologicalInputsAreNotIgnored() {
        var extra=definition(false);extra.put("allow_reference_subset",true);assertThrows(IOException.class,()->BwaMem2Request.parse(extra));
        var mixed=definition(false);mixed.put("read1",artifact("/input/unexpected.fq"));assertThrows(IOException.class,()->BwaMem2Request.parse(mixed));
    }
    @Test void unsupportedSourceTransportOrIncompleteInsertChoicesRequireExplicitCorrection() {
        var p=definition(true);@SuppressWarnings("unchecked")var a=(Map<String,Object>)p.get("alignment");a.put("insert_size",List.of("400","20"));assertThrows(IOException.class,()->BwaMem2Request.parse(p));a.put("insert_size",null);a.put("sample","original\\tother");assertThrows(IOException.class,()->BwaMem2Request.parse(p));
    }
}
