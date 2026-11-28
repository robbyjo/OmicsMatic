/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import java.io.IOException;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class StarSoloRequestTest {
    static Map<String,Object> artifact(String file){var map=new LinkedHashMap<String,Object>();map.put("file",file);map.put("bytes",100);map.put("sha256","1".repeat(64));return map;}
    static Map<String,Object> request(){
        var p=new LinkedHashMap<String,Object>();p.put("schema_version",1);p.put("version","2.7.11b");var binary=artifact("/permitted/STAR");binary.put("bytes",StarSoloRequest.BINARY.bytes());binary.put("sha256",StarSoloRequest.BINARY.sha256());p.put("runtime_binary",binary);
        p.put("index_manifest",artifact("/permitted/index/star-index.json"));p.put("whitelist",artifact("/original/whitelist.txt"));var lane=new LinkedHashMap<String,Object>();lane.put("cdna_read1",artifact("/original/cdna.fastq"));lane.put("cdna_read2",null);lane.put("barcode_read",artifact("/original/barcode.fastq"));p.put("lanes",List.of(lane));
        p.put("pairing_rule","exact-token");p.put("whitelist_policy","canonical-ACGT-required");p.put("barcode_geometry",new LinkedHashMap<>(Map.of("cb_start",1,"cb_length",4,"umi_start",5,"umi_length",4,"barcode_mate",0,"barcode_read_length",8,"clip5p_bases",List.of(0),"clip3p_bases",List.of(0))));
        var s=new LinkedHashMap<String,Object>();s.put("features",List.of("Gene","GeneFull","Velocyto"));s.put("strand","Unstranded");s.put("barcode_match","Exact");s.put("umi_dedup","Exact");s.put("umi_filtering","-");s.put("multimappers",List.of("Unique"));s.put("cell_filter",new LinkedHashMap<>(Map.of("mode","None","parameters",List.of())));s.put("two_pass","None");s.put("junctions",null);s.put("sjdb_overhang",79);s.put("threads",1);s.put("seed",777);
        var a=new LinkedHashMap<String,Object>();a.put("format","SAM");a.put("attributes",List.of("NH","HI","AS","nM"));a.put("ends_type","Local");a.put("multimap_max",10);a.put("score_min",0);a.put("match_min",0);a.put("score_fraction",0.66);a.put("match_fraction",0.66);a.put("unique_mapq",255);a.put("intron_min",21);a.put("intron_max",0);a.put("adapter_clipping","Hamming");s.put("alignment",a);
        var w=new LinkedHashMap<String,Object>();w.put("mode","None");w.put("vcf",null);w.put("samples",List.of());s.put("wasp",w);p.put("scientific",s);
        var c=new LinkedHashMap<String,Object>();c.put("maximum_file_bytes",100000000);c.put("maximum_decoded_input_bytes",200000000);c.put("maximum_fragments",1000000);c.put("maximum_line_bytes",100000);c.put("maximum_axis_entries",100000);c.put("maximum_matrix_entries",1000000);c.put("maximum_numeric_characters",100);c.put("maximum_numeric_scale",100);c.put("sort_memory_records",1000);c.put("maximum_sort_bytes",100000000);c.put("maximum_sort_files",1000);c.put("maximum_workspace_bytes",1000000000);p.put("capacity",c);
        var l=new LinkedHashMap<String,Object>();l.put("wall_millis",60000);l.put("address_space_bytes",2147483648L);l.put("cpu_seconds",60);l.put("file_bytes",100000000);l.put("open_files",256);l.put("workspace_bytes",1000000000);l.put("file_count",1000);l.put("processes",16);l.put("threads",64);l.put("sampled_rss_bytes",1073741824);l.put("monitor_millis",100);p.put("process_limits",l);return p;
    }
    @SuppressWarnings("unchecked") static Map<String,Object> sub(Map<String,Object> p,String name){return (Map<String,Object>)p.get(name);}
    private static StarSoloRequest.Request parse(Map<String,Object> p)throws IOException{return StarSoloRequest.parse(NextflowFiles.object(NextflowParameters.parse(NextflowJson.json(p),4194304,100000)));}
    @Test void fullyExplicitRequestRetainsOriginalReleaseGeometryAndScientificSettings()throws Exception {
        var r=parse(request());assertEquals(1,r.cdnaMates());assertEquals(8,r.geometry().barcodeReadLength());assertEquals(List.of("Gene","GeneFull","Velocyto"),r.features());assertEquals("None",r.cellFilter());assertEquals("/original/cdna.fastq",r.lanes().get(0).cdna1().file());
    }
    @Test void unknownOrMissingScientificChoicesNeverGetFilledFromDefaults()throws Exception {
        var missing=request();sub(missing,"scientific").remove("strand");assertThrows(IOException.class,()->parse(missing));
        var extra=request();sub(extra,"scientific").put("extra_args",List.of("--runMode","genomeGenerate"));assertThrows(IOException.class,()->parse(extra));
        var unknown=request();sub(unknown,"scientific").put("umi_dedup","approximate");assertThrows(IOException.class,()->parse(unknown));
    }
    @Test void unresolvedAuthorCellFilterPlaceholderAndWrongParameterCountsRefuse()throws Exception {
        var p=request();sub(p,"scientific").put("cell_filter",Map.of("mode","TopCells","parameters",List.of("%s")));assertThrows(IOException.class,()->parse(p));
        sub(p,"scientific").put("cell_filter",Map.of("mode","EmptyDrops_CR","parameters",List.of(3000)));assertThrows(IOException.class,()->parse(p));
        sub(p,"scientific").put("cell_filter",Map.of("mode","TopCells","parameters",List.of(1)));assertEquals("TopCells",parse(p).cellFilter());
    }
    @Test void exactMissingReleaseIsUnavailableButAlteredRuntimeOrPathIsInvalid()throws Exception {
        var historic=request();historic.put("version","2.7.9a");assertThrows(NextflowProcess.Unavailable.class,()->parse(historic));
        var changed=request();sub(changed,"runtime_binary").put("sha256","0".repeat(64));assertThrows(IOException.class,()->parse(changed));
        var path=request();sub(path,"index_manifest").put("file","/original/../index.json");assertThrows(IOException.class,()->parse(path));
        assertDoesNotThrow(()->StarSoloWorkflow.requireOutputPath("/tmp/omicsmatic-source_1.2"));
        for(String output:List.of("/tmp/space in output","/tmp/comma,output","/tmp/dollar$","/tmp/back`tick","/tmp/semicolon;","/tmp/quote\""))assertThrows(IOException.class,()->StarSoloWorkflow.requireOutputPath(output));
        assertEquals("/original data/literal.fastq",StarSoloRequest.path("/original data/literal.fastq"));
    }
    @Test void incompatibleUmiAndWaspRecipesFailWithoutInventingSamplesOrAttributes()throws Exception {
        var incompatible=request();sub(incompatible,"scientific").put("umi_filtering","MultiGeneUMI_CR");assertThrows(IOException.class,()->parse(incompatible));
        var p=request();var w=sub(sub(p,"scientific"),"wasp");w.put("mode","SAMtag");w.put("vcf",artifact("/original/variants.vcf"));w.put("samples",List.of("literal.sample-1"));var original=p;assertThrows(IOException.class,()->parse(original));
        sub(sub(p,"scientific"),"alignment").put("attributes",List.of("NH","vW"));assertThrows(IOException.class,()->parse(p));
        sub(sub(p,"scientific"),"alignment").put("format","BAM_Unsorted");assertNotNull(parse(p));
        w.put("samples",List.of("sample1","sample2"));var multiple=p;assertThrows(IOException.class,()->parse(multiple));w.put("samples",List.of("--literal-original-header-name"));assertNotNull(parse(p));
    }
    @Test void embeddedBarcodeRequiresWholeSecondMateAndExplicitClips()throws Exception {
        var p=request();sub(p,"barcode_geometry").put("barcode_mate",1);assertThrows(IOException.class,()->parse(p));
        var lane=NextflowFiles.object(NextflowFiles.list(p.get("lanes")).get(0));var replacement=new LinkedHashMap<String,Object>();for(var row:lane.entrySet())replacement.put((String)row.getKey(),row.getValue());replacement.put("cdna_read2",artifact("/original/cdna2.fastq"));replacement.put("barcode_read",null);p.put("lanes",List.of(replacement));
        sub(p,"barcode_geometry").put("clip5p_bases",List.of(8,0));sub(p,"barcode_geometry").put("clip3p_bases",List.of(0,0));assertEquals(2,parse(p).cdnaMates());
    }
}
