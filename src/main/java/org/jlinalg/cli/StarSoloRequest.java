/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.sequence.StarSoloCounts;
import static org.jlinalg.cli.NextflowFiles.*;

/** Closed scientific request for the original STAR2.7.11b CB_UMI_Simple workflow. */
final class StarSoloRequest {
    private StarSoloRequest() { }
    static final String VERSION="2.7.11b";
    static final Pin BINARY=new Pin(7187536,"36e94b899a56b0ea5de5d65e722f55bc552b6713bd2d1e83a5c2abbd06c9881a");
    record Artifact(String file,Pin pin) { }
    record Lane(Artifact cdna1,Artifact cdna2,Artifact barcode) { }
    record Geometry(int cbStart,int cbLength,int umiStart,int umiLength,int barcodeMate,int barcodeReadLength,List<Integer> clip5,List<Integer> clip3) {
        Geometry {clip5=List.copyOf(clip5);clip3=List.copyOf(clip3);}
    }
    record Capacity(long fileBytes,long decodedBytes,long fragments,int lineBytes,int axisEntries,long matrixEntries,
                    int numericCharacters,int numericScale,int sortRecords,long sortBytes,int sortFiles,long workspaceBytes) {
        StarSoloCounts.Limits matrices(){return new StarSoloCounts.Limits(fileBytes,lineBytes,axisEntries,matrixEntries,numericCharacters,numericScale,sortRecords,sortBytes,sortFiles);}
    }
    record Request(Artifact binary,Artifact index,Artifact whitelist,List<Lane> lanes,String pairing,String whitelistPolicy,
                   Geometry geometry,Map<String,Object> scientific,Capacity capacity,NextflowProcess.Limits process,Map<String,Object> raw) {
        Request {lanes=List.copyOf(lanes);scientific=Collections.unmodifiableMap(new LinkedHashMap<>(scientific));raw=Collections.unmodifiableMap(new LinkedHashMap<>(raw));}
        int cdnaMates(){return lanes.get(0).cdna2==null?1:2;}
        List<String> features()throws IOException{return strings(scientific.get("features"));}
        String cellFilter()throws IOException{return text(object(scientific.get("cell_filter")).get("mode"));}
    }
    static Request read(Path file)throws IOException {
        return parse(object(NextflowParameters.parse(utf8(bytes(file,4194304)),4194304,100000)));
    }
    static Request parse(Map<?,?> p)throws IOException {
        keys(p,"schema_version","version","runtime_binary","index_manifest","whitelist","lanes","pairing_rule","whitelist_policy","barcode_geometry","scientific","capacity","process_limits");
        integer(p.get("schema_version"),1,1);
        if(!VERSION.equals(p.get("version")))throw new NextflowProcess.Unavailable("The requested exact STARsolo release is not represented. Supply the qualified original STAR2.7.11b runtime/index or skip dependent analysis; historical releases are not substituted.");
        Artifact binary=artifact(p.get("runtime_binary")),index=artifact(p.get("index_manifest")),whitelist=nullableArtifact(p.get("whitelist"));
        if(!binary.pin.equals(BINARY))throw new IOException("Runtime identity differs from the unmodified official STAR2.7.11b Linux static executable");
        var lanes=new ArrayList<Lane>();for(Object item:list(p.get("lanes"))){var lane=object(item);keys(lane,"cdna_read1","cdna_read2","barcode_read");lanes.add(new Lane(artifact(lane.get("cdna_read1")),nullableArtifact(lane.get("cdna_read2")),nullableArtifact(lane.get("barcode_read"))));}
        if(lanes.isEmpty()||lanes.size()>10000)throw new IOException("Declare every complete lane explicitly within request capacity");
        String pairing=choice(p.get("pairing_rule"),Set.of("exact-token","slash-mate"),"pairing rule");
        String whitelistPolicy=choice(p.get("whitelist_policy"),Set.of("canonical-ACGT-required","upstream-literal"),"explicit whitelist policy");
        var geo=object(p.get("barcode_geometry"));keys(geo,"cb_start","cb_length","umi_start","umi_length","barcode_mate","barcode_read_length","clip5p_bases","clip3p_bases");
        int mates=lanes.get(0).cdna2==null?1:2,barcodeMate=(int)integer(geo.get("barcode_mate"),0,2);
        for(Lane lane:lanes){
            if((lane.cdna2==null?1:2)!=mates||((barcodeMate==0)!=(lane.barcode!=null)))throw new IOException("All lanes must use the same explicit cDNA/barcode layout; no missing mate/file is inferred");
            if(barcodeMate>0&&mates!=2)throw new IOException("Embedded-barcode paired layout requires both complete cDNA mate files");
        }
        Geometry geometry=new Geometry((int)integer(geo.get("cb_start"),1,1000000),(int)integer(geo.get("cb_length"),1,31),
            (int)integer(geo.get("umi_start"),1,1000000),(int)integer(geo.get("umi_length"),1,16),barcodeMate,
            (int)integer(geo.get("barcode_read_length"),0,1000000),clips(geo.get("clip5p_bases"),mates),clips(geo.get("clip3p_bases"),mates));
        var s=copy(object(p.get("scientific")));validateScientific(s);
        Capacity capacity=capacity(object(p.get("capacity")));NextflowProcess.Limits process=process(object(p.get("process_limits")));
        if(process.workspaceBytes()!=capacity.workspaceBytes)throw new IOException("Source and complete native workspace capacities must agree");
        return new Request(binary,index,whitelist,lanes,pairing,whitelistPolicy,geometry,s,capacity,process,copy(p));
    }
    private static void validateScientific(Map<String,Object> s)throws IOException {
        keys(s,"features","strand","barcode_match","umi_dedup","umi_filtering","multimappers","cell_filter","two_pass","junctions","sjdb_overhang","alignment","wasp","threads","seed");
        var features=strings(s.get("features"));var validFeatures=Set.of("Gene","GeneFull","GeneFull_ExonOverIntron","GeneFull_Ex50pAS","SJ","Velocyto");
        uniqueChoices(features,validFeatures,"complete selected feature set");if(features.contains("Velocyto")&&!features.contains("Gene"))throw new IOException("Explicit Velocyto selection requires Gene in the original source workflow");
        choice(s.get("strand"),Set.of("Forward","Reverse","Unstranded"),"source library strand");
        choice(s.get("barcode_match"),Set.of("Exact","1MM","1MM_multi","1MM_multi_pseudocounts","1MM_multi_Nbase_pseudocounts"),"source barcode matching");
        String dedup=choice(s.get("umi_dedup"),Set.of("Exact","NoDedup","1MM_All","1MM_Directional","1MM_Directional_UMItools","1MM_CR"),"source UMI deduplication");
        String filter=choice(s.get("umi_filtering"),Set.of("-","MultiGeneUMI","MultiGeneUMI_CR"),"source UMI filtering");
        if(filter.equals("MultiGeneUMI_CR")&&!dedup.equals("1MM_CR"))throw new IOException("Original MultiGeneUMI_CR requires original 1MM_CR deduplication");
        uniqueChoices(strings(s.get("multimappers")),Set.of("Unique","Uniform","Rescue","PropUnique","EM"),"source multimapping quantifiers");
        cellFilter(object(s.get("cell_filter")));
        String pass=choice(s.get("two_pass"),Set.of("None","Basic"),"source two-pass mode");
        Artifact junctions=nullableArtifact(s.get("junctions"));if(junctions!=null&&pass.equals("Basic"))throw new IOException("Select original Basic discovery or explicit supplied junctions, without silently combining recipes");
        integer(s.get("sjdb_overhang"),1,1000000);integer(s.get("threads"),1,256);integer(s.get("seed"),0,Integer.MAX_VALUE);
        var a=object(s.get("alignment"));keys(a,"format","attributes","ends_type","multimap_max","score_min","match_min","score_fraction","match_fraction","unique_mapq","intron_min","intron_max","adapter_clipping");
        String format=choice(a.get("format"),Set.of("None","SAM","BAM_Unsorted","BAM_SortedByCoordinate"),"source alignment output");
        var attributes=strings(a.get("attributes"));uniqueChoices(attributes,Set.of("NH","HI","AS","nM","NM","MD","jM","jI","XS","RG","MC","CR","CY","UR","UY","CB","UB","GX","GN","sS","sQ","sM","vA","vG","vW"),"explicit source SAM attributes");
        choice(a.get("ends_type"),Set.of("Local","EndToEnd","Extend5pOfRead1","Extend5pOfReads12"),"source end alignment");
        integer(a.get("multimap_max"),1,1000000);integer(a.get("score_min"),0,10000000);integer(a.get("match_min"),0,10000000);
        decimal(a.get("score_fraction"),0,1,"source score fraction");decimal(a.get("match_fraction"),0,1,"source match fraction");
        integer(a.get("unique_mapq"),0,255);long min=integer(a.get("intron_min"),1,Integer.MAX_VALUE),max=integer(a.get("intron_max"),0,Integer.MAX_VALUE);
        if(max!=0&&max<min)throw new IOException("Source maximum intron must be zero-derived or at least the selected minimum");
        choice(a.get("adapter_clipping"),Set.of("Hamming","CellRanger4"),"original STAR adapter algorithm; Hamming with source default '-' adapter sequences performs no adapter matching");
        var w=object(s.get("wasp"));keys(w,"mode","vcf","samples");String mode=choice(w.get("mode"),Set.of("None","SAMtag"),"original built-in WASP mode");
        Artifact vcf=nullableArtifact(w.get("vcf"));var samples=strings(w.get("samples"));
        if((vcf!=null)!=mode.equals("SAMtag")||mode.equals("None")&&!samples.isEmpty())throw new IOException("Declare original WASP mode and its entire VCF together; no variant/input subset is fabricated");
        if(mode.equals("SAMtag")&&(!format.startsWith("BAM_")||!attributes.contains("vW")))throw new IOException("Original STAR2.7.11b WASP requires retained BAM output and explicit vW; SAM and None are not supported. Select an original BAM mode without changing the complete input/VCF.");
        if(mode.equals("SAMtag")&&samples.size()!=1)throw new IOException("Original STAR2.7.11b reads only the first VCF sample (column 10). Explicitly declare that one original header name; no sample-selection option, VCF subset or column reordering is invented.");
        var seen=new HashSet<String>();for(String sample:samples)if(sample.isEmpty()||sample.chars().anyMatch(c->Character.isWhitespace(c)||Character.isISOControl(c))||!seen.add(sample))throw new IOException("Preserve explicit distinct literal original VCF sample names without guessing or repair");
    }
    private static void cellFilter(Map<?,?> p)throws IOException {
        keys(p,"mode","parameters");String mode=choice(p.get("mode"),Set.of("None","TopCells","CellRanger2.2","EmptyDrops_CR"),"original cell filter");var values=list(p.get("parameters"));
        int count=switch(mode){case "None"->0;case "TopCells"->1;case "CellRanger2.2"->3;default->10;};
        if(values.size()!=count)throw new IOException("Declare every parameter for the selected original cell filter; unresolved author placeholders such as %s are never filled automatically");
        if(count==0)return;integer(values.get(0),0,4294967295L);
        if(count>=3){decimal(values.get(1),0,1,"cell-filter maximum percentile");positive(values.get(2),"cell-filter maximum/minimum ratio");}
        if(count==10){
            long lower=integer(values.get(3),0,4294967295L),upper=integer(values.get(4),0,4294967295L);if(upper<lower)throw new IOException("Original EmptyDrops ambient-rank bounds are reversed");
            integer(values.get(5),0,4294967295L);decimal(values.get(6),0,1,"EmptyDrops minimum UMI fraction");integer(values.get(7),1,4294967295L);
            decimal(values.get(8),0,1,"EmptyDrops FDR");integer(values.get(9),1,4294967295L);
        }
    }
    static String argument(Object value)throws IOException {
        if(value instanceof NextflowParameters.NumberToken token)return token.text();
        if(value instanceof Byte||value instanceof Short||value instanceof Integer||value instanceof Long||value instanceof java.math.BigDecimal||value instanceof java.math.BigInteger)return value.toString();
        if(value instanceof Double d&&Double.isFinite(d))return d.toString();
        throw new IOException("Explicit finite numeric source parameter required; placeholders/NA/NaN/Inf are not replaced");
    }
    private static void positive(Object value,String context)throws IOException {double n=decimal(value,0,Double.MAX_VALUE,context);if(n<=0)throw new IOException("Positive "+context+" required");}
    private static double decimal(Object value,double minimum,double maximum,String context)throws IOException {
        try{double n=Double.parseDouble(argument(value));if(!Double.isFinite(n)||n<minimum||n>maximum)throw new IOException("Invalid "+context+"; retain the original value without correction");return n;}catch(NumberFormatException invalid){throw new IOException("Invalid explicit "+context,invalid);}
    }
    private static List<Integer> clips(Object value,int mates)throws IOException {
        var rows=list(value);if(rows.size()!=mates)throw new IOException("Declare each original cDNA mate's clipping values explicitly");var result=new ArrayList<Integer>();for(Object row:rows)result.add((int)integer(row,0,1000000));return result;
    }
    private static Capacity capacity(Map<?,?> p)throws IOException {
        keys(p,"maximum_file_bytes","maximum_decoded_input_bytes","maximum_fragments","maximum_line_bytes","maximum_axis_entries","maximum_matrix_entries","maximum_numeric_characters","maximum_numeric_scale","sort_memory_records","maximum_sort_bytes","maximum_sort_files","maximum_workspace_bytes");
        try {
            var result=new Capacity(integer(p.get("maximum_file_bytes"),1,1000000000000L),integer(p.get("maximum_decoded_input_bytes"),1,4000000000000L),integer(p.get("maximum_fragments"),1,1000000000000L),
                (int)integer(p.get("maximum_line_bytes"),16,16777216),(int)integer(p.get("maximum_axis_entries"),1,50000000),integer(p.get("maximum_matrix_entries"),0,1000000000000L),
                (int)integer(p.get("maximum_numeric_characters"),1,1048576),(int)integer(p.get("maximum_numeric_scale"),0,1048576),(int)integer(p.get("sort_memory_records"),1,10000000),
                integer(p.get("maximum_sort_bytes"),1,1000000000000L),(int)integer(p.get("maximum_sort_files"),1,1000000),integer(p.get("maximum_workspace_bytes"),1,1000000000000L));
            result.matrices();return result;
        }catch(IllegalArgumentException invalid){throw new IOException("Invalid complete native source/matrix capacities; no input prefix or reduced model is selected",invalid);}
    }
    private static NextflowProcess.Limits process(Map<?,?> p)throws IOException {
        keys(p,"wall_millis","address_space_bytes","cpu_seconds","file_bytes","open_files","workspace_bytes","file_count","processes","threads","sampled_rss_bytes","monitor_millis");
        return new NextflowProcess.Limits(integer(p.get("wall_millis"),1,604800000),integer(p.get("address_space_bytes"),16777216,1099511627776L),integer(p.get("cpu_seconds"),1,604800),integer(p.get("file_bytes"),1,1000000000000L),
            (int)integer(p.get("open_files"),8,1048576),integer(p.get("workspace_bytes"),1,1000000000000L),(int)integer(p.get("file_count"),4,1000000),(int)integer(p.get("processes"),1,4096),(int)integer(p.get("threads"),1,1048576),integer(p.get("sampled_rss_bytes"),1,1099511627776L),(int)integer(p.get("monitor_millis"),1,1000));
    }
    static Artifact nullableArtifact(Object raw)throws IOException{return raw==null?null:artifact(raw);}
    static Artifact artifact(Object raw)throws IOException {var p=object(raw);keys(p,"file","bytes","sha256");return new Artifact(path(p.get("file")),fingerprint(p,1000000000000L));}
    static String path(Object raw)throws IOException {
        String value=text(raw);NextflowParameters.unicode(value);
        if(!value.startsWith("/")||value.endsWith("/")||value.indexOf('\\')>=0||value.chars().anyMatch(c->c<32||c==127))throw new IOException("Declare a complete canonical absolute Linux source path; portable verification retains paths only as metadata");
        for(String part:value.substring(1).split("/",-1))if(part.isEmpty()||part.equals(".")||part.equals(".."))throw new IOException("Source artifact path has inferred/empty components");return value;
    }
    private static String choice(Object raw,Set<String> choices,String context)throws IOException {String value=text(raw);if(!choices.contains(value))throw new IOException("Unknown "+context+": "+value);return value;}
    private static void uniqueChoices(List<String> values,Set<String> choices,String context)throws IOException {if(values.isEmpty()||new HashSet<>(values).size()!=values.size()||!choices.containsAll(values))throw new IOException("Invalid or repeated "+context);}
    private static Map<String,Object> copy(Map<?,?> p)throws IOException {var result=new LinkedHashMap<String,Object>();for(var e:p.entrySet())result.put(text(e.getKey()),e.getValue());return result;}
}
