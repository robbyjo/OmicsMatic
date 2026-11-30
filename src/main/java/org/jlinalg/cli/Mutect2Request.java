/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete explicit single-individual somatic cohort; no opaque caller arguments. */
final class Mutect2Request {
    private Mutect2Request() { }
    static final Set<String> CALL_NUMERIC=Set.of("initial-tumor-lod","tumor-lod-to-emit","normal-lod","minimum-allele-fraction","pruning-lod-threshold");
    static final Set<String> CALL_INTEGER=Set.of("max-reads-per-alignment-start","min-base-quality-score","max-mnp-distance","callable-depth");
    static final Set<String> FILTER_NUMERIC=Set.of("min-allele-fraction","contamination-estimate","false-discovery-rate","f-score-beta","initial-threshold");
    static Map<?,?> read(Path path)throws IOException {var d=object(json(path,4_194_304));validate(d);return d;}
    static String unix(Object value)throws IOException {
        String s=text(value);if(!s.startsWith("/")||s.indexOf('\\')>=0||s.chars().anyMatch(c->c<32||c==127)||s.endsWith("/"))throw new IOException("Canonical absolute Linux Mutect2 path required");
        for(String part:s.substring(1).split("/",-1))if(part.isEmpty()||part.equals(".")||part.equals(".."))throw new IOException("Noncanonical original Mutect2 path");return s;
    }
    static void validate(Map<?,?> d)throws IOException {
        keys(d,"schema_version","edition","runtime_binding","mode","reference","tumor","normal","intervals","germline_resource","panel_of_normals","contamination_table","tumor_segmentation","learn_read_orientation_model","mutect2_arguments","filter_arguments","java_heap_mib","maximum_bam_records","maximum_variant_records","maximum_alternate_alleles","maximum_file_bytes","maximum_bundle_bytes","maximum_bundle_members","process_limits");
        integer(d.get("schema_version"),1,1);
        if(!"4.7.0.0".equals(d.get("edition")))throw new NextflowProcess.Unavailable("Exact requested Mutect2 edition is unqualified; no historical-edition substitution");
        unix(d.get("runtime_binding"));String mode=text(d.get("mode"));
        if(!Set.of("TUMOR_NORMAL","TUMOR_ONLY","MITOCHONDRIA").contains(mode))throw new NextflowProcess.Unavailable("Unqualified original Mutect2 calling mode");
        var reference=object(d.get("reference"));keys(reference,"fasta","fai","dictionary");for(Object value:reference.values())unix(value);
        sample(object(d.get("tumor")));
        if(mode.equals("TUMOR_NORMAL")) {
            sample(object(d.get("normal")));
            if(object(d.get("normal")).get("sample").equals(object(d.get("tumor")).get("sample")))throw new IOException("Tumor and normal must retain distinct literal sample identities");
        }else if(d.get("normal")!=null)throw new NextflowProcess.Unavailable("This scoped single-sample mode requires normal=null; joint mitochondrial or multiple-individual models need separate qualification");
        for(String key:List.of("intervals","contamination_table","tumor_segmentation"))if(d.get(key)!=null)unix(d.get(key));
        for(String key:List.of("germline_resource","panel_of_normals"))if(d.get(key)!=null){var row=object(d.get(key));keys(row,"vcf","index");unix(row.get("vcf"));unix(row.get("index"));}
        if(!(d.get("learn_read_orientation_model")instanceof Boolean))throw new IOException("Explicit read-orientation-model selection required");
        arguments(object(d.get("mutect2_arguments")),CALL_NUMERIC,CALL_INTEGER);arguments(object(d.get("filter_arguments")),FILTER_NUMERIC,Set.of());
        int heap=(int)integer(d.get("java_heap_mib"),256,262144);
        integer(d.get("maximum_bam_records"),1,1_000_000_000_000L);integer(d.get("maximum_variant_records"),1,1_000_000_000_000L);integer(d.get("maximum_alternate_alleles"),1,100_000);
        long file=integer(d.get("maximum_file_bytes"),1,1_000_000_000_000L);integer(d.get("maximum_bundle_bytes"),file,1_000_000_000_000L);integer(d.get("maximum_bundle_members"),1,1_000_000);
        if(limits(d).addressSpaceBytes()<heap*1_048_576L)throw new IOException("Declared process address-space bound is below requested JVM heap; provision explicit capacity for the whole analysis");
    }
    private static void sample(Map<?,?> s)throws IOException {
        keys(s,"sample","bams");String name=text(s.get("sample"));
        if(!name.matches("[A-Za-z0-9_.-]+"))throw new NextflowProcess.Unavailable("Unqualified source sample-name encoding; retain literal IDs and skip, never rename to pass");
        var seen=new HashSet<String>();var rows=list(s.get("bams"));if(rows.isEmpty()||rows.size()>1000)throw new IOException("Require every original BAM library, within declared complete-cohort capacity");
        for(Object item:rows){var row=object(item);keys(row,"bam","index");if(!seen.add(unix(row.get("bam"))))throw new IOException("Repeated original BAM input");unix(row.get("index"));}
    }
    private static void arguments(Map<?,?> d,Set<String> numeric,Set<String> integers)throws IOException {
        var names=new HashSet<>(numeric);names.addAll(integers);
        if(numeric.equals(FILTER_NUMERIC))names.add("threshold-strategy");
        if(!names.containsAll(d.keySet()))throw new NextflowProcess.Unavailable("Unqualified opaque/unsupported Mutect2 argument; skip dependent analysis and preserve the intended request");
        for(var row:d.entrySet()) {
            if(row.getKey().equals("threshold-strategy")) {
                if(!Set.of("CONSTANT","FALSE_DISCOVERY_RATE","OPTIMAL_F_SCORE").contains(row.getValue()))throw new IOException("Explicit original Mutect2 threshold strategy required");
            }else if(integers.contains(row.getKey()))integer(row.getValue(),0,Integer.MAX_VALUE);
            else {double x=CellTypistRequest.number(row.getValue());if(!Double.isFinite(x))throw new IOException("Finite original Mutect2 numeric argument required");
                if(Set.of("minimum-allele-fraction","min-allele-fraction","contamination-estimate","false-discovery-rate","initial-threshold").contains(row.getKey())&&(x<0||x>1))throw new IOException("Original Mutect2 probability/fraction argument outside [0,1]");
                if(row.getKey().equals("f-score-beta")&&x<0)throw new IOException("Nonnegative original F-score beta required");
            }
        }
    }
    static NextflowProcess.Limits limits(Map<?,?> d)throws IOException {return CellTypistRequest.limits(d);}
    static long capacity(Map<?,?> d,String key)throws IOException {return integer(d.get(key),1,1_000_000_000_000L);}
}
