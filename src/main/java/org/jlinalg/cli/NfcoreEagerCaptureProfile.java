/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.workflow.NfcoreEagerCaptureVcf;
import org.jlinalg.workflow.NfcoreEagerSamples;
import org.jlinalg.workflow.NfcoreInputBindings;
import static org.jlinalg.cli.NextflowFiles.*;

/** Exact selected capture source/provider contract; no historical author environment is inferred. */
final class NfcoreEagerCaptureProfile {
    private NfcoreEagerCaptureProfile(){ }
    static final String ENGINE="linux-x86_64-nextflow-21.04.1";
    static final Pin PROGRAM=new Pin(15827714,"4c7c52b0344acbe87ee05d0ae2639d2d905e2f5b5414dc8ad2b97891b79d0bb1");
    static final List<String> OUTPUTS=List.of("fastqc","adapterremoval","mapping","samtools","deduplication","preseq","damageprofiler","qualimap","multiqc","pipeline_info","documentation","genotyping","bcftools");
    static final Set<String> PARAMETERS=Set.of("input","fasta","clip_adapters_list","outdir","custom_config_base","max_cpus","max_memory","max_time","monochrome_logs","run_post_ar_trimming","post_ar_trim_front","post_ar_trim_tail","bam_filter_minreadlength","preserve5p","clip_min_read_quality","run_bam_filtering","bwaalnn","bwaalnl","run_trim_bam","bam_mapping_quality_threshold","run_genotyping","genotyping_tool","genotyping_source","gatk_ug_out_mode");
    record Limits(NfcoreEagerCaptureVcf.Limits vcf,int designRows) { }
    static Limits limits(Object value)throws IOException {
        var m=object(value);keys(m,"maximum_reference_bases","maximum_rows_per_sample","maximum_stats_lines","maximum_samples","maximum_line_characters","maximum_header_lines","maximum_design_rows");
        return new Limits(new NfcoreEagerCaptureVcf.Limits(integer(m.get("maximum_reference_bases"),1,Long.MAX_VALUE),integer(m.get("maximum_rows_per_sample"),1,Long.MAX_VALUE),integer(m.get("maximum_stats_lines"),1,Long.MAX_VALUE),
            (int)integer(m.get("maximum_samples"),1,1_000_000),(int)integer(m.get("maximum_line_characters"),128,16_777_216),(int)integer(m.get("maximum_header_lines"),1,1_000_000)),(int)integer(m.get("maximum_design_rows"),1,1_000_000));
    }
    static void parameters(Map<?,?> p)throws IOException {
        if(!p.keySet().equals(PARAMETERS))throw new NextflowProcess.Unavailable("Unsupported capture parameter family. Declare exactly the selected source-control profile; no omitted QC branch or extra scientific option is inferred");
        for(String name:List.of("run_post_ar_trimming","preserve5p","run_bam_filtering","run_trim_bam","run_genotyping","monochrome_logs"))if(!Boolean.TRUE.equals(p.get(name)))throw new IOException("Required original capture branch/flag differs: "+name);
        for(var item:Map.of("post_ar_trim_front",1,"post_ar_trim_tail",1,"bam_filter_minreadlength",30,"clip_min_read_quality",30,"bwaalnl",32,"bam_mapping_quality_threshold",37).entrySet())
            if(integer(p.get(item.getKey()),0,1_000_000)!=item.getValue())throw new IOException("Selected capture parameter differs: "+item.getKey());
        if(!"ug".equals(p.get("genotyping_tool"))||!"raw".equals(p.get("genotyping_source"))||!"EMIT_ALL_SITES".equals(p.get("gatk_ug_out_mode"))||!NextflowJson.parameters(p.get("bwaalnn")).equals("0.1"))throw new IOException("Require the exact selected UG/raw/all-sites and BWA parameter choices");
    }
    static void provider(Map<?,?> p,boolean accepted)throws IOException {
        if(!accepted)throw new NextflowProcess.Unavailable("GATK3.8 academic noncommercial terms have not been explicitly accepted; licensed genotyping skipped");
        if(!NfcoreEagerCaptureVcf.GATK_VERSION.equals(p.get("literal_version"))||!"academic-noncommercial-research-only".equals(p.get("usage"))||!Boolean.FALSE.equals(p.get("redistribution"))||!Boolean.TRUE.equals(p.get("default_usage_reporting_disclosed_and_accepted")))throw new IOException("Require the exact private academic GATK3.8 provider declaration, redistribution prohibition and disclosed usage-reporting acceptance");
        if(!fingerprint(p.get("jar_pin"),1_000_000_000).equals(PROGRAM))throw new IOException("Private GATK3.8 provider pin differs");
    }
    static String launcher(String jar) {
        return "#!/usr/bin/env bash\nset -euo pipefail\njvm=()\nwhile (($#)) && [[ $1 == -X* ]]; do jvm+=(\"$1\"); shift; done\nexec /opt/conda/envs/nf-core-eager-2.4.4/bin/java \"${jvm[@]}\" -jar "+shell(jar)+" \"$@\"\n";
    }
    static String overlay(String base,NfcoreInputBindings.Layout binding,String bin) {
        return base+"singularity.runOptions = "+groovy("--userns --no-home --pid --env PREPEND_PATH="+bin+" -B "+binding.capturedRoot()+":"+binding.capturedRoot())+"\n";
    }
    private static String shell(String s){return "'"+s.replace("'","'\\''")+"'";}
    private static String groovy(String s){return "'"+s.replace("\\","\\\\").replace("'","\\'")+"'";}
    static List<Map<String,String>> design(String raw,int maximum)throws IOException {
        // This selected controller accepts literal unquoted TSV. It does not pretend to implement splitCsv quoting.
        if(raw.indexOf('"')>=0)throw new NextflowProcess.Unavailable("Quoted TSV requires a separately qualified original splitCsv parser; no metadata or path is repaired");
        var lines=raw.lines().iterator();if(!lines.hasNext()||!lines.next().equals(String.join("\t",NfcoreEagerSamples.COLUMNS)))throw new IOException("Require all eleven original capture sample columns in source order");
        var result=new ArrayList<Map<String,String>>();
        while(lines.hasNext()) {
            String line=lines.next();if(line.isEmpty())throw new IOException("Empty original capture design row");
            if(result.size()>=maximum)throw new IOException("Complete design-row capacity exceeded; no prefix admitted");
            String[] cells=line.split("\t",-1);if(cells.length!=NfcoreEagerSamples.COLUMNS.size())throw new IOException("Incomplete original capture TSV row");
            var row=new LinkedHashMap<String,String>();for(int i=0;i<cells.length;i++){if(cells[i].chars().anyMatch(c->c<32||c==127))throw new IOException("Control character in literal capture metadata");row.put(NfcoreEagerSamples.COLUMNS.get(i),cells[i]);}
            if(!row.get("Sample_Name").matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,127}"))throw new NextflowProcess.Unavailable("Sample ID outside the selected literal output-name profile; retain it unchanged and skip dependent assessment");
            if(!row.get("BAM").equals("NA")||row.get("R1").equals("NA")||row.get("SeqType").equals("PE")&&row.get("R2").equals("NA")||row.get("SeqType").equals("SE")&&!row.get("R2").equals("NA"))throw new NextflowProcess.Unavailable("Selected capture profile requires complete PE FASTQs or one SE FASTQ; no BAM/mate substitution");
            result.add(Collections.unmodifiableMap(row));
        }
        if(result.isEmpty())throw new IOException("Declare the entire nonempty capture cohort");
        NfcoreEagerSamples.inspect(NfcoreEagerSamples.Version.EAGER_244,result,p->true);return List.copyOf(result);
    }
    static Map<?,?> sourceFiles()throws IOException {
        byte[] raw;try(var in=NfcoreEagerCaptureProfile.class.getResourceAsStream("/org/jlinalg/omics/nfcore/nfcore-source-lock.json")){if(in==null)throw new IOException("Missing original nf-core source lock");raw=in.readNBytes(134642);}
        if(raw.length!=134641||!sha(raw).equals("f5ef123c1d212061c202a1b5ef2d9fef62aa3f7cc764834d40c0c94799bf8646"))throw new IOException("Original nf-core source lock differs");
        return object(object(object(object(SimpleJson.parse(utf8(raw))).get("pipelines")).get("eager-2.4.4")).get("files"));
    }
}
