/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete explicit common-reference pair cohort; no implicit merge or opaque science flags. */
final class Strelka2Request {
    private Strelka2Request() { }
    static Map<?,?> read(Path path)throws IOException {var d=object(json(path,16_777_216));validate(d);return d;}
    static String unix(Object value)throws IOException {
        String s=text(value);if(!s.startsWith("/")||s.endsWith("/")||s.indexOf('\\')>=0||s.chars().anyMatch(c->c<32||c==127))throw new IOException("Canonical absolute Linux Strelka path required");
        for(String part:s.substring(1).split("/",-1))if(part.isEmpty()||part.equals(".")||part.equals(".."))throw new IOException("Noncanonical original Strelka input path");return s;
    }
    static void validate(Map<?,?> d)throws IOException {
        keys(d,"schema_version","edition","runtime_binding","reference","pairs","assay","call_regions","indel_candidates","forced_genotypes","disable_evs","jobs","run_memory_gib","call_memory_mib","maximum_pairs","maximum_alignment_records","maximum_reference_contig_bases","maximum_variant_records","maximum_interval_records","maximum_file_bytes","maximum_bundle_bytes","maximum_bundle_members","process_limits");
        integer(d.get("schema_version"),1,1);if(!"2.9.10".equals(d.get("edition")))throw new NextflowProcess.Unavailable("Exact requested Strelka edition is unqualified; never substitute another historical edition");
        unix(d.get("runtime_binding"));var reference=object(d.get("reference"));keys(reference,"fasta","fai");for(Object p:reference.values())unix(p);
        if(!Set.of("WHOLE_GENOME","TARGETED").contains(d.get("assay")))throw new NextflowProcess.Unavailable("Explicit original whole-genome or targeted Strelka profile required");
        if(!(d.get("disable_evs")instanceof Boolean))throw new IOException("Explicit original empirical-scoring choice required");
        long maxPairs=integer(d.get("maximum_pairs"),1,100000);var pairs=list(d.get("pairs"));if(pairs.isEmpty()||pairs.size()>maxPairs)throw new IOException("Complete declared pair cohort exceeds capacity or is empty; no prefix admitted");
        var ids=new HashSet<String>();
        for(Object item:pairs) {
            var pair=object(item);keys(pair,"id","relationship","normal","tumor");if(!ids.add(text(pair.get("id"))))throw new IOException("Repeated literal original pair ID");
            if(!Set.of("MATCHED_NORMAL","SHARED_CONTROL").contains(pair.get("relationship")))throw new NextflowProcess.Unavailable("Declare matched-normal or shared-control biological role explicitly; no relationship inferred");
            sample(object(pair.get("normal")));sample(object(pair.get("tumor")));var n=object(pair.get("normal"));var t=object(pair.get("tumor"));
            if(n.get("alignment").equals(t.get("alignment")))throw new IOException("Declare distinct original tumor/control alignment files; no file reused in both roles of the same pair");
        }
        if(d.get("call_regions")!=null){var row=object(d.get("call_regions"));keys(row,"bed","index");unix(row.get("bed"));unix(row.get("index"));}
        for(String field:List.of("indel_candidates","forced_genotypes")) {
            var seen=new HashSet<String>();for(Object item:list(d.get(field))) {
                var row=object(item);keys(row,"vcf","index");String p=unix(row.get("vcf"));unix(row.get("index"));
                if(!p.endsWith(".vcf.gz"))throw new NextflowProcess.Unavailable("Original candidate/forced VCF must be complete BGZF .vcf.gz with original Tabix index; conversion is a separate explicit workflow");
                if(!seen.add(p))throw new IOException("Repeated original candidate/forced resource");
            }
        }
        integer(d.get("maximum_alignment_records"),1,1_000_000_000_000L);integer(d.get("maximum_reference_contig_bases"),1,Integer.MAX_VALUE);
        integer(d.get("maximum_variant_records"),1,1_000_000_000_000L);integer(d.get("maximum_interval_records"),1,1_000_000_000_000L);
        long bytes=integer(d.get("maximum_file_bytes"),1,1_000_000_000_000L);integer(d.get("maximum_bundle_bytes"),bytes,1_000_000_000_000L);integer(d.get("maximum_bundle_members"),1,1_000_000);
        long jobs=integer(d.get("jobs"),1,1024),memory=integer(d.get("run_memory_gib"),1,1048576),callMemory=integer(d.get("call_memory_mib"),64,1048576);
        if(callMemory>memory*1024L)throw new IOException("Explicit original per-call memory exceeds declared workflow memory; provision whole jobs without silent changes");
        var limits=limits(d);if(limits.addressSpaceBytes()<memory*1073741824L||limits.processes()<jobs||limits.threads()<jobs)throw new IOException("Declared original process capacity is below explicit workflow memory/jobs");
    }
    private static void sample(Map<?,?> s)throws IOException {
        keys(s,"sample","format","alignment","index");text(s.get("sample"));unix(s.get("alignment"));unix(s.get("index"));
        if(!Set.of("BAM","CRAM").contains(s.get("format")))throw new NextflowProcess.Unavailable("Original Strelka somatic profile requires explicit BAM or CRAM; no implicit conversion or library merge");
    }
    static NextflowProcess.Limits limits(Map<?,?> d)throws IOException {
        var x=object(d.get("process_limits"));keys(x,"wall_millis","address_space_bytes","cpu_seconds","file_bytes","open_files","workspace_bytes","file_count","processes","threads","sampled_rss_bytes","monitor_millis");
        return new NextflowProcess.Limits(integer(x.get("wall_millis"),1,604800000),integer(x.get("address_space_bytes"),16777216,1099511627776L),integer(x.get("cpu_seconds"),1,604800),integer(x.get("file_bytes"),1,1000000000000L),
                (int)integer(x.get("open_files"),8,1048576),integer(x.get("workspace_bytes"),1,1000000000000L),(int)integer(x.get("file_count"),4,1000000),(int)integer(x.get("processes"),1,4096),(int)integer(x.get("threads"),1,1048576),integer(x.get("sampled_rss_bytes"),1,1099511627776L),(int)integer(x.get("monitor_millis"),1,1000));
    }
    static long capacity(Map<?,?> d,String name)throws IOException {return integer(d.get(name),1,1_000_000_000_000L);}
}
