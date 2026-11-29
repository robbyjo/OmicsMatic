/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Closed original-version DNA index/alignment requests; optional source settings remain explicit. */
final class BwaMem2Request {
    private BwaMem2Request() { }
    record Artifact(String file,Pin pin) {Map<String,Object> map(){return Map.of("file",file,"bytes",pin.bytes(),"sha256",pin.sha256());}}
    record Alignment(String group,String sample,String library,boolean softClip,boolean shorterSecondary,Integer seedLength,Integer minimumScore,List<String> insertSize) {
        Alignment {if(insertSize!=null)insertSize=List.copyOf(insertSize);}
        BwaMem2SamAudit.Settings audit(){return new BwaMem2SamAudit.Settings(group,sample,library,softClip);}
        String readGroup(){return "@RG\\tID:"+group+"\\tSM:"+sample+"\\tPL:ILLUMINA"+(library==null?"":"\\tLB:"+library);}
    }
    record Capacity(long fileBytes,long decodedBytes,int lineBytes,long referenceBases,int contigs,int ambiguityRuns,int readBases,long reads,long readTotalBases,long samRecords,long bundleBytes,int bundleMembers) {
        BwaMem2Reference.Limits reference(){return new BwaMem2Reference.Limits(fileBytes,decodedBytes,lineBytes,referenceBases,contigs,ambiguityRuns);}
        BwaMem2Fastq.Limits input(){return new BwaMem2Fastq.Limits(fileBytes,decodedBytes,lineBytes,readBases,reads,readTotalBases);}
        BwaMem2SamAudit.Limits sam(){return new BwaMem2SamAudit.Limits(fileBytes,decodedBytes,lineBytes,samRecords);}
    }
    record Request(String mode,String release,String runtime,Artifact reference,Artifact index,Artifact read1,Artifact read2,int threads,Alignment alignment,Capacity capacity,NextflowProcess.Limits process,Map<?,?> original) { }
    static Request read(Path file)throws IOException {return parse(object(NextflowParameters.parse(utf8(bytes(file,4194304)),4194304,100000)));}
    static Request parse(Map<?,?> p)throws IOException {
        keys(p,"schema_version","mode","release","runtime_root","reference","index","read1","read2","threads","alignment","capacities","process_limits");integer(p.get("schema_version"),1,1);
        String mode=text(p.get("mode")),release=text(p.get("release"));if(!Set.of("INDEX","ALIGN").contains(mode))throw new IOException("BWA-MEM2 mode must explicitly select INDEX or ALIGN");BwaMem2Runtime.version(release);
        var c=object(p.get("capacities"));keys(c,"file_bytes","decoded_bytes","line_bytes","reference_bases","reference_contigs","reference_ambiguity_runs","read_bases","reads","read_total_bases","sam_records","bundle_bytes","bundle_members");
        var capacity=new Capacity(integer(c.get("file_bytes"),1,1000000000000L),integer(c.get("decoded_bytes"),1,16000000000000L),(int)integer(c.get("line_bytes"),1,Integer.MAX_VALUE-8),integer(c.get("reference_bases"),1,0x7fffffffffL),(int)integer(c.get("reference_contigs"),1,1000000),(int)integer(c.get("reference_ambiguity_runs"),1,100000000),(int)integer(c.get("read_bases"),1,Integer.MAX_VALUE-8),integer(c.get("reads"),1,1000000000000L),integer(c.get("read_total_bases"),1,16000000000000L),integer(c.get("sam_records"),1,1000000000000L),integer(c.get("bundle_bytes"),1,1000000000000L),(int)integer(c.get("bundle_members"),1,1000000));
        Artifact reference=artifact(p.get("reference"),capacity.fileBytes()),index=artifact(p.get("index"),capacity.fileBytes()),one=artifact(p.get("read1"),capacity.fileBytes()),two=artifact(p.get("read2"),capacity.fileBytes());Alignment alignment=null;
        if(mode.equals("INDEX")){if(reference==null||index!=null||one!=null||two!=null||p.get("alignment")!=null)throw new IOException("INDEX requires the complete reference only; alignment/index/read settings must be null");}
        else {
            if(reference!=null||index==null||one==null||p.get("alignment")==null)throw new IOException("ALIGN requires an explicitly trusted complete index manifest, read1 and typed alignment settings; reference must be null");
            var a=object(p.get("alignment"));keys(a,"read_group","sample","library","soft_clip_supplementary","mark_shorter_split_secondary","seed_length","minimum_score","insert_size");
            List<String> insert=null;
            if(a.get("insert_size")!=null){if(two==null)throw new IOException("Explicit insert-size parameters require both complete mate files");insert=new ArrayList<>();for(Object item:list(a.get("insert_size"))){String token=text(item);if(!token.matches("[+]?(?:0|[1-9][0-9]*)(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")||token.length()>128)throw new IOException("Insert-size parameters must preserve finite explicit decimal source tokens");BigDecimal number;try{number=new BigDecimal(token);}catch(NumberFormatException invalid){throw new IOException("Invalid finite insert-size source token",invalid);}if(number.signum()<0||number.compareTo(new BigDecimal("1000000000"))>0)throw new IOException("Insert-size source token outside explicit range");insert.add(token);}if(insert.size()!=4||new BigDecimal(insert.get(0)).signum()==0||new BigDecimal(insert.get(2)).compareTo(new BigDecimal(insert.get(3)))<0)throw new IOException("Declare mean, standard deviation, maximum and minimum insert sizes in that original order");}
            alignment=new Alignment(label(a.get("read_group"),255),label(a.get("sample"),100000),a.get("library")==null?null:label(a.get("library"),100000),bool(a.get("soft_clip_supplementary")),bool(a.get("mark_shorter_split_secondary")),optionalInteger(a.get("seed_length"),1,Integer.MAX_VALUE),optionalInteger(a.get("minimum_score"),0,Integer.MAX_VALUE),insert);
        }
        return new Request(mode,release,path(p.get("runtime_root")),reference,index,one,two,(int)integer(p.get("threads"),1,4096),alignment,capacity,process(p.get("process_limits")),p);
    }
    static Artifact artifact(Object value,long maximum)throws IOException {if(value==null)return null;var row=object(value);keys(row,"file","bytes","sha256");return new Artifact(path(row.get("file")),fingerprint(row,maximum));}
    static String path(Object value)throws IOException {String path=text(value);NextflowParameters.unicode(path);if(!path.startsWith("/")||path.contains("//")||path.indexOf('\\')>=0||path.chars().anyMatch(c->c<32||c==127)||path.length()>1&&path.endsWith("/"))throw new IOException("Declare an exact canonical absolute Linux path; no path/assembly inference");for(String segment:path.split("/"))if(segment.equals(".")||segment.equals(".."))throw new IOException("Canonical absolute Linux path required");return path;}
    private static String label(Object value,int bytes)throws IOException {String text=text(value);NextflowParameters.unicode(text);if(text.isEmpty()||text.getBytes(StandardCharsets.UTF_8).length>bytes||text.chars().anyMatch(c->c<32||c==127||c=='\\'))throw new IOException("Original read-group/sample/library value exceeds the source field capacity or cannot be transported literally through -R; no metadata renamed or repaired");return text;}
    private static boolean bool(Object value)throws IOException {if(!(value instanceof Boolean b))throw new IOException("Explicit boolean source option required");return b;}
    private static Integer optionalInteger(Object value,int min,int max)throws IOException{return value==null?null:(int)integer(value,min,max);}
    static NextflowProcess.Limits process(Object value)throws IOException {
        var p=object(value);keys(p,"wall_millis","address_space_bytes","cpu_seconds","file_bytes","open_files","workspace_bytes","file_count","processes","threads","sampled_rss_bytes","monitor_millis");
        try{return new NextflowProcess.Limits(integer(p.get("wall_millis"),1,604800000),integer(p.get("address_space_bytes"),16777216,1099511627776L),integer(p.get("cpu_seconds"),1,604800),integer(p.get("file_bytes"),1,1000000000000L),(int)integer(p.get("open_files"),8,1048576),integer(p.get("workspace_bytes"),1,1000000000000L),(int)integer(p.get("file_count"),4,1000000),(int)integer(p.get("processes"),1,4096),(int)integer(p.get("threads"),1,1048576),integer(p.get("sampled_rss_bytes"),1,1099511627776L),(int)integer(p.get("monitor_millis"),1,1000));}catch(IllegalArgumentException invalid){throw new IOException("Invalid explicit BWA-MEM2 process capacities",invalid);}
    }
}
