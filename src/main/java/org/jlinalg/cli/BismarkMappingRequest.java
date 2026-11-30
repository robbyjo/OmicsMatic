/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Literal complete sample/replicate cohorts for original Bismark execution. */
final class BismarkMappingRequest {
    private BismarkMappingRequest() { }
    enum Layout { PAIRED_DIRECTIONAL, SINGLE_DIRECTIONAL, SINGLE_PBAT;
        boolean paired(){return this==PAIRED_DIRECTIONAL;}
    }
    record Lane(Path first,Path second) { }
    record Sample(String id,String cellType,Layout layout,List<Lane> lanes) {
        Sample {lanes=List.copyOf(lanes);}
    }
    record Group(String id,String cellType,List<Integer> samples,boolean paired) {
        Group {samples=List.copyOf(samples);}
    }
    record Limits(long cohortWallMillis,int maximumSamples,int maximumLanes,int maximumGroups,
            long readsPerLane,long reportRows,long fileBytes,long inputBytes,long contigBases,
            int recordCharacters,NextflowProcess.Limits process) { }
    record Request(Path runtime,String bismark,String aligner,Path reference,List<Sample> samples,
            List<Group> groups,String contexts,Limits limits) {
        Request {samples=List.copyOf(samples);groups=List.copyOf(groups);}
    }
    static Path path(Object value)throws IOException {
        Path path=Path.of(text(value));if(!path.isAbsolute()||!path.normalize().equals(path))throw new IOException("Require absolute normalized input paths");return path;
    }
    static String label(Object value)throws IOException {
        String text=text(value);if(text.isBlank()||text.length()>1024||text.chars().anyMatch(Character::isISOControl))throw new IOException("Require an explicit nonblank label without control characters");return text;
    }
    static NextflowProcess.Limits process(Object value)throws IOException {
        var p=object(value);keys(p,"wall_ms","address_space_bytes","cpu_seconds","file_bytes","open_files","workspace_bytes","file_count","processes","threads","sampled_rss_bytes","monitor_ms");
        try{return new NextflowProcess.Limits(integer(p.get("wall_ms"),1,604800000),integer(p.get("address_space_bytes"),16777216,1099511627776L),integer(p.get("cpu_seconds"),1,604800),integer(p.get("file_bytes"),1,1000000000000L),(int)integer(p.get("open_files"),8,1048576),integer(p.get("workspace_bytes"),1,1000000000000L),(int)integer(p.get("file_count"),4,1000000),(int)integer(p.get("processes"),1,4096),(int)integer(p.get("threads"),1,1048576),integer(p.get("sampled_rss_bytes"),1,1099511627776L),(int)integer(p.get("monitor_ms"),1,1000));}
        catch(IllegalArgumentException invalid){throw new IOException("Invalid declared original Bismark process capacities",invalid);}
    }
    static Request parse(Map<?,?> value)throws IOException {
        keys(value,"schema_version","runtime_binding","bismark_release_tag","aligner_profile","reference_fasta","samples","groups","contexts","deduplication","limits");integer(value.get("schema_version"),1,1);
        String bismark=text(value.get("bismark_release_tag"));BismarkToolsCli.release(bismark);String aligner=text(value.get("aligner_profile"));
        if(!Set.of("bowtie2-2.4.1","bowtie2-2.3.0","bowtie-1.3.1").contains(aligner))throw new IOException("Require an exact declared Bismark aligner profile");
        if(bismark.equals("0.16.2")!=aligner.equals("bowtie2-2.4.1"))throw new NextflowProcess.Unavailable("This exact Bismark/aligner coupling is not qualified; select0.16.2/Bowtie2.4.1 or an explicit0.20 tag with Bowtie2.3.0/Bowtie1.3.1");
        if(!text(value.get("deduplication")).equals("BISMARK_PER_SAMPLE_BEFORE_GROUPS"))throw new IOException("This workflow requires original Bismark deduplication per sample before explicit replicate grouping");
        String contexts=text(value.get("contexts"));if(!Set.of("CG_ONLY","ALL_CX").contains(contexts))throw new IOException("Require explicit CG_ONLY or ALL_CX output population");
        var l=object(value.get("limits"));keys(l,"cohort_wall_ms","maximum_samples","maximum_lanes","maximum_groups","reads_per_lane","report_rows","file_bytes","total_input_bytes","contig_bases","record_characters","process");
        var limits=new Limits(integer(l.get("cohort_wall_ms"),1,604800000),(int)integer(l.get("maximum_samples"),1,10000),(int)integer(l.get("maximum_lanes"),1,100000),(int)integer(l.get("maximum_groups"),1,10000),integer(l.get("reads_per_lane"),0,Long.MAX_VALUE),integer(l.get("report_rows"),0,Long.MAX_VALUE),integer(l.get("file_bytes"),1,1000000000000L),integer(l.get("total_input_bytes"),1,1000000000000L),integer(l.get("contig_bases"),1,Integer.MAX_VALUE),(int)integer(l.get("record_characters"),1,100000000),process(l.get("process")));
        var samples=new ArrayList<Sample>();var identifiers=new LinkedHashMap<String,Integer>();int lanes=0;
        for(Object item:list(value.get("samples"))) {
            if(samples.size()==limits.maximumSamples)throw new IOException("Whole sample cohort exceeds declared capacity");
            var row=object(item);keys(row,"id","cell_type","layout","lanes");String id=label(row.get("id"));if(identifiers.putIfAbsent(id,samples.size())!=null)throw new IOException("Duplicate exact biological sample ID");
            Layout layout;try{layout=Layout.valueOf(text(row.get("layout")));}catch(IllegalArgumentException invalid){throw new IOException("Unsupported mapping layout; do not substitute ordinary WGBS for YAP one/two-pass modes",invalid);}
            var units=new ArrayList<Lane>();
            for(Object unit:list(row.get("lanes"))) {
                if(++lanes>limits.maximumLanes)throw new IOException("Whole lane cohort exceeds declared capacity");
                var lane=object(unit);keys(lane,"read1","read2");Path second=lane.get("read2")==null?null:path(lane.get("read2"));
                if(layout.paired()!=(second!=null))throw new IOException("Paired layout requires two original mates; single-end layout requires explicit read2:null");units.add(new Lane(path(lane.get("read1")),second));
            }
            if(units.isEmpty())throw new IOException("Every sample needs its complete declared nonempty lane list");samples.add(new Sample(id,label(row.get("cell_type")),layout,units));
        }
        if(samples.isEmpty())throw new IOException("An empty sample list is not a complete cohort");
        var groups=new ArrayList<Group>();var groupIds=new HashSet<String>();var assigned=new HashSet<Integer>();
        for(Object item:list(value.get("groups"))) {
            if(groups.size()==limits.maximumGroups)throw new IOException("Whole replicate-group cohort exceeds declared capacity");
            var row=object(item);keys(row,"id","cell_type","sample_ids","header_policy");String id=label(row.get("id")),cellType=label(row.get("cell_type"));
            if(!groupIds.add(id)||!text(row.get("header_policy")).equals("FIRST_HEADER_WITH_IDENTICAL_SQ_RG"))throw new IOException("Require unique group IDs and explicit FIRST_HEADER_WITH_IDENTICAL_SQ_RG policy");
            var members=new ArrayList<Integer>();Boolean paired=null;
            for(Object member:list(row.get("sample_ids"))) {
                Integer index=identifiers.get(text(member));if(index==null||!assigned.add(index))throw new IOException("Unknown or multiply assigned sample in complete replicate partition");Sample sample=samples.get(index);
                if(!sample.cellType.equals(cellType)||paired!=null&&paired!=sample.layout.paired())throw new IOException("Explicit replicate group mixes cell types or paired/single extraction layouts");paired=sample.layout.paired();members.add(index);
            }
            if(members.isEmpty())throw new IOException("Empty replicate group");groups.add(new Group(id,cellType,members,Boolean.TRUE.equals(paired)));
        }
        if(groups.isEmpty()||assigned.size()!=samples.size())throw new IOException("Replicate groups must partition every declared sample exactly once; no omitted input cohort");
        return new Request(path(value.get("runtime_binding")),bismark,aligner,path(value.get("reference_fasta")),samples,groups,contexts,limits);
    }
}
