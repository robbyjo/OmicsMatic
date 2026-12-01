/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit complete original scanner request and immutable capture paths. */
final class ClusterBusterData {
    private ClusterBusterData() { }
    static final String OPERATION="ORIGINAL_CLUSTER_BUSTER_COMPLETE_GROUPS";
    static final class Unavailable extends IOException {private static final long serialVersionUID=1L;Unavailable(String message){super(message);}Unavailable(String message,Throwable error){super(message,error);}}
    record Group(String label,Path matrices) { }
    record Bounds(long inputBytes,int sequences,long totalBases,int sequenceBases,int groups,int motifs,int motifWidth,long scanCells,long outputRows,long outputBytes,long memberBytes,int files,int timeout){
        int readCapacity(){return (int)Math.min(memberBytes,Integer.MAX_VALUE-1L);}
        Map<String,Object> process(long seconds){return Map.of("limits",Map.of("maximum_member_bytes",memberBytes,"maximum_output_bytes",outputBytes,"maximum_files",files,"timeout_seconds",seconds));}
    }
    record Request(Path runtime,Path fasta,List<Group> groups,Map<String,Object> options,Bounds bounds) { }
    static Request request(Path file)throws IOException {return request(object(json(file,4_194_304)));}
    static Request request(Map<?,?> value)throws IOException {
        keys(value,"schema_version","operation","runtime","fasta","groups","options","capacities");integer(value.get("schema_version"),1,1);
        if(!OPERATION.equals(value.get("operation")))throw new Unavailable("Unsupported Cluster-Buster operation; no attribution/scanner substitute");
        var b=object(value.get("capacities"));keys(b,"maximum_input_bytes","maximum_sequences","maximum_total_bases","maximum_sequence_bases","maximum_groups","maximum_motifs","maximum_motif_width","maximum_scan_cells","maximum_output_rows","maximum_output_bytes","maximum_member_bytes","maximum_files","timeout_seconds");
        var bounds=new Bounds(n(b,"maximum_input_bytes",1,Long.MAX_VALUE/4),(int)n(b,"maximum_sequences",1,1_000_000),n(b,"maximum_total_bases",1,Long.MAX_VALUE/4),(int)n(b,"maximum_sequence_bases",1,Integer.MAX_VALUE-1L),
            (int)n(b,"maximum_groups",1,1_000_000),(int)n(b,"maximum_motifs",1,1_000_000),(int)n(b,"maximum_motif_width",1,1_000_000),n(b,"maximum_scan_cells",1,Long.MAX_VALUE/4),n(b,"maximum_output_rows",1,Long.MAX_VALUE/4),n(b,"maximum_output_bytes",1,Long.MAX_VALUE/4),n(b,"maximum_member_bytes",1,Long.MAX_VALUE/4),(int)n(b,"maximum_files",1,1_000_000),(int)n(b,"timeout_seconds",1,604800));
        var o=object(value.get("options"));keys(o,"cluster_score","motif_score","expected_gap","local_range","background_padding","mask_lowercase","pseudocount","keep_top","genomic_coordinates","tau","output_format");
        numeric(o.get("cluster_score"),0,Double.MAX_VALUE);numeric(o.get("motif_score"),-Double.MAX_VALUE,Double.MAX_VALUE);numeric(o.get("pseudocount"),0,Float.MAX_VALUE);double tau=numeric(o.get("tau"),0,1);if(tau==1)throw new IOException("Original tau must be <1");
        if(o.get("expected_gap")!=null)numeric(o.get("expected_gap"),0,Double.MAX_VALUE);
        integer(o.get("local_range"),0,Integer.MAX_VALUE);integer(o.get("background_padding"),0,Integer.MAX_VALUE);integer(o.get("keep_top"),0,Integer.MAX_VALUE);integer(o.get("output_format"),0,5);
        if(o.get("genomic_coordinates")!=null)integer(o.get("genomic_coordinates"),0,1);
        if(!(o.get("mask_lowercase") instanceof Boolean))throw new IOException("Explicit original lowercase-mask boolean required");
        var options=new LinkedHashMap<String,Object>();for(var entry:o.entrySet())options.put(text(entry.getKey()),entry.getValue());
        var groups=new ArrayList<Group>();for(Object raw:list(value.get("groups"))){var row=object(raw);keys(row,"label","matrices");groups.add(new Group(text(row.get("label")),path(row.get("matrices"))));}
        if(groups.isEmpty())throw new IOException("Complete nonempty motif-group population required");if(groups.size()>bounds.groups())throw new IOException("Complete motif-group capacity exceeded; no group prefix admitted");
        return new Request(path(value.get("runtime")),path(value.get("fasta")),List.copyOf(groups),Collections.unmodifiableMap(options),bounds);
    }
    private static long n(Map<?,?> row,String key,long min,long max)throws IOException{return integer(row.get(key),min,max);}
    static String token(Object value)throws IOException {
        if(value instanceof NextflowParameters.NumberToken t)return t.text();if(value instanceof Number n)return n.toString();throw new IOException("Explicit numeric original option required");
    }
    static double numeric(Object value,double minimum,double maximum)throws IOException {
        try{double x=Double.parseDouble(token(value));if(!Double.isFinite(x)||x<minimum||x>maximum)throw new NumberFormatException();return x;}
        catch(NumberFormatException e){throw new IOException("Invalid/nonfinite original numeric option",e);}
    }
    static Path path(Object raw)throws IOException {Path p=Path.of(text(raw));if(!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Explicit normalized absolute input paths required");return p;}
    static void copy(Path source,Path target,long maximum)throws IOException {
        if(!Files.isRegularFile(source,LinkOption.NOFOLLOW_LINKS))throw new Unavailable("Missing or unsupported original input: "+source);
        Pin before=pin(source,maximum,()->{});Files.copy(source,target);if(!pin(target,maximum,()->{}).equals(before)||!pin(source,maximum,()->{}).equals(before))throw new IOException("Original input changed during immutable capture: "+source);
    }
    static Map<String,Pin> capture(Request r,Path root)throws IOException {
        if(!Files.isRegularFile(r.fasta(),LinkOption.NOFOLLOW_LINKS))throw new Unavailable("Original sequence input is missing or unsupported: "+r.fasta());
        for(Group g:r.groups())if(!Files.isRegularFile(g.matrices(),LinkOption.NOFOLLOW_LINKS))throw new Unavailable("Original grouped-matrix input is missing or unsupported: "+g.matrices());
        var originals=new LinkedHashMap<Path,Pin>();originals.put(r.fasta(),pin(r.fasta(),r.bounds().memberBytes(),()->{}));for(Group g:r.groups())originals.put(g.matrices(),pin(g.matrices(),r.bounds().memberBytes(),()->{}));
        long total=pin(r.fasta(),r.bounds().memberBytes(),()->{}).bytes();for(Group g:r.groups())total=Math.addExact(total,pin(g.matrices(),r.bounds().memberBytes(),()->{}).bytes());if(total>r.bounds().inputBytes())throw new IOException("Complete input byte capacity exceeded; no prefix admitted");
        Files.createDirectory(root.resolve("inputs"));copy(r.fasta(),root.resolve("inputs/sequences.fa"),r.bounds().memberBytes());
        for(int i=0;i<r.groups().size();i++)copy(r.groups().get(i).matrices(),root.resolve("inputs/group-"+i+".cb"),r.bounds().memberBytes());
        for(var e:originals.entrySet())if(!pin(e.getKey(),r.bounds().memberBytes(),()->{}).equals(e.getValue()))throw new IOException("Original complete input set changed during capture");
        return inputPins(root,r);
    }
    static Map<String,Pin> inputPins(Path root,Request r)throws IOException {
        var value=new TreeMap<String,Pin>();value.put("sequences.fa",pin(root.resolve("inputs/sequences.fa"),r.bounds().memberBytes(),()->{}));
        for(int i=0;i<r.groups().size();i++)value.put("group-"+i+".cb",pin(root.resolve("inputs/group-"+i+".cb"),r.bounds().memberBytes(),()->{}));return value;
    }
    static Request saved(Path root)throws IOException{return request(replayRequest(root,root.resolve("runtime-binding.json")));}
    static Map<String,Object> replayRequest(Path root,Path runtime)throws IOException {
        var saved=object(json(root.resolve("request.json"),4_194_304));var result=new LinkedHashMap<String,Object>();for(var e:saved.entrySet())result.put(text(e.getKey()),e.getValue());
        result.put("runtime",runtime.toString());result.put("fasta",root.resolve("inputs/sequences.fa").toString());var groups=new ArrayList<Object>();int i=0;
        for(Object item:list(saved.get("groups"))){var row=object(item);keys(row,"label","matrices");groups.add(Map.of("label",text(row.get("label")),"matrices",root.resolve("inputs/group-"+(i++)+".cb").toString()));}result.put("groups",groups);return result;
    }
    static List<String> arguments(Request r,int group,Path executable)throws IOException {
        var o=r.options();var args=new ArrayList<String>();args.add(executable.toString());args.add("-v");
        for(String[] pair:new String[][]{{"-c","cluster_score"},{"-m","motif_score"},{"-g","expected_gap"},{"-r","local_range"},{"-b","background_padding"},{"-p","pseudocount"},{"-t","keep_top"},{"-G","genomic_coordinates"},{"-e","tau"},{"-f","output_format"}})
            if(o.get(pair[1])!=null){args.add(pair[0]);args.add(token(o.get(pair[1])));}
        if(Boolean.TRUE.equals(o.get("mask_lowercase")))args.add("-l");args.add("../../../inputs/group-"+group+".cb");args.add("../../../inputs/sequences.fa");return List.copyOf(args);
    }
}
