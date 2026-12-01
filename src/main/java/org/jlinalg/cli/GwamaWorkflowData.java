/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Typed complete original cohort request, immutable input capture and deterministic original argv. */
final class GwamaWorkflowData {
    private GwamaWorkflowData() { }
    static final String OPERATION="GWAMA222_COMPLETE_COHORT";
    static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message){super(message);}Unavailable(String message,Throwable error){super(message,error);}
    }
    record Cohort(String label,Path file,String reader,String sex) { }
    record Bounds(long inputBytes,long decodedBytes,long rows,int markers,int cohorts,int lineBytes,long outputRows,long outputBytes,long memberBytes,int files,int timeout) {
        int readCapacity(){return (int)Math.min(memberBytes,Integer.MAX_VALUE-1L);}
        Map<String,Object> process(){return Map.of("limits",Map.of("maximum_member_bytes",memberBytes,"maximum_output_bytes",outputBytes,"maximum_files",files,"timeout_seconds",timeout));}
    }
    record Request(Path runtime,List<Cohort> cohorts,Path markerMap,Map<String,Object> options,String diagnostics,Bounds bounds) { }
    static final Map<String,String> ALIASES=Map.ofEntries(Map.entry("marker","MARKERNAME"),Map.entry("ea","EA"),Map.entry("nea","NEA"),
        Map.entry("strand","STRAND"),Map.entry("eaf","EAF"),Map.entry("n","N"),Map.entry("beta","BETA"),Map.entry("se","SE"),
        Map.entry("or","OR"),Map.entry("or_95l","OR_95L"),Map.entry("or_95u","OR_95U"));
    static final List<String> FLAGS=List.of("quantitative","random_effect","input_genomic_control","output_genomic_control","sex_analysis","no_alleles","indel_alleles");

    static Request request(Path file)throws IOException{return request(object(json(file,4_194_304)));}
    static Request request(Map<?,?> value)throws IOException {
        keys(value,"schema_version","operation","edition","runtime","cohorts","marker_map","options","diagnostic_policy","capacities");integer(value.get("schema_version"),1,1);
        if(!OPERATION.equals(value.get("operation"))||!"2.2.2".equals(value.get("edition")))throw new Unavailable("Unsupported GWAMA operation/edition; authentic historical2.1 is unresolved. The2.2.2 source's stale2.1 log label is not a historical runtime; no substitution performed");
        var caps=object(value.get("capacities"));keys(caps,"maximum_input_bytes","maximum_decoded_bytes","maximum_input_rows","maximum_markers","maximum_cohorts","maximum_line_bytes","maximum_output_rows","maximum_output_bytes","maximum_member_bytes","maximum_files","timeout_seconds");
        var b=new Bounds(n(caps,"maximum_input_bytes",1,Long.MAX_VALUE/4),n(caps,"maximum_decoded_bytes",1,Long.MAX_VALUE/4),n(caps,"maximum_input_rows",1,250_000_000),
            (int)n(caps,"maximum_markers",1,Integer.MAX_VALUE-1L),(int)n(caps,"maximum_cohorts",1,100000),(int)n(caps,"maximum_line_bytes",1,16_777_216),
            n(caps,"maximum_output_rows",1,Long.MAX_VALUE/4),n(caps,"maximum_output_bytes",1,Long.MAX_VALUE/4),n(caps,"maximum_member_bytes",1,Long.MAX_VALUE/4),
            (int)n(caps,"maximum_files",1,1_000_000),(int)n(caps,"timeout_seconds",1,604800));
        var raw=object(value.get("options"));keys(raw,"quantitative","random_effect","input_genomic_control","output_genomic_control","sex_analysis","no_alleles","indel_alleles","direction_p_threshold","column_aliases","filters");
        var options=new LinkedHashMap<String,Object>();for(var e:raw.entrySet())options.put(text(e.getKey()),e.getValue());
        for(String flag:FLAGS)if(!(options.get(flag) instanceof Boolean))throw new IOException("Explicit GWAMA boolean required: "+flag);
        double threshold=numeric(options.get("direction_p_threshold"));if(threshold<=0||threshold>1)throw new IOException("GWAMA direction threshold must be >0 and <=1; source silently ignores other values, which this workflow refuses");
        var aliases=object(options.get("column_aliases"));
        for(var e:aliases.entrySet()){
            if(!ALIASES.containsKey(text(e.getKey())))throw new Unavailable("Unsupported original GWAMA column-alias option: "+e.getKey());
            for(Object name:list(e.getValue()))tokenText(name);
        }
        for(Object f:list(options.get("filters"))){var filter=object(f);keys(filter,"column","operator","value");tokenText(filter.get("column"));
            if(!Set.of("==","!=",">",">=","<","<=").contains(text(filter.get("operator"))))throw new IOException("Unknown original GWAMA exclusion operator");
            if(numeric(filter.get("value"))==-9999)throw new IOException("Original GWAMA reserves filter threshold -9999 as invalid");}
        if(Boolean.TRUE.equals(options.get("input_genomic_control"))&&!list(options.get("filters")).isEmpty())
            throw new Unavailable("Original GWAMA input-GC filter scan uses an uninitialized loop index; the combined source profile has no qualified numerical contract. Supply already explicitly filtered complete inputs or keep this dependent analysis skipped; no flags were disabled or source patched");
        String diagnostics=text(value.get("diagnostic_policy"));if(!Set.of("reject-source-errors","retain-source-decisions").contains(diagnostics))throw new IOException("Choose an explicit source diagnostic policy");
        var cohorts=new ArrayList<Cohort>();
        for(Object entry:list(value.get("cohorts"))){var c=object(entry);keys(c,"label","file","reader","sex");String reader=text(c.get("reader"));
            if(!Set.of("plain","gz").contains(reader))throw new Unavailable("Original GWAMA reader must be explicit plain or gz; no conversion or decompression handoff is substituted");
            String sex=c.get("sex")==null?null:text(c.get("sex"));if(sex!=null&&!Set.of("M","F").contains(sex))throw new IOException("Literal original sex code must be M, F or null");
            if(Boolean.TRUE.equals(options.get("sex_analysis"))&&sex==null)throw new IOException("Original sex analysis requires an explicit M/F code for every input cohort");
            cohorts.add(new Cohort(text(c.get("label")),path(c.get("file")),reader,sex));
        }
        if(cohorts.isEmpty())throw new IOException("A complete nonempty study cohort is required");if(cohorts.size()>b.cohorts())throw new IOException("Complete cohort population capacity exceeded; no study prefix admitted");
        return new Request(path(value.get("runtime")),List.copyOf(cohorts),value.get("marker_map")==null?null:path(value.get("marker_map")),Collections.unmodifiableMap(options),diagnostics,b);
    }
    static boolean flag(Request r,String name){return Boolean.TRUE.equals(r.options().get(name));}
    private static long n(Map<?,?> value,String key,long low,long high)throws IOException{return integer(value.get(key),low,high);}
    static String token(Object value)throws IOException {
        if(value instanceof NextflowParameters.NumberToken t)return t.text();if(value instanceof Number n)return n.toString();throw new IOException("Explicit numeric GWAMA option required");
    }
    static double numeric(Object value)throws IOException {
        try{double d=Double.parseDouble(token(value));if(!Double.isFinite(d))throw new NumberFormatException();return d;}
        catch(NumberFormatException error){throw new IOException("Invalid/nonfinite GWAMA numeric option",error);}
    }
    static String tokenText(Object value)throws IOException {
        String s=text(value);if(s.isEmpty()||s.length()>4096||s.chars().anyMatch(c->c<=32||c>=127))throw new Unavailable("GWAMA source option names require printable ASCII tokens; no rewriting performed");return s;
    }
    static Path path(Object value)throws IOException {Path p=Path.of(text(value));if(!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Explicit normalized absolute GWAMA paths required");return p;}
    static void copy(Path source,Path target,long max)throws IOException {
        if(!Files.isRegularFile(source,LinkOption.NOFOLLOW_LINKS))throw new Unavailable("Required original input/runtime metadata is missing or unsupported: "+source);
        Pin before=pin(source,max,()->{});Files.copy(source,target);
        if(!before.equals(pin(source,max,()->{}))||!before.equals(pin(target,max,()->{})))throw new IOException("GWAMA input changed during immutable capture");
    }
    static String name(int index,Cohort c){return "cohort-"+index+(c.reader().equals("gz")?".gz":".txt");}
    static Map<String,Pin> capture(Request r,Path root)throws IOException {
        var originals=new LinkedHashMap<Path,Pin>();long sum=0;
        for(Cohort c:r.cohorts()){
            if(!Files.isRegularFile(c.file(),LinkOption.NOFOLLOW_LINKS))throw new Unavailable("GWAMA study input is missing or unsupported: "+c.file());
            Pin p=pin(c.file(),r.bounds().memberBytes(),()->{});sum=Math.addExact(sum,p.bytes());originals.put(c.file(),p);
        }
        if(r.markerMap()!=null){if(!Files.isRegularFile(r.markerMap(),LinkOption.NOFOLLOW_LINKS))throw new Unavailable("GWAMA marker map is missing");Pin p=pin(r.markerMap(),r.bounds().memberBytes(),()->{});sum=Math.addExact(sum,p.bytes());originals.put(r.markerMap(),p);}
        if(sum>r.bounds().inputBytes())throw new IOException("Complete GWAMA input byte capacity exceeded");
        Files.createDirectory(root.resolve("inputs"));
        for(int i=0;i<r.cohorts().size();i++)copy(r.cohorts().get(i).file(),root.resolve("inputs/"+name(i,r.cohorts().get(i))),r.bounds().memberBytes());
        if(r.markerMap()!=null)copy(r.markerMap(),root.resolve("inputs/marker.map"),r.bounds().memberBytes());
        StringBuilder list=new StringBuilder();for(int i=0;i<r.cohorts().size();i++){list.append("../../inputs/").append(name(i,r.cohorts().get(i)));if(flag(r,"sex_analysis"))list.append(' ').append(r.cohorts().get(i).sex());list.append('\n');}
        Files.writeString(root.resolve("inputs/studies.txt"),list.toString(),java.nio.charset.StandardCharsets.US_ASCII,StandardOpenOption.CREATE_NEW);
        for(var e:originals.entrySet())if(!e.getValue().equals(pin(e.getKey(),r.bounds().memberBytes(),()->{})))throw new IOException("Complete original study/map input set changed during capture");
        return inputPins(root,r);
    }
    static Map<String,Pin> inputPins(Path root,Request r)throws IOException {
        var result=new TreeMap<String,Pin>();for(int i=0;i<r.cohorts().size();i++)result.put(name(i,r.cohorts().get(i)),pin(root.resolve("inputs/"+name(i,r.cohorts().get(i))),r.bounds().memberBytes(),()->{}));
        if(r.markerMap()!=null)result.put("marker.map",pin(root.resolve("inputs/marker.map"),r.bounds().memberBytes(),()->{}));result.put("studies.txt",pin(root.resolve("inputs/studies.txt"),r.bounds().memberBytes(),()->{}));return result;
    }
    static Request saved(Path root)throws IOException{return request(replayRequest(root,root.resolve("runtime-binding.json")));}
    static Map<String,Object> replayRequest(Path root,Path runtime)throws IOException {
        var original=object(json(root.resolve("request.json"),4_194_304));var result=new LinkedHashMap<String,Object>();for(var e:original.entrySet())result.put(text(e.getKey()),e.getValue());
        result.put("runtime",runtime.toString());var cohorts=new ArrayList<Object>();int i=0;
        for(Object entry:list(original.get("cohorts"))){var c=object(entry);var next=new LinkedHashMap<String,Object>();for(var e:c.entrySet())next.put(text(e.getKey()),e.getValue());
            next.put("file",root.resolve("inputs/"+"cohort-"+(i++)+(text(c.get("reader")).equals("gz")?".gz":".txt")).toString());cohorts.add(next);}
        result.put("cohorts",cohorts);if(original.get("marker_map")!=null)result.put("marker_map",root.resolve("inputs/marker.map").toString());return result;
    }
    static List<String> arguments(Request r,Path executable)throws IOException {
        var a=new ArrayList<String>();a.add(executable.toString());a.addAll(List.of("-i","../../inputs/studies.txt","-o","original"));
        String[] flags={"-qt","-r","-gc","-gco","--sex","--no_alleles","--indel_alleles"};
        for(int i=0;i<FLAGS.size();i++)if(flag(r,FLAGS.get(i)))a.add(flags[i]);
        a.addAll(List.of("-t",token(r.options().get("direction_p_threshold"))));
        for(var e:new TreeMap<>(object(r.options().get("column_aliases"))).entrySet())for(Object alias:list(e.getValue()))a.addAll(List.of("--name_"+text(e.getKey()),text(alias)));
        for(Object raw:list(r.options().get("filters"))){var f=object(raw);a.addAll(List.of("--filter",text(f.get("column")),text(f.get("operator")),token(f.get("value"))));}
        if(r.markerMap()!=null)a.addAll(List.of("-m","../../inputs/marker.map"));return List.copyOf(a);
    }
}
