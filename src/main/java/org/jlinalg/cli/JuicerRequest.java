/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Typed full CPU request. No arbitrary shell/options, stage restart or read/reference subset. */
final class JuicerRequest {
    private JuicerRequest(){ }
    enum Mode { FASTQ_TO_RAW_BP_MAPS, FASTQ_TO_NORMALIZED_BP_MAPS }
    record Library(String prefix,String suffix,Path first,Path second){ }
    record Request(Path binding,Path fasta,Path sizes,String genome,String enzyme,int threads,boolean exact,Mode mode,
                   List<Library> libraries,HicProRequest.Capacity capacity,NextflowProcess.Limits process,Map<?,?> raw){
        Request{libraries=List.copyOf(libraries);}
    }
    static Map<?,?> raw(Path path)throws IOException{return object(NextflowParameters.parse(utf8(bytes(path,4194304)),4194304,100000));}
    static Request read(Path file)throws IOException{return parse(raw(file));}
    static Request portable(Path file,Path saved)throws IOException {
        var original=raw(file);var transformed=new LinkedHashMap<Object,Object>(original);
        unix(text(original.get("runtime_binding")));transformed.put("runtime_binding",saved.resolve("runtime-binding.json").toString());
        var ref=new LinkedHashMap<Object,Object>(object(original.get("reference")));
        for(String key:List.of("fasta","chrom_sizes")){String value=text(ref.get(key));unix(value);ref.put(key,saved.resolve("inputs/"+(key.equals("fasta")?"fasta/":"sizes/")+basename(value)).toString());}transformed.put("reference",ref);
        var libraries=new ArrayList<Map<Object,Object>>();for(Object raw:list(original.get("libraries"))){var library=new LinkedHashMap<Object,Object>(object(raw));for(String key:List.of("fastq_1","fastq_2")){String value=text(library.get(key));unix(value);library.put(key,saved.resolve("inputs/fastq/"+basename(value)).toString());}libraries.add(library);}transformed.put("libraries",libraries);
        Request r=parse(transformed);return new Request(r.binding(),r.fasta(),r.sizes(),r.genome(),r.enzyme(),r.threads(),r.exact(),r.mode(),r.libraries(),r.capacity(),r.process(),original);
    }
    private static Request parse(Map<?,?> raw)throws IOException {
        keys(raw,"schema_version","operation","runtime_binding","reference","genome_id","restriction_enzyme","threads","deduplication","include_fragment_maps","libraries","capacity","process_limits");integer(raw.get("schema_version"),1,1);
        Mode mode;try{mode=Mode.valueOf(text(raw.get("operation")));}catch(IllegalArgumentException unsupported){throw new NextflowProcess.Unavailable("Requested Juicer operation needs its separate original contract; dependent analysis skipped. Select explicit FASTQ_TO_RAW_BP_MAPS or FASTQ_TO_NORMALIZED_BP_MAPS");}
        if(!Boolean.FALSE.equals(raw.get("include_fragment_maps")))throw new NextflowProcess.Unavailable("Original -f fragment-map branch needs separate complete-source qualification; analysis skipped without dropping the requested branch");
        Path binding=JuicerRuntime.path(raw.get("runtime_binding"));var reference=object(raw.get("reference"));keys(reference,"fasta","chrom_sizes");Path fasta=JuicerRuntime.path(reference.get("fasta")),sizes=JuicerRuntime.path(reference.get("chrom_sizes"));token(fasta.getFileName().toString());token(sizes.getFileName().toString());
        String genome=token(text(raw.get("genome_id"))),enzyme=text(raw.get("restriction_enzyme"));
        if(!Set.of("HindIII","DpnII","MboI").contains(enzyme))throw new NextflowProcess.Unavailable("Unqualified original Juicer enzyme branch. The unchanged bundled generator supports HindIII/DpnII/MboI here; it rejects NcoI despite the CPU script's ligation label. Dependent analysis skipped without source patches or enzyme substitution");
        String dedup=text(raw.get("deduplication"));if(!Set.of("WOBBLE4","EXACT").contains(dedup))throw new IOException("Declare original WOBBLE4 or EXACT duplicate mode");
        var libraries=new ArrayList<Library>();var prefixes=new HashSet<String>();var names=new HashSet<String>();String commonSuffix=null;
        for(Object item:list(raw.get("libraries"))){
            var row=object(item);keys(row,"fastq_1","fastq_2");Path first=JuicerRuntime.path(row.get("fastq_1")),second=JuicerRuntime.path(row.get("fastq_2"));String name=token(first.getFileName().toString()),mate=token(second.getFileName().toString());
            String suffix=name.endsWith(".fastq.gz")?".fastq.gz":name.endsWith(".fastq")?".fastq":null;
            if(suffix==null||!name.endsWith("_R1"+suffix))throw new NextflowProcess.Unavailable("This qualified original shell filename profile requires unchanged *_R1.fastq[.gz] and *_R2.fastq[.gz]; other requested filename conventions are skipped without renaming reads");
            String prefix=name.substring(0,name.length()-3-suffix.length());if(prefix.isEmpty()||prefix.contains("_R1")||prefix.contains("_R2")||!mate.equals(prefix+"_R2"+suffix)||!prefixes.add(prefix)||!names.add(name)||!names.add(mate))throw new IOException("Original Juicer mate filename/prefix pairing is ambiguous or repeated; no names repaired");
            if(commonSuffix!=null&&!commonSuffix.equals(suffix))throw new NextflowProcess.Unavailable("Mixed compressed/uncompressed Juicer input graph needs separate whole-source qualification; analysis skipped without changing inputs");commonSuffix=suffix;
            libraries.add(new Library(prefix,suffix,first,second));if(libraries.size()>10000)throw new IOException("Complete Juicer library population exceeds capacity");
        }
        if(libraries.isEmpty())throw new IOException("Every complete original mate library must be declared");
        var c=HicProRequest.capacity(object(raw.get("capacity")));
        return new Request(binding,fasta,sizes,genome,enzyme,(int)integer(raw.get("threads"),1,1024),dedup.equals("EXACT"),mode,libraries,c,HicProRequest.process(object(raw.get("process_limits"))),raw);
    }
    static String token(String value)throws IOException {
        if(!value.matches("[A-Za-z0-9][A-Za-z0-9_.-]*")||value.equals(".")||value.equals(".."))throw new NextflowProcess.Unavailable("Original Juicer shell cannot safely represent this unchanged filename/genome token: "+value);return value;
    }
    static void shellPath(Path p)throws IOException {
        if(!p.toString().matches("/[A-Za-z0-9_./-]+")||!p.isAbsolute()||!p.normalize().equals(p))throw new NextflowProcess.Unavailable("Original Juicer unquoted shell paths need a canonical ASCII path without shell metacharacters; analysis skipped without rewriting an input identifier or source");
    }
    private static void unix(String value)throws IOException {
        if(!value.startsWith("/")||value.startsWith("//")||value.indexOf('\\')>=0||value.indexOf('\0')>=0)throw new IOException("Saved original Juicer POSIX path required");for(String part:value.substring(1).split("/",-1))if(part.isEmpty()||part.equals(".")||part.equals(".."))throw new IOException("Noncanonical saved original Juicer path");
    }
    private static String basename(String value){return value.substring(value.lastIndexOf('/')+1);}
}
