/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit complete cohort, original protocol/options and whole-input/process capacities. */
final class HicProRequest {
    private HicProRequest(){ }
    enum Protocol{RESTRICTION,DNASE}
    record Library(Path first,Path second){ }
    record Sample(String id,List<Library> libraries){Sample{libraries=List.copyOf(libraries);}}
    record Reference(Path fasta,Path sizes,Path fragments,String label){ }
    record Capacity(long fileBytes,long decodedBytes,int lineBytes,long reads,long fragments,int bins,int pixels,long bundleBytes,int bundleMembers){ }
    record Science(Protocol protocol,String firstExtension,String secondExtension,int cpus,String sortRam,int minMapq,List<String> global,List<String> local,String ligation,Long minFragment,Long maxFragment,Long minInsert,Long maxInsert,Long minCis,boolean allClasses,boolean processBam,boolean removeSingleton,boolean removeMultiple,boolean removeDuplicates,List<Integer> bins,long maxIterations,String lowCount,String highCount,String epsilon,Map<?,?> raw){Science{global=List.copyOf(global);local=List.copyOf(local);bins=List.copyOf(bins);}}
    record Request(Path runtimeHome,Path setupReport,Reference reference,List<Sample> samples,Science science,Capacity capacity,NextflowProcess.Limits process,Map<?,?> raw){Request{samples=List.copyOf(samples);}}
    static Request read(Path file)throws IOException{return parse(object(NextflowParameters.parse(utf8(bytes(file,4194304)),4194304,100000)));}
    /** Parse a saved Linux request on either host, binding every original path to its explicit complete capture. */
    static Request portable(Path file,Path bundle)throws IOException{
        var original=object(NextflowParameters.parse(utf8(bytes(file,4194304)),4194304,100000));var transformed=new LinkedHashMap<Object,Object>(original);
        for(String key:List.of("runtime_home","runtime_setup_report")){unix(text(original.get(key)));transformed.put(key,bundle.resolve("unexecuted-"+key).toString());}
        var reference=new LinkedHashMap<Object,Object>(object(original.get("reference")));for(String key:List.of("fasta","chrom_sizes","fragments"))if(reference.get(key)!=null){unix(text(reference.get(key)));reference.put(key,bundle.resolve(switch(key){case"fasta"->"inputs/reference.input";case"chrom_sizes"->"inputs/chrom.sizes";default->"inputs/fragments.bed";}).toString());}transformed.put("reference",reference);
        var samples=new ArrayList<Map<Object,Object>>();for(Object raw:list(original.get("samples"))){var sample=new LinkedHashMap<Object,Object>(object(raw));var libraries=new ArrayList<Map<Object,Object>>();for(Object item:list(sample.get("libraries"))){var library=new LinkedHashMap<Object,Object>(object(item));for(String key:List.of("fastq_1","fastq_2")){String source=text(library.get(key));unix(source);library.put(key,bundle.resolve("inputs/raw-input/"+text(sample.get("id"))+"/"+source.substring(source.lastIndexOf('/')+1)).toString());}libraries.add(library);}sample.put("libraries",libraries);samples.add(sample);}transformed.put("samples",samples);
        Request parsed=parse(transformed);return new Request(parsed.runtimeHome(),parsed.setupReport(),parsed.reference(),parsed.samples(),parsed.science(),parsed.capacity(),parsed.process(),original);
    }
    static void unix(String path)throws IOException{if(!path.startsWith("/")||path.endsWith("/")||path.contains("//")||path.indexOf('\\')>=0)throw new IOException("Saved original path is not a canonical Linux absolute namespace");member(path.substring(1));}
    static Request parse(Map<?,?> raw)throws IOException {
        keys(raw,"schema_version","runtime_profile","runtime_home","runtime_setup_report","reference","samples","science","capacity","process");integer(raw.get("schema_version"),1,1);
        if(!"linux-x86_64-hicpro-3.1.0-original-conda-pins".equals(raw.get("runtime_profile")))throw new NextflowProcess.Unavailable("Select the explicit original HiC-Pro3.1.0 runtime profile; another/unreported edition is not substituted");
        var ref=object(raw.get("reference"));keys(ref,"fasta","chrom_sizes","fragments","assembly_label");String label=text(ref.get("assembly_label"));if(label.isEmpty()||label.length()>1024||label.chars().anyMatch(c->c<32||c==127))throw new IOException("Declare the literal reference provenance label; it does not certify assembly identity");
        Reference reference=new Reference(path(ref.get("fasta")),path(ref.get("chrom_sizes")),ref.get("fragments")==null?null:path(ref.get("fragments")),label);Science science=science(object(raw.get("science")));
        if((science.protocol()==Protocol.RESTRICTION)!=(reference.fragments()!=null))throw new IOException("Restriction mode requires the complete explicit fragment BED; DNase mode requires fragments=null, without substituting a digestion");
        var samples=new ArrayList<Sample>();var ids=new HashSet<String>();int count=0;
        for(Object item:list(raw.get("samples"))){
            var sample=object(item);keys(sample,"id","libraries");String id=token(text(sample.get("id")),"sample ID");if(!ids.add(id))throw new IOException("Repeated biological sample; declare all technical libraries under its one sample object");var libraries=new ArrayList<Library>();var names=new HashSet<String>();var firsts=new HashSet<Path>();
            for(Object value:list(sample.get("libraries"))){
                var library=object(value);keys(library,"fastq_1","fastq_2");Path first=path(library.get("fastq_1")),second=path(library.get("fastq_2"));String a=first.getFileName().toString(),b=second.getFileName().toString();token(a,"first FASTQ basename");token(b,"second FASTQ basename");
                if(first.equals(second)||!firsts.add(first)||!names.add(a)||!names.add(b))throw new IOException("Repeated mate or colliding original FASTQ basenames within a sample; no implicit rename/deduplication");
                if(!fastqSuffix(a).equals(fastqSuffix(b)))throw new IOException("Mate FASTQ suffix/compression differs; source does not infer a conversion");
                int position=a.indexOf(science.firstExtension());if(position<0||a.indexOf(science.firstExtension(),position+science.firstExtension().length())>=0||!b.equals(a.substring(0,position)+science.secondExtension()+a.substring(position+science.firstExtension().length())))throw new IOException("Original HiC-Pro mate filename markers do not establish the declared unchanged mates");
                libraries.add(new Library(first,second));if(++count>100000)throw new IOException("Whole technical-library population exceeds capacity");
            }
            if(libraries.isEmpty())throw new IOException("Declare at least one complete paired library per sample");samples.add(new Sample(id,libraries));
        }
        if(samples.isEmpty())throw new IOException("Declare the entire nonempty cohort");
        Capacity capacity=capacity(object(raw.get("capacity")));NextflowProcess.Limits process=process(object(raw.get("process")));
        if(process.fileBytes()>capacity.fileBytes()||process.workspaceBytes()>capacity.bundleBytes()||process.fileCount()>capacity.bundleMembers())throw new IOException("Original process maxima exceed the declared complete bundle capacities");
        return new Request(path(raw.get("runtime_home")),path(raw.get("runtime_setup_report")),reference,samples,science,capacity,process,raw);
    }
    static Science science(Map<?,?> p)throws IOException {
        keys(p,"protocol","pair1_ext","pair2_ext","cpus","sort_ram","min_mapq","bowtie2_global_options","bowtie2_local_options","ligation_site","min_fragment_size","max_fragment_size","min_insert_size","max_insert_size","min_cis_distance","all_interaction_classes","process_bam","remove_singleton","remove_multiple","remove_duplicates","bin_sizes","matrix_format","max_iterations","filter_low_count_fraction","filter_high_count_fraction","epsilon","allele_specific_snp","capture_target");
        Protocol protocol;try{protocol=Protocol.valueOf(text(p.get("protocol")));}catch(IllegalArgumentException invalid){throw new IOException("Declare RESTRICTION or DNASE protocol",invalid);}
        String first=marker(text(p.get("pair1_ext"))),second=marker(text(p.get("pair2_ext")));if(first.equals(second)||first.contains(second)||second.contains(first))throw new IOException("Source mate markers must be distinct and unambiguous");
        String ram=text(p.get("sort_ram"));if(!ram.matches("[1-9][0-9]{0,8}[KMG]"))throw new IOException("Declare literal original sort memory such as 512M or 4G");
        String ligation=text(p.get("ligation_site"));if(protocol==Protocol.RESTRICTION&&!ligation.matches("[ACGTN]+(?:,[ACGTN]+)*")||protocol==Protocol.DNASE&&!ligation.isEmpty())throw new IOException("Declare original restriction ligation motif(s), or an empty DNase ligation site; no motif repair");
        Long minF=optional(p.get("min_fragment_size")),maxF=optional(p.get("max_fragment_size")),minI=optional(p.get("min_insert_size")),maxI=optional(p.get("max_insert_size")),minC=optional(p.get("min_cis_distance"));
        if(protocol==Protocol.DNASE&&(minF!=null||maxF!=null||minI!=null||maxI!=null))throw new IOException("Original no-fragment mode does not use fragment/insert bounds; declare null instead of silently ignoring them");
        if(p.get("allele_specific_snp")!=null||p.get("capture_target")!=null)throw new NextflowProcess.Unavailable("Allele-specific/capture-target branches require their separate original output contracts; analysis skipped without dropping the requested branch");
        if(!"upper".equals(p.get("matrix_format")))throw new NextflowProcess.Unavailable("This whole-genome raw-map contract selects original upper matrices; another requested representation needs its separate source contract");
        var bins=new ArrayList<Integer>();var seen=new HashSet<Integer>();for(Object value:list(p.get("bin_sizes"))){int size=(int)integer(value,1,Integer.MAX_VALUE);if(!seen.add(size))throw new IOException("Repeated source bin resolution");bins.add(size);}if(bins.isEmpty()||bins.size()>10000)throw new IOException("Declare the entire nonempty resolution population");
        boolean all=bool(p.get("all_interaction_classes"));if(!all)throw new NextflowProcess.Unavailable("Complete native class accounting requires original all_interaction_classes=true; no missing class table is inferred");
        return new Science(protocol,first,second,(int)integer(p.get("cpus"),1,1024),ram,(int)integer(p.get("min_mapq"),0,255),alignment(p.get("bowtie2_global_options")),alignment(p.get("bowtie2_local_options")),ligation,minF,maxF,minI,maxI,minC,all,bool(p.get("process_bam")),bool(p.get("remove_singleton")),bool(p.get("remove_multiple")),bool(p.get("remove_duplicates")),bins,integer(p.get("max_iterations"),1,Integer.MAX_VALUE),fraction(p.get("filter_low_count_fraction"),false),fraction(p.get("filter_high_count_fraction"),false),fraction(p.get("epsilon"),true),p);
    }
    private static List<String> alignment(Object value)throws IOException {
        var result=strings(value);if(result.isEmpty()||result.size()>256)throw new IOException("Declare the complete original Bowtie2 option vector");
        var simple=Set.of("--very-fast","--fast","--sensitive","--very-sensitive","--very-fast-local","--fast-local","--sensitive-local","--very-sensitive-local","--end-to-end","--local","--reorder","--ignore-quals","--nofw","--norc","--no-1mm-upfront","--xeq");
        var valued=Set.of("-L","-N","-D","-R","-i","--score-min","--ma","--mp","--np","--rdg","--rfg","--n-ceil","--dpad","--gbar","--seed");
        for(int i=0;i<result.size();i++){
            String flag=result.get(i);if(simple.contains(flag))continue;if(!valued.contains(flag))throw new NextflowProcess.Unavailable("Unexposed/source-owned I/O, read-subset or resource option in Bowtie2 vector: "+flag+"; analysis skipped, without dropping the option");
            if(++i>=result.size()||!result.get(i).matches("[A-Za-z0-9_.,:+-]+"))throw new IOException("One literal original scientific argument is required after "+flag);
        }
        return result;
    }
    private static Long optional(Object raw)throws IOException{return raw==null?null:integer(raw,0,Integer.MAX_VALUE);}
    private static boolean bool(Object raw)throws IOException{if(!(raw instanceof Boolean value))throw new IOException("Declare each original source boolean explicitly");return value;}
    private static String fraction(Object raw,boolean positive)throws IOException {
        String literal=raw instanceof NextflowParameters.NumberToken t?t.text():raw instanceof Number?raw.toString():"";
        try{var n=new java.math.BigDecimal(literal);if(!Double.isFinite(n.doubleValue())||n.signum()<0||positive&&n.signum()==0||!positive&&n.compareTo(java.math.BigDecimal.ONE)>0)throw new NumberFormatException();return literal;}
        catch(NumberFormatException invalid){throw new IOException("Declare a finite original ICE fraction/positive epsilon",invalid);}
    }
    static Capacity capacity(Map<?,?> p)throws IOException {
        keys(p,"file_bytes","decoded_bytes","line_bytes","read_pairs","fragments","bins","pixels","bundle_bytes","bundle_members");
        return new Capacity(integer(p.get("file_bytes"),1,1000000000000L),integer(p.get("decoded_bytes"),1,2000000000000L),(int)integer(p.get("line_bytes"),128,16000000),integer(p.get("read_pairs"),1,1000000000000L),integer(p.get("fragments"),1,100000000),(int)integer(p.get("bins"),1,Integer.MAX_VALUE),(int)integer(p.get("pixels"),1,Integer.MAX_VALUE),integer(p.get("bundle_bytes"),1,1000000000000L),(int)integer(p.get("bundle_members"),1,1000000));
    }
    static NextflowProcess.Limits process(Map<?,?> p)throws IOException {
        keys(p,"wall_seconds","address_space_bytes","cpu_seconds","file_bytes","open_files","workspace_bytes","files","processes","threads","rss_bytes","monitor_millis");
        return new NextflowProcess.Limits(Math.multiplyExact(integer(p.get("wall_seconds"),1,604800),1000),integer(p.get("address_space_bytes"),16777216,1099511627776L),integer(p.get("cpu_seconds"),1,604800),integer(p.get("file_bytes"),1,1000000000000L),(int)integer(p.get("open_files"),8,1048576),integer(p.get("workspace_bytes"),1,1000000000000L),(int)integer(p.get("files"),4,1000000),(int)integer(p.get("processes"),1,4096),(int)integer(p.get("threads"),1,1048576),integer(p.get("rss_bytes"),1,1099511627776L),(int)integer(p.get("monitor_millis"),1,1000));
    }
    static Path path(Object value)throws IOException {Path path=Path.of(text(value));if(!path.isAbsolute()||!path.normalize().equals(path))throw new IOException("Explicit canonical absolute original input/runtime path required");return path;}
    static String token(String value,String role)throws IOException {
        if(value.isEmpty()||value.equals(".")||value.equals(".."))throw new IOException("Empty/dot original "+role);
        if(value.codePoints().anyMatch(c->!Character.isLetterOrDigit(c)&&"_.-".indexOf(c)<0))throw new NextflowProcess.Unavailable("Original HiC-Pro shell/path grammar cannot safely represent this unchanged "+role+"; analysis skipped without renaming: "+value);return value;
    }
    private static String marker(String value)throws IOException{token(value,"literal mate marker");if(!value.matches("[A-Za-z0-9_-]+"))throw new NextflowProcess.Unavailable("Literal source mate markers containing regular-expression operators require a separate original shell contract; analysis skipped without rewriting the marker");return value;}
    private static String fastqSuffix(String name)throws IOException {for(String suffix:List.of(".fastq.gz",".fq.gz",".fastq",".fq"))if(name.endsWith(suffix))return suffix;throw new IOException("Original FASTQ .fastq/.fq with optional .gz suffix is required");}
}
