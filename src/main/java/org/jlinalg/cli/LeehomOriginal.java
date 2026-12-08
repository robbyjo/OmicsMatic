/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Executes the authentic, checksum-verified single- or multithreaded leeHom caller. */
final class LeehomOriginal {
    private LeehomOriginal() {}
    static final String P025="31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0";
    static final String P071="fa36f20cd8720ebb596c155a8ea1bdd716a7e69e";
    static final String HELP="""
        leehom original (--r1 R1.fq[.gz] [--r2 R2.fq[.gz]] | --bam reads.bam) --out NEW
          [--revision 1.1.5|fa36f20] [--runtime DIR | --executable PATH] [--executable-sha256 DIGEST]
          [--threads N] [--driver single|multi] [--adapter-forward DNA] [--adapter-reverse DNA]
          [--ancient-dna true|false | --location N --scale N] [--chimeras CSV] [--trim-cutoff N]
          [--key1 DNA] [--key2 DNA] [--allow-missing true|false] [--quality-offset 33|64]
          [--keep-original true|false] [--aligned true|false] [--uncompressed-bam true|false]
          [--verbose true|false] [--min-overlap N] [--min-length N] [--timeout-seconds N]
        Runs P025 (v.1.1.5; default) or P071 (fa36f20) on paired/single FASTQ or query-grouped BAM.
        The private installer writes the executables and versioned checksums under DIR.
        OMICSMATIC_LEEHOM_RUNTIME can hold the same directory. The two paper aliases are p025 and p071.
        Reads and counters retain original behavior, including time-seeded choices at quality ties.
        The optional physical overlap/length filter additionally writes eligible-merged.fq.gz or
        eligible-merged.bam and study-filter.tsv. For Shimao use --min-overlap 11 --min-length 30.
        """;
    static final String INSTALL="Run sh tools/literature/leehom/install_runtime.sh REVISION NEW_DIRECTORY "
            +"and pass --runtime NEW_DIRECTORY. For a separately verified build, provide --executable and --executable-sha256";
    private static final Set<String> OPTIONS=Set.of("r1","r2","bam","out","revision","runtime","executable","executable-sha256",
            "threads","engine","driver","adapter-forward","adapter-reverse","chimeras","ancient-dna","location","scale","trim-cutoff",
            "key1","key2","allow-missing","quality-offset","keep-original","aligned","uncompressed-bam","verbose",
            "min-overlap","min-length","timeout-seconds");
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==1 && (args[0].equals("--help") || args[0].equals("-h"))) {out.print(HELP);return 0;}
        try {
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("leeHom","original",o,out,err,(dir,m,w)->execute(o,dir,m,w));
        } catch(IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See leehom original --help.");return 2;}
    }

    private static String revision(String raw) {
        return switch(raw) {
            case "p025","1.1.5","v.1.1.5",P025 -> P025;
            case "p071","fa36f20",P071 -> P071;
            default -> throw new IllegalArgumentException("Unknown leeHom revision "+raw);
        };
    }

    private static Path executable(Map<String,String> o,String revision,String engine,Map<String,Object> m) throws IOException {
        if(o.containsKey("runtime") && o.containsKey("executable")) throw new IllegalArgumentException("Choose --runtime or --executable");
        String name=engine.equals("multi")?"leeHomMulti":"leeHom";
        String runtime=o.getOrDefault("runtime",System.getenv("OMICSMATIC_LEEHOM_RUNTIME"));
        Path bin;
        if(o.containsKey("executable")) bin=Path.of(FollowupSupport.required(o,"executable"));
        else if(runtime!=null && !runtime.isBlank()) bin=Path.of(runtime).resolve(name);
        else throw new VariantScoreAnalysis.Unavailable("No original leeHom runtime was selected. "+INSTALL);
        bin=bin.toAbsolutePath().normalize();
        if(!Files.isRegularFile(bin) || !Files.isExecutable(bin)) throw new VariantScoreAnalysis.Unavailable("Cannot execute "+bin+". "+INSTALL);
        String digest=FollowupSupport.hash(bin), supplied=o.get("executable-sha256");
        Path proof=bin.resolveSibling("leehom-runtime.properties");
        if(Files.isRegularFile(proof)) {
            var properties=new Properties();
            try(var stream=Files.newInputStream(proof)){properties.load(stream);}
            if(!revision.equals(properties.getProperty("revision")) || !digest.equalsIgnoreCase(properties.getProperty(name+".sha256","")))
                throw new VariantScoreAnalysis.Unavailable("The leeHom binary does not match the selected revision's runtime receipt. "+INSTALL);
        } else if(supplied==null) throw new VariantScoreAnalysis.Unavailable("Missing historical release receipt beside "+bin+". "+INSTALL);
        if(supplied!=null && !digest.equalsIgnoreCase(supplied)) throw new VariantScoreAnalysis.Unavailable("Provided leeHom executable checksum does not match "+bin+". "+INSTALL);
        m.put("caller_path",bin.toString());m.put("caller_sha256",digest);m.put("source_revision",revision);m.put("caller",name);
        return bin;
    }

    private static void execute(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws Exception {
        boolean bam=o.containsKey("bam"), paired=o.containsKey("r2");
        if(bam==o.containsKey("r1") || (bam && paired)) throw new IllegalArgumentException("Supply --bam or --r1 with optional --r2");
        String rev=revision(o.getOrDefault("revision","1.1.5"));
        int threads=FollowupSupport.integer(o,"threads",1,1,Integer.MAX_VALUE);
        if(o.containsKey("driver") && o.containsKey("engine")) throw new IllegalArgumentException("Choose --driver or --engine");
        String engine=o.getOrDefault("driver",o.getOrDefault("engine",threads>1 || rev.equals(P071)?"multi":"single"));
        if(engine.equals("single")) engine="serial";
        if(!Set.of("serial","multi").contains(engine) || (engine.equals("serial") && threads>1)) throw new IllegalArgumentException("Use --driver single or multi. Multiple threads require multi");
        int timeout=o.containsKey("timeout-seconds")?FollowupSupport.integer(o,"timeout-seconds",1,1,Integer.MAX_VALUE):0;
        var cut=LeehomProcess.Selection.from(o);
        if(cut.enabled() && !bam && !paired) throw new IllegalArgumentException("The study overlap and length selection requires paired input");
        if(!bam && (FollowupSupport.bool(o,"aligned",false)||FollowupSupport.bool(o,"uncompressed-bam",false)||FollowupSupport.bool(o,"keep-original",false)))
            throw new IllegalArgumentException("The BAM alignment, compression and keep-original options require --bam");
        var keyKernel=LeehomKernel.fromOptions(o);
        var inputs=new LinkedHashMap<String,Path>();
        for(String key:List.of("bam","r1","r2")) if(o.containsKey(key)) {
            Path f=Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
            if(!Files.isRegularFile(f)) throw new VariantScoreAnalysis.Unavailable("Missing input --"+key+" "+f);
            inputs.put(key,f);m.put(key+"_sha256",FollowupSupport.hash(f));
        }
        Path bin=executable(o,rev,engine,m);
        var cmd=new ArrayList<>(List.of(bin.toString()));
        if(engine.equals("multi")) cmd.addAll(List.of("-t",Integer.toString(threads)));
        var valueArgs=Map.of("adapter-forward","-f","adapter-reverse","-s","chimeras","-c","location","--loc","scale","--scale","trim-cutoff","--trimCutoff");
        for(String key:List.of("adapter-forward","adapter-reverse","chimeras","location","scale","trim-cutoff"))
            if(o.containsKey(key)) cmd.addAll(List.of(valueArgs.get(key),o.get(key)));
        for(var flag:Map.of("ancient-dna","--ancientdna","allow-missing","--allowMissing","aligned","--aligned",
                "keep-original","--keepOrig","uncompressed-bam","-u","verbose","-v").entrySet())
            if(FollowupSupport.bool(o,flag.getKey(),false)) cmd.add(flag.getValue());
        if(o.getOrDefault("quality-offset","33").equals("64")) cmd.add("--phred64");
        if(o.containsKey("key1")||o.containsKey("key2")) {
            String keys=o.getOrDefault("key1","");
            if(o.containsKey("key2")) keys+=","+o.get("key2");
            cmd.addAll(List.of("-k",keys));
        }
        cmd.addAll(List.of("--log","summary.txt"));
        if(bam) cmd.addAll(List.of("-o","reads.bam",inputs.get("bam").toString()));
        else {
            cmd.addAll(List.of("-fq1",inputs.get("r1").toString()));
            if(paired) cmd.addAll(List.of("-fq2",inputs.get("r2").toString()));
            cmd.addAll(List.of("-fqo","reads"));
        }
        m.put("upstream_arguments",cmd.subList(1,cmd.size()));
        Path log=dir.getParent().resolve("caller.log");
        var b=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        // Historical profiling builds can emit gmon.out; keep software diagnostics outside scientific products.
        Path temp=Files.createDirectory(dir.resolve(".profiling"));
        b.environment().put("GMON_OUT_PREFIX",temp.resolve("gmon").toString());
        try {
            Process proc=b.start();
            try {
                if(timeout>0 && !proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("leeHom exceeded its time limit. Inspect caller.log and increase --timeout-seconds");
                if(proc.waitFor()!=0) throw new IOException("Original leeHom exited "+proc.exitValue()+". Inspect caller.log for the source diagnostic");
            } finally {if(proc.isAlive()) proc.destroyForcibly().waitFor();}
        } finally {FollowupSupport.removeTree(temp);}
        Path summary=dir.resolve("summary.txt");
        if(!Files.isRegularFile(summary) || !Files.readString(summary).contains("Total reads")) throw new IOException("Original leeHom omitted its final summary. Inspect caller.log");
        var products=bam?List.of("reads.bam"):paired?List.of("reads.fq.gz","reads.fail.fq.gz","reads_r1.fq.gz",
                "reads_r2.fq.gz","reads_r1.fail.fq.gz","reads_r2.fail.fq.gz"):List.of("reads.fq.gz","reads.fail.fq.gz");
        for(String name:products) if(!Files.isRegularFile(dir.resolve(name))) throw new IOException("Original leeHom omitted "+name+". Inspect caller.log");
        if(cut.enabled()) LeehomOriginalSelection.filter(inputs,dir,keyKernel,cut,engine.equals("multi"),warnings);
        for(var input:inputs.entrySet()) if(!m.get(input.getKey()+"_sha256").equals(FollowupSupport.hash(input.getValue())))
            throw new IOException("Input changed while leeHom was running: "+input.getValue());
    }
}
