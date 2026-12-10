/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Version-checked original Bowtie 1 index, alignment and inspection commands. */
final class Bowtie1Original {
    private Bowtie1Original() {}
    static final String SETUP="Install Bowtie 1.3.1 or use the existing original runtime; set --bin-dir DIR or BOWTIE1_BIN_DIR. See docs/literature/bowtie1/ORIGINAL.md.";
    static final String HELP="""
        bowtie1 build-original --reference FASTA [--reference FASTA ...] [--large-index --threads N] --out NEW
            Writes six original index components using prefix NEW/index.
        bowtie1 inspect-original --index PREFIX [--large-index] --out NEW
            Writes reconstructed reference.fasta, names.txt and index-summary.tsv.
        bowtie1 align-original --index PREFIX --reads FILE [--mates FILE --orientation fr|rf|ff]
            [--format fastq|fasta --quality phred33|phred64|solexa]
            [--mismatches 0..3 | --seed-mismatches 0..3 --seed-length N --max-quality-sum N]
            [--report all|K] [--suppress-over N | --sample-over N] [--best --strata --try-hard]
            [--strand both|forward|reverse --seed N --threads N --min-insert N --max-insert N]
            [--unaligned --suppressed --aligned --no-unaligned-sam --large-index] --out NEW
            Writes alignments.sam and summary.tsv. With --suppress-over, also request --suppressed
            to keep over-limit templates separate from the original --unaligned output.
        All operations accept --version 1.3.1|1.0.0, --bin-dir DIR, --python PATH and --timeout-seconds N.
        The default release is 1.3.1.
        """;
    private static final Set<String> FLAGS=Set.of("large-index","best","strata","try-hard","unaligned","suppressed","aligned","no-unaligned-sam");
    private static final Set<String> ALIGN=Set.of("index","reads","mates","orientation","format","quality","mismatches","seed-mismatches","seed-length","max-quality-sum","report","suppress-over","sample-over","strand","seed","threads","min-insert","max-insert");
    static int run(String operation,String[] args,PrintStream out,PrintStream err){
        if(args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))){out.print(HELP);return 0;}
        try{
            if(!Set.of("build-original","align-original","inspect-original").contains(operation))throw new IllegalArgumentException("Unknown original Bowtie operation "+operation);
            boolean build=operation.equals("build-original"),align=operation.equals("align-original");
            Set<String> allowed=new HashSet<>(Set.of("out","bin-dir","python","timeout-seconds","version"));
            if(build)allowed.addAll(Set.of("threads","seed"));else if(align)allowed.addAll(ALIGN);else allowed.add("index");
            List<String> regular=new ArrayList<>(),refs=new ArrayList<>();
            Set<String> flags=new LinkedHashSet<>();
            for(int i=0;i<args.length;i++){
                String arg=args[i];
                if(build && arg.equals("--reference")){
                    if(++i>=args.length || args[i].startsWith("--"))throw new IllegalArgumentException("--reference requires a FASTA file");
                    refs.add(args[i]);
                }else if(arg.startsWith("--") && FLAGS.contains(arg.substring(2)) && (align || arg.equals("--large-index"))){
                    if(!flags.add(arg))throw new IllegalArgumentException("Duplicate option "+arg);
                }else regular.add(arg);
            }
            var opts=FollowupSupport.options(regular.toArray(String[]::new),allowed);
            return VariantScoreAnalysis.execute("bowtie1",operation,opts,out,err,(dir,manifest,warnings)->execute(operation,opts,refs,flags,dir,manifest,warnings));
        }catch(IllegalArgumentException e){err.println("FAIL2. "+e.getMessage());return 2;}
    }
    private static void option(List<String> cmd,String key,String value){cmd.add("--"+key);cmd.add(value);}
    private static void existing(List<String> cmd,String key,String name) throws IOException{
        Path p=Path.of(name).toAbsolutePath().normalize();
        if(!Files.isRegularFile(p))throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+p+". Supply the data or restore it and retry.");
        option(cmd,key,p.toString());
    }
    private static void execute(String op,Map<String,String> opts,List<String> refs,Set<String> flags,Path dir,
                                Map<String,Object> manifest,List<String> warnings) throws Exception{
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",21600,1,604800);
        String python=opts.getOrDefault("python",System.getenv().getOrDefault("BOWTIE1_PYTHON","python3"));
        if(python.contains("/") || python.contains("\\"))python=Path.of(python).toAbsolutePath().normalize().toString();
        Path driver=dir.resolve("bowtie1_original.py");
        List<String> cmd=new ArrayList<>(List.of(python,"-I","-B",driver.toAbsolutePath().toString(),op.replace("-original","")));
        String bin=opts.getOrDefault("bin-dir",System.getenv("BOWTIE1_BIN_DIR"));
        if(bin!=null)option(cmd,"bin-dir",Path.of(bin).toAbsolutePath().normalize().toString());
        if(op.equals("build-original")){
            if(refs.isEmpty())throw new IllegalArgumentException("Supply at least one --reference FASTA");
            for(String file:refs)existing(cmd,"reference",file);
        }else{
            option(cmd,"index",Path.of(FollowupSupport.required(opts,"index")).toAbsolutePath().normalize().toString());
            if(op.equals("align-original")){
                if(opts.containsKey("mismatches") && (opts.containsKey("seed-mismatches") || opts.containsKey("seed-length") || opts.containsKey("max-quality-sum")))
                    throw new IllegalArgumentException("Choose end-to-end --mismatches or seed-mode options");
                if(flags.contains("--strata") && !flags.contains("--best"))throw new IllegalArgumentException("--strata requires --best");
                if(opts.containsKey("suppress-over") && opts.containsKey("sample-over"))throw new IllegalArgumentException("Choose one of --suppress-over or --sample-over");
                if(opts.containsKey("sample-over") && !flags.contains("--best"))throw new IllegalArgumentException("--sample-over requires --best");
                existing(cmd,"reads",FollowupSupport.required(opts,"reads"));
                if(opts.containsKey("mates"))existing(cmd,"mates",opts.get("mates"));
            }
        }
        for(var entry:opts.entrySet())if(!Set.of("out","python","bin-dir","timeout-seconds","index","reads","mates").contains(entry.getKey()))option(cmd,entry.getKey(),entry.getValue());
        cmd.addAll(flags);
        try(var res=Bowtie1Original.class.getResourceAsStream("/org/jlinalg/cli/bowtie1/original.py")){
            if(res==null)throw new IOException("Missing packaged Bowtie original driver");Files.copy(res,driver);
        }
        Path log=dir.resolve("bridge.log");Process job;
        try{job=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Cannot start Python 3. Supply --python PATH. "+SETUP);}
        try{
            job.getOutputStream().close();
            if(!job.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("Original Bowtie timed out. Check available resources or increase --timeout-seconds.");
        }finally{
            if(job.isAlive()){
                OwnedProcesses.descendants(job).forEach(ProcessHandle::destroyForcibly);
                job.destroyForcibly();job.waitFor(10,TimeUnit.SECONDS);
            }
        }
        Files.delete(driver);
        if(job.exitValue()!=0){
            String detail;
            try(var lines=Files.lines(log)){detail=lines.reduce((a,b)->b).orElse("Original Bowtie failed");}
            if(job.exitValue()==3)throw new VariantScoreAnalysis.Unavailable(detail+" "+SETUP);
            throw new IOException(detail);
        }
        manifest.put("original_source",Files.readString(dir.resolve("source.json")));
        Path notes=dir.resolve("upstream-warnings.txt");
        if(Files.isRegularFile(notes))warnings.addAll(Files.readAllLines(notes));
    }
}
