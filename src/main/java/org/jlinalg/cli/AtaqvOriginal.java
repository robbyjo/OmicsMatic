/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Run the original Parker Lab ataqv and mkarv 1.0.0 programs. */
final class AtaqvOriginal {
    private AtaqvOriginal() {}
    static final String SETUP="Install the original using tools/literature/ataqv/install_original.py --prefix NEW, then pass --bin-dir NEW/bin. See docs/literature/ataqv/ORIGINAL.md.";
    static final String HELP="""
        ataqv qc-original --bam FILE [--organism human] [--peaks BED] [--tss BED]
            [--exclude BED ...] [--ignore-read-groups] [--name NAME]
            [--threads 1 --tss-extension 1000 --autosomes FILE --mitochondrion NAME]
            [--description TEXT] [--bin-dir DIR --python PATH --timeout-seconds N] --out NEW
        ataqv report-original --metrics JSON_OR_JSON_GZ [--metrics FILE ...] [--description TEXT]
            [--threads 1 --maximum-fragment-length 1000] [--bin-dir DIR --python PATH] --out NEW
        Original 1.0.0 quality control takes a duplicate-marked BAM. TSS enrichment requires
        its coordinate index. Metrics are split by read group unless --ignore-read-groups is set.
        qc-original writes metrics.json and summary.tsv. report-original writes viewer/index.html.
        """;
    private static final Set<String> SHARED=Set.of("out","bin-dir","python","threads","timeout-seconds","description");
    private static final Set<String> QC=Set.of("bam","organism","peaks","tss","name","tss-extension","autosomes","mitochondrion");
    static int run(String operation,String[] args,PrintStream out,PrintStream err){
        if(args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))){
            out.print(HELP);return 0;
        }
        try{
            boolean report=operation.equals("report-original");
            if(!report && !operation.equals("qc-original"))throw new IllegalArgumentException("Unknown original operation "+operation);
            Set<String> allowed=new HashSet<>(SHARED);
            if(report)allowed.add("maximum-fragment-length");else allowed.addAll(QC);
            List<String> normalized=new ArrayList<>();
            List<String> repeated=new ArrayList<>();
            boolean ignore=false;
            for(int i=0;i<args.length;i++){
                String arg=args[i];
                if(!report && arg.equals("--ignore-read-groups")){
                    if(ignore)throw new IllegalArgumentException("Duplicate --ignore-read-groups");
                    ignore=true;continue;
                }
                if(arg.equals(report?"--metrics":"--exclude")){
                    if(++i>=args.length || args[i].startsWith("--"))throw new IllegalArgumentException(arg+" requires a file");
                    repeated.add(args[i]);continue;
                }
                normalized.add(arg);
            }
            var opts=FollowupSupport.options(normalized.toArray(String[]::new),allowed);
            boolean pool=ignore;
            return VariantScoreAnalysis.execute("ataqv",operation,opts,out,err,(dir,manifest,warnings)->
                    execute(opts,repeated,pool,report,dir,manifest,warnings));
        }catch(IllegalArgumentException e){err.println("FAIL2. "+e.getMessage());return 2;}
    }
    private static void option(List<String> cmd,String key,Object value){
        cmd.add("--"+key);cmd.add(value.toString());
    }
    private static void input(List<String> cmd,String key,String value) throws IOException{
        Path path=Path.of(value).toAbsolutePath().normalize();
        if(!Files.isRegularFile(path))throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+path+". Supply an existing file.");
        option(cmd,key,path);
    }
    private static void execute(Map<String,String> opts,List<String> repeated,boolean ignore,boolean report,
                                Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        if(report && repeated.isEmpty())throw new IllegalArgumentException("Specify at least one --metrics JSON file");
        int threads=FollowupSupport.integer(opts,"threads",1,1,1024);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",21600,1,604800);
        Path driver=dir.resolve("ataqv_original.py");
        try(var stream=AtaqvOriginal.class.getResourceAsStream("/org/jlinalg/cli/ataqv/original.py")){
            if(stream==null)throw new IOException("Missing packaged original ataqv driver");
            Files.copy(stream,driver);
        }
        String python=opts.getOrDefault("python",System.getenv().getOrDefault("ATAQV_PYTHON","python3"));
        if(python.contains("/") || python.contains("\\"))python=Path.of(python).toAbsolutePath().normalize().toString();
        List<String> cmd=new ArrayList<>(List.of(python,"-I","-B",driver.toAbsolutePath().toString(),report?"report":"qc"));
        option(cmd,"threads",threads);
        if(opts.containsKey("description"))option(cmd,"description",opts.get("description"));
        String bindir=opts.getOrDefault("bin-dir",System.getenv("ATAQV_BIN_DIR"));
        if(bindir!=null)option(cmd,"bin-dir",Path.of(bindir).toAbsolutePath().normalize());
        if(report){
            option(cmd,"maximum-fragment-length",FollowupSupport.integer(opts,"maximum-fragment-length",1000,1,1_000_000));
            for(String file:repeated)input(cmd,"metrics",file);
        }else{
            int extension=FollowupSupport.integer(opts,"tss-extension",1000,1,1_000_000);
            // The original reads the first and last 100 positions of a 2*extension+1 profile.
            if(opts.containsKey("tss") && extension<50)throw new IllegalArgumentException("--tss-extension must be at least 50 bp with --tss, to cover the original 100-position flank calculation");
            input(cmd,"bam",FollowupSupport.required(opts,"bam"));
            option(cmd,"organism",opts.getOrDefault("organism","human"));
            option(cmd,"tss-extension",extension);
            if(ignore)cmd.add("--ignore-read-groups");
            for(String key:List.of("peaks","tss","autosomes"))if(opts.containsKey(key))input(cmd,key,opts.get(key));
            for(String key:List.of("name","mitochondrion"))if(opts.containsKey(key))option(cmd,key,opts.get(key));
            for(String file:repeated)input(cmd,"exclude",file);
        }
        Path log=dir.resolve("bridge.log");
        Process process;
        try{process=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Cannot run Python 3. Supply --python PATH. "+SETUP);}
        try{
            process.getOutputStream().close();
            if(!process.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("Original ataqv timed out. Increase --timeout-seconds or check input size.");
        }finally{
            if(process.isAlive()){
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();process.waitFor(10,TimeUnit.SECONDS);
            }
        }
        Files.delete(driver);
        if(process.exitValue()!=0){
            String detail;
            try(var lines=Files.lines(log)){detail=lines.reduce((x,y)->y).orElse("Original ataqv failed");}
            if(process.exitValue()==3)throw new VariantScoreAnalysis.Unavailable(detail+" "+SETUP);
            throw new IOException(detail);
        }
        manifest.put("original_source",Files.readString(dir.resolve("source.json")));
        Path notices=dir.resolve("upstream-warnings.txt");
        if(Files.isRegularFile(notices))warnings.addAll(Files.readAllLines(notices));
    }
}
