/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class PolyfunOriginal {
    private PolyfunOriginal() {}
    static void run(String method,Map<String,String> o,Path sum,Path dir,Path results,Map<Path,String> hashes,
                    Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path source=Path.of(required(o,"source")).toAbsolutePath().normalize();
        try(var in=PolyfunOriginal.class.getResourceAsStream("polyfun-source.sha256")) {
            if(in==null) throw new IOException("Packaged PolyFun source manifest missing");
            for(String line:new String(in.readAllBytes(),StandardCharsets.UTF_8).strip().split("\\R")) {
                String[] fields=line.split("  ",2);Path p=source.resolve(fields[1]);
                if (!Files.isRegularFile(p) || !hashes.get(PolyfunCli.track(p,hashes)).equals(fields[0]))
                    throw new PolyfunCli.Missing("Restore the dated source archive and pass --source. Check "+fields[1]);
            }
        }
        String python=executable(required(o,"python"));
        Map<String,String> env=new HashMap<>();
        env.put("PYTHONDONTWRITEBYTECODE","1");
        if (o.containsKey("r-library")) {
            Path lib=Path.of(o.get("r-library")).toAbsolutePath();
            if (!Files.isDirectory(lib)) throw new PolyfunCli.Missing("Install susieR 0.11.92 and specify its library directory.");
            env.put("R_LIBS_USER",lib.toString());
        }
        // Embedded R must use the same libR as the installed rpy2 binding.
        Path exe=Path.of(python);
        if (exe.isAbsolute() && exe.getParent()!=null && exe.getParent().getParent()!=null) {
            Path home=exe.getParent().getParent().resolve("lib/R");
            if (Files.isDirectory(home)) env.put("R_HOME",home.toString());
        }
        String check="import numpy, pandas, scipy, sklearn, pyarrow, pandas_plink, bitarray; import rpy2.robjects as ro; ";
        check+=method.equals("calibrate")?"ro.r('library(Ckmeans.1d.dp)')":
                "ro.r('library(susieR); stopifnot(as.character(packageVersion(\"susieR\")) == \"0.11.92\")')";
        Path log=dir.resolve("upstream.log");
        int probe=execute(List.of(python,"-c",check),env,log,3);
        if (probe!=0) throw new PolyfunCli.Missing("The PolyFun Python/R dependencies are unavailable or have the wrong edition. See upstream.log and the installation guide.");
        int timeout=integer(o,"timeout-minutes",1440,1,10080);
        Path panel=Path.of(required(o,"panel")).toAbsolutePath().normalize();
        List<List<String>> commands=new ArrayList<>();
        if (method.equals("calibrate")) {
            Path weights=Path.of(required(o,"weights")).toAbsolutePath().normalize();
            List<String> annotations=new ArrayList<>();
            for(String name:required(o,"annotations").split(",",-1)) {
                if(name.isBlank()) throw new IOException("Empty annotation prefix");
                annotations.add(Path.of(name).toAbsolutePath().normalize().toString());
            }
            for (int chr=1;chr<=22;chr++) {
                for(String a:annotations) {
                    oneOf(a+chr,List.of(".annot.gz",".annot.parquet"),hashes);
                    oneOf(a+chr,List.of(".l2.ldscore.gz",".l2.ldscore.parquet"),hashes);
                    PolyfunCli.track(Path.of(a+chr+".l2.M"),hashes);
                }
                oneOf(weights.toString()+chr,List.of(".l2.ldscore.gz",".l2.ldscore.parquet"),hashes);
                panel(panel.toString()+chr,hashes);
            }
            String prefix=results.resolve("estimate").toString();
            List<String> base=List.of(python,source.resolve("polyfun.py").toString(),"--output-prefix",prefix,"--nnls-exact");
            commands.add(command(base,"--compute-h2-L2","--sumstats",sum.toString(),"--ref-ld-chr",String.join(",",annotations),"--w-ld-chr",weights.toString()));
            commands.add(command(base,"--compute-ldscores","--bfile-chr",panel.toString()));
            commands.add(command(base,"--compute-h2-bins","--sumstats",sum.toString(),"--w-ld-chr",weights.toString()));
            warnings.add("Calibration uses the archived 2020 PolyFun protocol. The CRC paper reports version 1.4.1, which could not be identified in the upstream releases. Supply the matched annotation and LD panels to interpret study results.");
        } else {
            for(String key:List.of("chr","start","end","n","max-causal")) required(o,key);
            int chr=integer(o,"chr",1,1,22),start=integer(o,"start",1,1,Integer.MAX_VALUE);
            int end=integer(o,"end",start,start,Integer.MAX_VALUE),n=integer(o,"n",0,3,Integer.MAX_VALUE);
            int causal=integer(o,"max-causal",1,1,Integer.MAX_VALUE);
            panel(panel.toString(),hashes);
            commands.add(List.of(python,source.resolve("finemapper.py").toString(),"--method","susie","--sumstats",sum.toString(),
                    "--geno",panel.toString(),"--chr",Integer.toString(chr),"--start",Integer.toString(start),"--end",Integer.toString(end),
                    "--n",Integer.toString(n),"--max-num-causal",Integer.toString(causal),"--out",results.resolve("finemap.tsv").toString()));
        }
        manifest.put("commands",commands);
        for (List<String> command:commands) {
            int code=execute(command,env,log,timeout);
            if (code!=0) throw new IOException("Original PolyFun exited "+code+". Read upstream.log for the failing stage, then check inputs and matching software.");
        }
        if (method.equals("calibrate")) {
            for(int chr=1;chr<=22;chr++) ensureResult(results.resolve("estimate."+chr+".snpvar_constrained.gz"));
        } else ensureResult(results.resolve("finemap.tsv"));
        try (var lines=Files.lines(log)) {
            if(lines.anyMatch(line->line.toLowerCase(Locale.ROOT).contains("warning")))
                warnings.add("Original PolyFun or its numerical dependencies emitted warnings. Review upstream.log before using the estimated priors or posterior probabilities.");
        }
    }
    private static void ensureResult(Path file) throws IOException {
        if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing expected original output "+file.getFileName());
    }
    private static List<String> command(List<String> base,String... args) {
        List<String> result=new ArrayList<>(base);Collections.addAll(result,args);return result;
    }
    private static void panel(String prefix,Map<Path,String> hashes) throws IOException {
        for(String ext:List.of(".bed",".bim",".fam")) PolyfunCli.track(Path.of(prefix+ext),hashes);
    }
    private static void oneOf(String prefix,List<String> extensions,Map<Path,String> hashes) throws IOException {
        boolean found=false;
        for(String ext:extensions) {
            Path p=Path.of(prefix+ext);
            if(Files.isRegularFile(p)) { PolyfunCli.track(p,hashes);found=true; }
        }
        if(!found) throw new IOException("Missing chromosome reference "+prefix+" with one of "+extensions);
    }
    private static int execute(List<String> command,Map<String,String> env,Path log,int minutes) throws Exception {
        var builder=new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(ProcessBuilder.Redirect.appendTo(log.toFile()));
        builder.environment().putAll(env);
        Process p;
        try { p=builder.start(); }
        catch(IOException e) { throw new PolyfunCli.Missing("Cannot start the original Python runtime. Set --python to its executable."); }
        try {
            if(!p.waitFor(minutes,TimeUnit.MINUTES)) throw new IOException("Original PolyFun exceeded --timeout-minutes; inspect upstream.log.");
            return p.exitValue();
        } finally {
            if(p.isAlive()) { OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor(); }
        }
    }
}
