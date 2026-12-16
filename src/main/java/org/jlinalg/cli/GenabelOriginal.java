/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the archived GenABEL Gaussian polygenic model with an installed R library. */
final class GenabelOriginal {
    private GenabelOriginal() {}
    static final String HELP = """
            genabel polygenic-original --phenotypes FILE --trait NAME --kinship FILE --out NEW
              [--covariates age,chip --factors chip --fix-h2 VALUE --write-inverse true|false]
              [--kinship-format symmetric|genabel-lower --rscript FILE --r-library DIR --timeout-seconds N]
            Inputs are tab-separated, with id in the first column. Supply kinship coefficients:
            GenABEL multiplies kinship by two. The original packed IBS layout requires genabel-lower.
            Exports the original polygenic.rds, all three residual definitions, coefficients and variance.
            Install archived GenABEL 1.8-0 and GenABEL.data using docs/literature/trait-models/GENABEL.md.
            """;
    private static final Set<String> OPTIONS=Set.of("phenotypes","trait","kinship","out","covariates","factors",
            "fix-h2","write-inverse","kinship-format","rscript","r-library","timeout-seconds");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.print(HELP);out.print(GenabelNative.HELP);out.print(GenabelRankNormal.HELP);return 0;
        }
        if (args[0].equals("polygenic")) return GenabelNative.run(args,out,err);
        if (args[0].equals("rntransform")) return GenabelRankNormal.run(args,out,err);
        if (!args[0].equals("polygenic-original")) {err.println("FAIL2. See genabel --help.");return 2;}
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("genabel",args[0],o,out,err,(work,manifest,warnings)->fit(o,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See genabel polygenic-original --help.");return 2;}
    }

    static void validate(Map<String,String> o) throws IOException {
        FollowupSupport.required(o,"trait");
        var format=o.getOrDefault("kinship-format","symmetric");
        if (!Set.of("symmetric","genabel-lower").contains(format)) throw new IOException("Unknown kinship format; specify symmetric or genabel-lower");
        if (o.containsKey("fix-h2")) {
            double h=FollowupSupport.number(o,"fix-h2",0);
            if (!Double.isFinite(h) || h<0 || h>1) throw new IOException("--fix-h2 must be a finite value between 0 and 1");
        }
        if (o.containsKey("factors") && !o.containsKey("covariates")) throw new IOException("List factors among the named --covariates");
    }

    private static void fit(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        validate(o);
        Path script=work.resolve("genabel-worker.R"), log=work.getParent().resolve("upstream.log");
        try (var in=GenabelOriginal.class.getResourceAsStream("/org/jlinalg/genabel/polygenic.R")) {
            if (in==null) throw new IOException("Missing packaged GenABEL worker; rebuild OmicsMatic");
            Files.copy(in,script);
        }
        String rscript=FollowupSupport.executable(o.getOrDefault("rscript","Rscript"));
        var cmd=new ArrayList<>(List.of(rscript,"--vanilla",script.toAbsolutePath().toString()));
        for (String key:List.of("phenotypes","kinship")) {
            Path f=Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
            if (!Files.isReadable(f) || !Files.isRegularFile(f)) throw new VariantScoreAnalysis.Unavailable("Restore --"+key+" "+f);
            cmd.addAll(List.of(key,f.toString()));manifest.put(key+"_sha256",FollowupSupport.hash(f));
        }
        if (o.containsKey("r-library")) {
            Path p=Path.of(o.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(p)) throw new VariantScoreAnalysis.Unavailable("Restore the R package library "+p);
            cmd.addAll(List.of("r-library",p.toString()));
        }
        for (String key:List.of("trait","covariates","factors","fix-h2")) if(o.containsKey(key)) cmd.addAll(List.of(key,o.get(key)));
        boolean inverse=FollowupSupport.bool(o,"write-inverse",false);
        cmd.addAll(List.of("kinship-format",o.getOrDefault("kinship-format","symmetric"),"write-inverse",Boolean.toString(inverse)));
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,604800);
        manifest.put("provider","GenABEL 1.8-0 polygenic Gaussian");
        manifest.put("runtime",rscript);manifest.put("worker_sha256",FollowupSupport.hash(script));
        Process process;
        try {process=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch (IOException ex) {throw new VariantScoreAnalysis.Unavailable("Cannot launch Rscript. Set --rscript FILE and install the archived GenABEL package");}
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("GenABEL timed out; inspect upstream.log or increase --timeout-seconds");
        } finally {
            if (process.isAlive()) { process.descendants().forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();process.waitFor(); }
        }
        String last="No diagnostic from R";
        try(var lines=Files.newBufferedReader(log)) {
            for (String line;(line=lines.readLine())!=null;) {
                if (!line.isBlank()) last=line.strip();
                if (line.startsWith("WARNING. ")) warnings.add(line.substring(9));
            }
        }
        if (process.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(last);
        if (process.exitValue()!=0) throw new IOException(last+". Inspect upstream.log");
        var required=new ArrayList<>(List.of("polygenic.rds","residuals.tsv","fixed-effects.tsv","fit.tsv","runtime.tsv"));
        if (inverse) required.add("inverse.tsv");
        for (String n:required) if (!Files.isRegularFile(work.resolve(n)) || Files.size(work.resolve(n))==0)
            throw new IOException("GenABEL worker did not produce "+n);
        Files.delete(script);
    }
}