/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the released sccomp model and retains its original Stan draws. */
final class SccompOriginal {
    static final String HELP = """
        sccomp original (--counts TSV[.gz] | --proportions TSV[.gz]) --out NEW [--composition '~condition' --variability '~1']
          [--method pathfinder|hmc|variational --remove-outliers false --threshold 0.1
           --false-positive-rate 0.05 --max-sampling-iterations 20000 --cores 1 --seed 719
           --rscript FILE --r-library DIR --cmdstan DIR --timeout-seconds 86400]
          Counts require sample,cell_group,count and covariates. Proportions use a proportion
          column and the original continuous beta likelihood. Supply every sample-group pair.
          Read results.tsv, observations.tsv and WARNINGS.md. Original fit and Stan CSVs are
          under original/. posterior-draws.tsv.gz contains the two tested coefficient scales.
        """;
    private static final Path PREFIX = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","sccomp","2.0.0");
    private static final Set<String> OPTIONS = Set.of("counts","proportions","out","composition","variability","method","remove-outliers",
        "threshold","false-positive-rate","max-sampling-iterations","cores","seed","rscript","r-library","cmdstan","timeout-seconds");
    private SccompOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 && args[0].equals("--help")) {out.print(HELP); return 0;}
        try {
            if (!op.equals("original")) throw new IllegalArgumentException("Use sccomp original");
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("sccomp",op,o,out,err,(work,manifest,warnings)->analyze(o,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See sccomp original --help."); return 2;
        }
    }

    static Map<String,String> settings(Map<String,String> o) {
        var p=new LinkedHashMap<String,String>();
        String method=o.getOrDefault("method","pathfinder");
        if (!Set.of("pathfinder","hmc","variational").contains(method)) throw new IllegalArgumentException("Unknown --method");
        p.put("method",method);
        for (String key:List.of("composition","variability")) {
            String formula=o.getOrDefault(key,key.equals("composition")?"~condition":"~1").strip();
            if (!formula.startsWith("~") || !formula.matches("[A-Za-z0-9_. ~+:*()/|\\-]+"))
                throw new IllegalArgumentException("Invalid --"+key+". Use a one-sided design formula with named covariates");
            p.put(key,formula);
        }
        double threshold=FollowupSupport.number(o,"threshold",0.1), fpr=FollowupSupport.number(o,"false-positive-rate",0.05);
        if (!Double.isFinite(threshold) || threshold<0 || !(fpr>0 && fpr<1))
            throw new IllegalArgumentException("Use a nonnegative finite threshold and a false-positive rate between zero and one");
        p.put("threshold",String.valueOf(threshold));p.put("false-positive-rate",String.valueOf(fpr));
        p.put("remove-outliers",String.valueOf(FollowupSupport.bool(o,"remove-outliers",false)));
        p.put("cores",String.valueOf(FollowupSupport.integer(o,"cores",1,1,Integer.MAX_VALUE)));
        p.put("seed",String.valueOf(FollowupSupport.integer(o,"seed",719,1,Integer.MAX_VALUE)));
        p.put("max-sampling-iterations",String.valueOf(FollowupSupport.integer(o,"max-sampling-iterations",20000,1,Integer.MAX_VALUE)));
        return p;
    }

    private static void analyze(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var params=settings(o);
        if (o.containsKey("counts")==o.containsKey("proportions")) throw new IOException("Supply exactly one of --counts and --proportions");
        String scale=o.containsKey("counts")?"counts":"proportions";
        Path table=Path.of(FollowupSupport.required(o,scale)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(table)) throw new NoSuchFileException("Restore --"+scale+" TSV with sample,cell_group,"+(scale.equals("counts")?"count":"proportion")+" and design covariates");
        if (Files.size(table)==0) throw new IOException("Empty abundance table. Restore the sample-by-group input");
        params.put("input-scale",scale);
        manifest.put("abundance_sha256",FollowupSupport.hash(table));
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path preferred=PREFIX.resolve("bin/Rscript");
        String exe=o.getOrDefault("rscript",Files.isExecutable(preferred)?preferred.toString():"Rscript");
        if (o.containsKey("rscript")) {
            Path file=Path.of(exe).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)||!Files.isExecutable(file)) throw new VariantScoreAnalysis.Unavailable("Install R with sccomp 2.0.0 and select its executable using --rscript");
            exe=file.toString();
        }
        Path script=work.resolve("run.R");
        var cmd=new ArrayList<>(List.of(exe,"--vanilla",script.toString(),table.toRealPath().toString()));
        params.forEach((k,v)->{cmd.add(k);cmd.add(v);});
        var process=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(work.getParent().resolve("caller.log").toFile());
        if (o.containsKey("r-library")) {
            Path lib=Path.of(o.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore the library containing sccomp 2.0.0 and cmdstanr, or correct --r-library");
            process.environment().put("R_LIBS_USER",lib.toString());
        }
        if (o.containsKey("cmdstan")) {
            Path dir=Path.of(o.get("cmdstan")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(dir.resolve("makefile"))) throw new VariantScoreAnalysis.Unavailable("Restore CmdStan, then set --cmdstan to its installation directory");
            process.environment().put("CMDSTAN",dir.toString());
        } else if (exe.equals(preferred.toString()) && !process.environment().containsKey("CMDSTAN"))
            process.environment().put("CMDSTAN",PREFIX.resolve("bin/cmdstan").toString());
        Path bin=Path.of(exe).getParent();
        if (bin!=null) process.environment().put("PATH",bin+java.io.File.pathSeparator+process.environment().getOrDefault("PATH",""));
        for (String name:List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS")) process.environment().put(name,"1");
        try (var resource=SccompOriginal.class.getResourceAsStream("/org/jlinalg/sccomp/run.R")) {
            if (resource==null) throw new IOException("Restore the complete OmicsMatic JAR with the sccomp worker");
            Files.copy(resource,script);
        }
        manifest.put("parameters",params);manifest.put("sccomp_release","2.0.0");manifest.put("rscript",exe);
        int code;
        try {code=execute(process,timeout);} finally {Files.deleteIfExists(script);}
        if (code!=0) {
            String diagnostic="The original R/Stan analysis exited "+code+". Check caller.log, the design, and CmdStan installation";
            if (Files.isRegularFile(work.resolve("diagnosis.txt"))) diagnostic=Files.readString(work.resolve("diagnosis.txt")).strip();
            if (code==3) throw new VariantScoreAnalysis.Unavailable(diagnostic);
            throw new IOException(diagnostic);
        }
        for (String file:List.of("results.tsv","observations.tsv","posterior-draws.tsv.gz","fit-status.tsv","original/fit.rds",
                "original/stan-files.tsv","original/restore.R","runtime.tsv")) {
            Path path=work.resolve(file);
            if (!Files.isRegularFile(path) || Files.size(path)==0) throw new IOException("Original fit missing "+file+". Inspect caller.log");
        }
        Path report=work.resolve("warnings.txt");
        for (String line:Files.readAllLines(report)) if (!line.isBlank()) warnings.add("WARNING. "+line);
        Files.delete(report);
        long rejected=rejectedProposals(work.getParent().resolve("caller.log"));
        if (rejected>0) warnings.add("WARNING. Stan reported "+rejected+" invalid Metropolis proposal messages. Inspect their frequency in caller.log together with sampler-diagnostics.tsv before interpreting the fit.");
    }

    static long rejectedProposals(Path log) throws IOException {
        try (var lines=Files.lines(log)) {
            return lines.filter(line->line.contains("The current Metropolis proposal is about to be rejected")).count();
        }
    }

    private static int execute(ProcessBuilder builder,int timeout) throws Exception {
        Process child;
        try {child=builder.start();} catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. Install R, sccomp 2.0.0 and CmdStan, then select --rscript");
        }
        try {
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("sccomp exceeded --timeout-seconds. Review CPU allocation and caller.log, then increase the limit if needed");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                var descendants=OwnedProcesses.descendants(child).toList();descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
                for (var process:descendants) if (process.isAlive()) process.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }
}
