/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Adapter to the original published MendelianRandomization R package. */
final class MendelianRandomizationOriginal {
    private MendelianRandomizationOriginal() {}
    static final Set<String> OPERATIONS=Set.of("ivw-original","egger-original","median-original","mvivw-original","mvlasso-original");
    private static final String NAME="mendelian-randomization";
    private static final String SETUP="Install a supported edition with tools/literature/mendelianrandomization/install_original.py or supply --rscript PATH and --library DIR. See docs/literature/mendelianrandomization/ORIGINAL.md";
    static final String HELP="""
        mendelian-randomization ivw-original|egger-original|median-original|mvivw-original|mvlasso-original
          --input ASSOCIATIONS.tsv --out NEW [--library DIR] [--rscript PATH] [--require-version 0.7.0|0.9.0|0.10.0]
          --distribution normal|t-dist --alpha 0.05 [--exposure LABEL] [--outcome LABEL]
          Single-exposure TSV columns: variant_id, beta_exposure, se_exposure, beta_outcome, se_outcome.
          Optional effect_allele and other_allele columns must describe both effect estimates.
          IVW and Egger accept --ld TSV with variant_id row and column labels and signed effect-allele correlations.
          IVW and multivariable IVW accept --model default|fixed|random.
          Median accepts --weighting weighted|penalized|simple [--iterations 10000] [--seed 314159265].
          Multivariable TSV adds exposure, with one row for each variant and exposure. Outcomes and optional
          alleles must agree across exposures. The first appearance of each exposure sets the model order.
          Multivariable lasso accepts --lambda POSITIVE and --orientate INDEX (one-based).
          Estimates, warnings, original S4 input and result objects, model details and selected lasso variants
          are retained. A single-SNP IVW fit uses the original package's ratio branch.
        """;

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);return 0;
        }
        try {
            var allowed=new HashSet<>(Set.of("input","out","rscript","library","require-version","timeout-seconds","distribution","alpha","outcome"));
            if (!op.startsWith("mv")) allowed.add("exposure");
            switch(op) {
                case "ivw-original" -> allowed.addAll(List.of("model","ld"));
                case "egger-original" -> allowed.add("ld");
                case "median-original" -> allowed.addAll(List.of("weighting","iterations","seed"));
                case "mvivw-original" -> allowed.add("model");
                case "mvlasso-original" -> allowed.addAll(List.of("lambda","orientate"));
                default -> throw new IllegalArgumentException("Unknown original operation "+op);
            }
            var opts=FollowupSupport.options(args,allowed);
            return VariantScoreAnalysis.execute(NAME,op,opts,out,err,(dir,manifest,warnings)->fit(op,opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See "+NAME+" --help.");return 2;}
    }
    static void validate(Map<String,String> opts) {
        FollowupSupport.required(opts,"input");
        if (!Set.of("normal","t-dist").contains(opts.getOrDefault("distribution","normal"))) throw new IllegalArgumentException("Invalid distribution");
        if (!Set.of("default","fixed","random").contains(opts.getOrDefault("model","default"))) throw new IllegalArgumentException("Invalid model");
        if (!Set.of("simple","weighted","penalized").contains(opts.getOrDefault("weighting","weighted"))) throw new IllegalArgumentException("Invalid median weighting");
        double alpha=FollowupSupport.number(opts,"alpha",0.05);
        if (!(alpha>0 && alpha<1)) throw new IllegalArgumentException("Use 0 < alpha < 1");
        if (opts.containsKey("lambda") && !(FollowupSupport.finite(opts.get("lambda"),"lambda")>0)) throw new IllegalArgumentException("Use a positive lasso lambda");
        FollowupSupport.integer(opts,"iterations",10000,1,Integer.MAX_VALUE);
        FollowupSupport.integer(opts,"seed",314159265,0,Integer.MAX_VALUE);
        FollowupSupport.integer(opts,"orientate",1,1,Integer.MAX_VALUE);
        FollowupSupport.integer(opts,"timeout-seconds",900,1,86400);
    }

    private static void fit(String op,Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        validate(opts);
        Path input=Path.of(opts.get("input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Association input unavailable: "+input);
        Path ld=opts.containsKey("ld")?Path.of(opts.get("ld")).toAbsolutePath().normalize():null;
        var hashes=new LinkedHashMap<Path,String>();
        hashes.put(input,FollowupSupport.hash(input));
        if (ld!=null) hashes.put(ld,FollowupSupport.hash(ld));
        String exe=opts.getOrDefault("rscript",System.getenv().getOrDefault("MENDELIANRANDOMIZATION_RSCRIPT","Rscript"));
        if (exe.contains("/") || exe.contains("\\")) exe=Path.of(exe).toAbsolutePath().normalize().toString();
        String lib=opts.getOrDefault("library",System.getenv().getOrDefault("MENDELIANRANDOMIZATION_R_LIBRARY",""));
        if (!lib.isEmpty()) {
            Path path=Path.of(lib).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("R library unavailable at "+path+". "+SETUP);
            lib=path.toString();
        }
        Path scratch=Files.createDirectory(dir.resolve("worker"));
        try {
            Path associations=input;
            if (!op.startsWith("mv")) {
                var data=MendelianRandomizationData.read(input,ld);
                data.write(scratch);
                associations=scratch.resolve("instruments.tsv");
                manifest.put("variants",data.instruments().size());
            }
            Path driver=scratch.resolve("original.R");
            try(var in=MendelianRandomizationOriginal.class.getResourceAsStream("/org/jlinalg/cli/mendelianrandomization/original.R")) {
                if (in==null) throw new IOException("Missing packaged MendelianRandomization R bridge");
                Files.copy(in,driver);
            }
            var command=new ArrayList<>(List.of(exe,"--vanilla",driver.toAbsolutePath().toString(),op,
                    associations.toString(),ld==null?"":scratch.resolve("ld.tsv").toString(),lib,dir.toAbsolutePath().toString()));
            for(var e:opts.entrySet()) if (!Set.of("input","out","ld","rscript","library","timeout-seconds").contains(e.getKey())) {
                command.add(e.getKey());command.add(e.getValue());
            }
            Path log=dir.resolve("original.log");
            Process process;
            try {process=new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
            catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Could not start Rscript. "+SETUP);}
            try {
                process.getOutputStream().close();
                if (!process.waitFor(FollowupSupport.integer(opts,"timeout-seconds",900,1,86400),TimeUnit.SECONDS))
                    throw new IOException("Original MR exceeded --timeout-seconds. Reduce the workload or specify a longer timeout");
            } finally {
                if(process.isAlive()){OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();}
            }
            Path notes=dir.resolve("upstream-warnings.txt");
            if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
            if (process.exitValue()!=0) {
                String diagnostic;
                try(var lines=Files.lines(log)){diagnostic=String.join(" ",lines.limit(30).toList());}
                if (process.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(diagnostic+". "+SETUP);
                throw new IOException("Original MendelianRandomization fit failed. "+diagnostic);
            }
            for(String product:List.of("estimates.tsv","model.tsv","runtime.tsv","original-input.rds","original-fit.rds"))
                if(!Files.isRegularFile(dir.resolve(product)) || Files.size(dir.resolve(product))==0) throw new IOException("Missing original "+product);
            for(var h:hashes.entrySet()) if(!FollowupSupport.hash(h.getKey()).equals(h.getValue())) throw new IOException("Input changed during MR fit: "+h.getKey());
            manifest.put("signed_LD_supplied",ld!=null);
            manifest.put("original_runtime",Files.readAllLines(dir.resolve("runtime.tsv")));
        } finally {FollowupSupport.removeTree(scratch);}
    }
}
