/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Source package Kernel SHAP explanations on an explicit, user-selected prediction scale. */
final class KernelShapOriginalCli {
    static final String HELP = """
            kernelshap explain-original (--model coefficients.tsv | --model-rds TRUSTED_FILE)
              --data FILE --background FILE --out NEW [--weights FILE] [--link identity|logit]
              [--predict-type link|response] [--lambda lambda.min|lambda.1se] [--model-package NAME]
              [--method auto|exact|hybrid|sampling] [--hybrid-degree D] [--paired true]
              [--m EVEN] [--max-iter 100] [--tol 0.005] [--seed N] [--version 0.9.1]
              [--r-library DIR] [--rscript PATH] [--timeout-seconds 86400]
            Data and background TSVs start with sample, followed by numeric features. Weights are sample,weight.
            Coefficients start with feature, then one column per model output; include a row named (Intercept).
            Portable identity reports linear predictors; logit returns probabilities via the inverse-logit.
            Use --model-rds only for trusted R models. cv.glmnet defaults to lambda.min on the link scale.
            Output: shap.tsv (sample, output, feature, shap, se), predictions.tsv, diagnostics.tsv, settings.tsv.
            WARNINGS.md identifies incomplete convergence, skipped dependencies and model/input errors.
            """;
    private static final String SOURCE = "40bf27daf89d10771e2541853baa56377455141b5187186cf239878f268b359c";
    private static final String SETUP = "Install kernelshap 0.9.1 and its dependencies with "
            + "tools/literature/kernelshap/runtime_install.py, then select --r-library DIR and --rscript PATH. "
            + "See docs/literature/kernelshap/ORIGINAL.md.";

    private KernelShapOriginalCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP); return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("model","model-rds","data","background","weights","link",
                    "predict-type","lambda","model-package","method","hybrid-degree","paired","m","max-iter","tol","seed",
                    "r-library","rscript","version","timeout-seconds","out"));
            return VariantScoreAnalysis.execute("kernelshap","explain-original",opts,out,err,
                    (work,manifest,warnings)->explain(opts,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See kernelshap explain-original --help.");
            return 2;
        }
    }

    private static void explain(Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        boolean rds=opts.containsKey("model-rds");
        if (rds==opts.containsKey("model")) throw new IOException("Supply one of --model or --model-rds");
        if (rds && opts.containsKey("link")) throw new IOException("Use --predict-type for an RDS model's prediction scale");
        if (!rds && (opts.containsKey("predict-type")||opts.containsKey("lambda")||opts.containsKey("model-package")))
            throw new IOException("--predict-type, --lambda and --model-package apply only to --model-rds");
        String link=choice(opts,"link","identity","identity","logit");
        String method=choice(opts,"method","auto","auto","exact","hybrid","sampling");
        String version=choice(opts,"version","0.9.1","0.9.1");
        String pred=choice(opts,"predict-type","","","link","response");
        String lambda=choice(opts,"lambda","","","lambda.min","lambda.1se");
        String pkg=opts.getOrDefault("model-package","");
        if (!pkg.isEmpty() && !pkg.matches("[A-Za-z][A-Za-z0-9.]*")) throw new IOException("Invalid standard R --model-package name");
        if (!opts.getOrDefault("paired","true").equals("true")) throw new IOException("Original kernelshap always samples complementary pairs; choose --paired true");
        int degree=FollowupSupport.integer(opts,"hybrid-degree",-1,-1,Integer.MAX_VALUE);
        if (opts.containsKey("hybrid-degree") && (degree<0 || method.equals("sampling") && degree!=0))
            throw new IOException("Use a nonnegative --hybrid-degree, or degree 0 for sampling");
        int m=FollowupSupport.integer(opts,"m",0,0,Integer.MAX_VALUE);
        if (opts.containsKey("m") && (m<=0 || m%2!=0)) throw new IOException("Supply a positive, even --m for paired coalition sampling");
        int iter=FollowupSupport.integer(opts,"max-iter",100,1,Integer.MAX_VALUE);
        int seed=FollowupSupport.integer(opts,"seed",-1,-1,Integer.MAX_VALUE);
        if (opts.containsKey("seed") && seed<0) throw new IOException("Supply a nonnegative --seed");
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,604800);
        double tol=FollowupSupport.number(opts,"tol",0.005);
        if (!Double.isFinite(tol) || tol<=0) throw new IOException("Supply a finite positive --tol");
        var files=new LinkedHashMap<String,Path>();
        String modelKey=rds?"model-rds":"model";
        for(String name:List.of(modelKey,"data","background")) files.put(name,input(FollowupSupport.required(opts,name)));
        if (opts.containsKey("weights")) files.put("weights",input(opts.get("weights")));
        var hashes=new LinkedHashMap<String,String>();
        for(var f:files.entrySet()) hashes.put(f.getKey(),FollowupSupport.hash(f.getValue()));
        manifest.put("input_sha256",hashes); manifest.put("original_package","kernelshap "+version);
        manifest.put("reference_source_sha256",SOURCE);
        String lib=opts.getOrDefault("r-library",System.getenv().getOrDefault("KERNELSHAP_R_LIBRARY",""));
        if (!lib.isBlank()) {
            Path path=Path.of(lib).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Missing requested R library. "+SETUP);
            lib=path.toString();
        }
        String r=opts.getOrDefault("rscript",System.getenv().getOrDefault("KERNELSHAP_RSCRIPT","Rscript"));
        if (r.contains("/") || r.contains("\\")) r=Path.of(r).toAbsolutePath().normalize().toString();
        Path stage=Files.createTempDirectory(work,".original-");
        try {
            Path bridge=stage.resolve("original.R");
            try(var resource=KernelShapOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/kernelshap/original.R")) {
                if (resource==null) throw new IOException("Packaged original.R missing. Restore the application JAR");
                Files.copy(resource,bridge);
            }
            Path log=work.getParent().resolve("original.log");
            var command=new ArrayList<>(List.of(r,"--vanilla",bridge.toString(),lib,files.get(modelKey).toString(),
                    rds?"rds":"coefficients",files.get("data").toString(),files.get("background").toString(),
                    files.containsKey("weights")?files.get("weights").toString():"",link,pred,lambda,pkg,method,
                    degree<0?"":Integer.toString(degree),m==0?"":Integer.toString(m),Double.toString(tol),
                    Integer.toString(iter),seed<0?"":Integer.toString(seed),work.toAbsolutePath().toString(),version));
            Process process;
            try {
                process=new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
            } catch(IOException e) { throw new VariantScoreAnalysis.Unavailable("Rscript could not start: "+e.getMessage()+". "+SETUP); }
            try {
                process.getOutputStream().close();
                if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original R fit timed out. Check original.log, select hybrid sampling for many features, or raise --timeout-seconds");
            } finally {
                if (process.isAlive()) { OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly); process.destroyForcibly(); }
            }
            if (process.exitValue()!=0) {
                var tail=new ArrayDeque<String>();
                try(var lines=Files.lines(log)) { lines.filter(line->!line.isBlank()).forEach(line->{
                    if(tail.size()==6)tail.removeFirst();tail.addLast(line.strip().substring(0,Math.min(500,line.strip().length())));
                }); }
                String detail=String.join(" ",tail);
                if (process.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail+". "+SETUP);
                throw new IOException("Original kernelshap/predict failed. "+detail+". Inspect original.log and check feature names, model prediction interface, and sampling settings");
            }
            for(String name:List.of("shap.tsv","predictions.tsv","diagnostics.tsv","settings.tsv"))
                if (!Files.isRegularFile(work.resolve(name)) || Files.size(work.resolve(name))==0)
                    throw new IOException("Original R returned without "+name+". Inspect original.log");
            Path notes=work.resolve("source-warnings.txt");
            if(Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
            for(var f:files.entrySet()) if (!hashes.get(f.getKey()).equals(FollowupSupport.hash(f.getValue())))
                throw new IOException("Input changed during the explanation: "+f.getKey()+". Retry with an immutable input");
        } finally { FollowupSupport.removeTree(stage); }
    }

    private static String choice(Map<String,String> opts,String name,String defaultValue,String... values) throws IOException {
        String value=opts.getOrDefault(name,defaultValue);
        if (!List.of(values).contains(value)) throw new IOException("Choose --"+name+" from "+String.join(", ",values));
        return value;
    }

    private static Path input(String s) throws IOException {
        Path p=Path.of(s).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new IOException("Missing input file "+s);
        return p;
    }
}
