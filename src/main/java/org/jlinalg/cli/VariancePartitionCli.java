/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class VariancePartitionCli {
    static final String HELP="""
            variance-partition --method single --matrix features.tsv --samples metadata.tsv
              --predictor numeric_column [--transform identity|log2p1] --out NEW_DIR
            variance-partition --method fractions|dream-counts --matrix features.tsv --samples metadata.tsv
              --formula '~ study_arm * study_week + (1|PID)' --out NEW_DIR
              [--reference study_arm=Y] [--factors PID,study_arm] [--r-library DIR] [--rscript PATH]
              fractions uses variancePartition 1.33.11 on normalized input. Optional --weights matrix.tsv.
              dream-counts uses 1.24.0 on counts. Specify --coefficients name1,name2 [--span 0.8].
              Matrix and metadata begin with feature and sample respectively. See docs/variance-partition.md.
            """;
    private static final Set<String> COMMON=Set.of("method","matrix","samples","out");
    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) { super(message); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            Set<String> allowed=new HashSet<>(COMMON);
            allowed.addAll(List.of("predictor","transform","formula","reference","factors","r-library","rscript","timeout-minutes","weights","coefficients","span"));
            Map<String,String> opts=options(args,allowed);
            String method=required(opts,"method");
            allowed=new HashSet<>(COMMON);
            if (method.equals("single")) allowed.addAll(List.of("predictor","transform"));
            else if (Set.of("fractions","dream-counts").contains(method)) {
                allowed.addAll(List.of("formula","reference","factors","r-library","rscript","timeout-minutes"));
                if (method.equals("fractions")) allowed.add("weights"); else allowed.addAll(List.of("coefficients","span"));
            } else throw new IOException("Unknown method "+method);
            if (!allowed.containsAll(opts.keySet())) throw new IOException("Option incompatible with "+method);
            int[] rc={0};
            externalTransaction(opts,"variance-partition",(dir,manifest)->{
                var hashes=new LinkedHashMap<Path,String>(); var warnings=new ArrayList<String>();
                Path work=Files.createDirectory(dir.resolve("work")), results=Files.createDirectory(work.resolve("results"));
                try {
                    Path matrix=input(opts,"matrix",hashes), samples=input(opts,"samples",hashes);
                    if (method.equals("single")) {
                        String transform=opts.getOrDefault("transform","identity");
                        if (!Set.of("identity","log2p1").contains(transform)) throw new IOException("Unknown predictor transform.");
                        int skipped=SinglePredictorFractions.write(matrix,samples,required(opts,"predictor"),transform.equals("log2p1"),results.resolve("fractions.tsv"));
                        if (skipped>0) warnings.add(skipped+" features have undefined fractions. Inspect sample counts and predictor and response variation.");
                    } else {
                        Path weights=opts.containsKey("weights") ? input(opts,"weights",hashes) : null;
                        runR(opts,method,matrix,samples,weights,work,results,dir);
                        Path notices=results.resolve("warnings.txt");
                        if (Files.exists(notices)) warnings.add(Files.readString(notices).strip());
                    }
                    RegenieRuntime.verify(hashes); Files.move(results,dir.resolve("results"));
                } catch (Exception e) {
                    rc[0]=e instanceof Missing ? 3 : 2;
                    warnings.add((rc[0]==3?"SKIPPED. ":"ERROR. ")+e.getMessage());
                } finally {
                    try(var paths=Files.walk(work)) { for(Path p:paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p); }
                }
                var sources=new LinkedHashMap<String,String>();hashes.forEach((p,h)->sources.put(p.toString(),h));
                manifest.put("source_sha256",sources);
                manifest.put("analysis_status",rc[0]==3?"skipped":rc[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings");
                if (!warnings.isEmpty()) {
                    String text="WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n",warnings)+"\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),text); err.print(text);
                }
            });
            return rc[0];
        } catch(Exception e) { err.println("ERROR. "+e.getMessage());return 2; }
    }

    private static Path input(Map<String,String> opts,String key,Map<Path,String> hashes) throws IOException {
        Path p=Path.of(required(opts,key)).toRealPath();hashes.put(p,hash(p));return p;
    }

    private static void runR(Map<String,String> opts,String method,Path matrix,Path samples,Path weights,
                             Path work,Path results,Path dir) throws Exception {
        String version=method.equals("fractions")?"1.33.11":"1.24.0";
        Path script=work.resolve("variance-partition.R");
        try(var resource=VariancePartitionCli.class.getResourceAsStream("variance-partition.R")) {
            if(resource==null) throw new IOException("Packaged R workflow is missing.");
            Files.copy(resource,script);
        }
        double span=number(opts,"span",0.8);
        if (!(span>0 && span<=1)) throw new IOException("Use a voom span in (0,1].");
        String library=opts.getOrDefault("r-library","");
        if (!library.isEmpty() && !Files.isDirectory(Path.of(library))) throw new Missing("Install variancePartition "+version+" and provide its parent R library with --r-library.");
        int timeout=integer(opts,"timeout-minutes",120,1,1440);
        List<String> cmd=List.of(executable(opts.getOrDefault("rscript","Rscript")),"--vanilla",script.toString(),
                method,matrix.toString(),samples.toString(),required(opts,"formula"),opts.getOrDefault("reference",""),
                opts.getOrDefault("factors",""),weights==null?"":weights.toString(),method.equals("dream-counts")?required(opts,"coefficients"):"",
                Double.toString(span),library.isEmpty()?"":Path.of(library).toRealPath().toString(),results.toString());
        var pb=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("R.log").toFile());
        pb.environment().put("OPENBLAS_NUM_THREADS","1"); pb.environment().put("OMP_NUM_THREADS","1");
        Process proc;
        try {proc=pb.start();} catch(IOException e){throw new Missing("Install R and select its executable with --rscript.");}
        try {
            if (!proc.waitFor(timeout,TimeUnit.MINUTES)) throw new IOException("R timed out. Inspect R.log and retry in a new directory.");
            if (proc.exitValue()==3) throw new Missing("Install the "+version+" library and compatible dependencies listed in R.log and docs/variance-partition.md.");
            if (proc.exitValue()!=0) throw new IOException("The model failed. Inspect R.log for the input or model error and retry in a new directory.");
            if (!Files.isRegularFile(results.resolve(method.equals("fractions")?"fractions.tsv":"coefficients.tsv"))) throw new IOException("Upstream results are incomplete. Inspect R.log.");
        } finally {
            if(proc.isAlive()) { OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly();proc.waitFor(); }
        }
    }
}
