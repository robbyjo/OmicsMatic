/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class PolyfunCli {
    static final String HELP="""
            polyfun --method priors --sumstats FILE --reference-dir DIR [--q 100] [--allow-missing true] --out NEW_DIR
            polyfun --method calibrate --sumstats FILE --annotations PREFIX[,PREFIX...] --weights PREFIX
                    --panel PREFIX --source DIR --python PATH [--timeout-minutes 1440] --out NEW_DIR
            polyfun --method finemap --sumstats FILE --panel PLINK_PREFIX --chr N --start BP --end BP
                    --n SAMPLES --max-causal N --source DIR --python PATH [--r-library DIR] --out NEW_DIR
            Priors are globally rescaled using the dated 19-million-variant resource. See alleles.tsv before using signed statistics.
            Calibration runs the original odd/even regularized regression, bin LD scores and nonnegative bin regression.
            Fine-mapping uses the supplied local PLINK panel and requires effect-aligned Z and SNPVAR columns.
            """;
    static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) { super(message); }
    }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP);return 0; }
        try {
            var o=options(args,Set.of("method","sumstats","reference-dir","q","allow-missing","out","source","python","annotations",
                                      "weights","panel","timeout-minutes","chr","start","end","n","max-causal","r-library"));
            String method=required(o,"method");
            var allowed=new HashSet<>(Set.of("method","sumstats","out"));
            switch(method) {
                case "priors" -> allowed.addAll(List.of("reference-dir","q","allow-missing"));
                case "calibrate" -> allowed.addAll(List.of("annotations","weights","panel","source","python","timeout-minutes"));
                case "finemap" -> allowed.addAll(List.of("chr","start","end","n","max-causal","panel","source","python","timeout-minutes","r-library"));
                default -> throw new IOException("Unknown PolyFun method "+method);
            }
            if (!allowed.containsAll(o.keySet())) throw new IOException("Options incompatible with --method "+method);
            int[] status={0};
            externalTransaction(o,"polyfun",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                var warnings=new ArrayList<String>();
                var hashes=new LinkedHashMap<Path,String>();
                try {
                    Path result=Files.createDirectory(work.resolve("results"));
                    Path sum=track(Path.of(required(o,"sumstats")),hashes);
                    if (method.equals("priors")) {
                        Path refs=Path.of(required(o,"reference-dir")).toAbsolutePath();
                        for (var entry:PolyfunPrior.TABLES.entrySet()) {
                            Path p=refs.resolve(entry.getKey());
                            if (!Files.isRegularFile(p) || !hashes.get(track(p,hashes)).equals(entry.getValue()))
                                throw new Missing("Restore the two verified 2020 PolyFun prior Parquet files to --reference-dir. Check "+entry.getKey());
                        }
                        PolyfunPrior.extract(sum,refs,work,result,dir,integer(o,"q",100,1,Integer.MAX_VALUE),
                                             bool(o,"allow-missing",false),manifest,warnings);
                    } else PolyfunOriginal.run(method,o,sum,dir,result,hashes,manifest,warnings);
                    RegenieRuntime.verify(hashes);
                    var tracked=new LinkedHashMap<String,String>();hashes.forEach((k,v)->tracked.put(k.toString(),v));
                    manifest.put("input_sha256",tracked);manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warning");
                    Files.move(result,dir.resolve("results"));
                } catch(Exception e) {
                    status[0]=e instanceof Missing?3:2;
                    manifest.put("analysis_status",status[0]==3?"skipped-dependency-unavailable":"failed");
                    warnings.add((status[0]==3?"SKIPPED. ":"ERROR. ")+e.getMessage());
                } finally {
                    try(var files=Files.walk(work)) {
                        for (Path f:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(f);
                    }
                    if (!warnings.isEmpty()) {
                        String text="WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n",warnings)+"\n";
                        Files.writeString(dir.resolve("WARNINGS.md"),text);err.print(text);
                    }
                }
            });
            if (status[0]==0) out.println("PolyFun results written to "+o.get("out"));
            return status[0];
        } catch(Exception e) { err.println("ERROR. "+e.getMessage()+"\nSee polyfun --help.");return 2; }
    }
    static Path track(Path path,Map<Path,String> hashes) throws IOException {
        Path p=path.toRealPath();
        if (!Files.isRegularFile(p)) throw new IOException("Missing input file "+path);
        if (!hashes.containsKey(p)) hashes.put(p,hash(p));
        return p;
    }
    private PolyfunCli() {}
}
