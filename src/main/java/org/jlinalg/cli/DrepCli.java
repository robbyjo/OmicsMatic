/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Typed entry points for the published dRep 2.6.2 workflows. */
final class DrepCli {
    private DrepCli() {}
    static final String HELP = """
        drep compare-original|dereplicate-original --genomes LIST --out NEW
          [--runtime-dir DIR] [--algorithm ANImf|fastANI] [--processors N]
          [--primary-ani F --secondary-ani F --minimum-coverage F --coverage-method larger|total]
          [--linkage average|single|complete|weighted|median|centroid|ward] [--timeout-seconds N]
        dereplicate-original also accepts:
          [--genome-info FILE | --ignore-genome-quality true] [--min-length BP]
          [--completeness PERCENT --contamination PERCENT] [--checkm-method lineage_wf|taxonomy_wf]
          [--completeness-weight X --contamination-weight X --strain-weight X --n50-weight X --size-weight X]
        LIST contains one FASTA path per line, relative to the list or absolute. The original
        defaults are ANImf, 0.90 primary ANI, 0.99 secondary ANI and 0.10 coverage.
        Local native commands: genome-info, filter, primary-clusters, secondary-clusters and choose.
        See docs/literature/drep/ADAPTER.md for runtime restoration and original output tables.
        """;
    static final Set<String> NATIVE = Set.of("choose","genome-info","filter","primary-clusters","secondary-clusters");
    private static final Set<String> COMMON = Set.of("out","runtime-dir","genomes","algorithm","processors",
        "primary-ani","secondary-ani","minimum-coverage","coverage-method","linkage","timeout-seconds");
    private static final Set<String> FILTER = Set.of("genome-info","ignore-genome-quality","min-length","completeness",
        "contamination","checkm-method","completeness-weight","contamination-weight","strain-weight","n50-weight","size-weight");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("-h","--help","help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        if (NATIVE.contains(op)) return DrepNativeCli.run(args, out, err);
        try {
            boolean dereplicate = op.equals("dereplicate-original");
            if (!dereplicate && !op.equals("compare-original")) throw new IOException("Unknown drep command " + op);
            Set<String> allowed = new HashSet<>(COMMON);
            if (dereplicate) allowed.addAll(FILTER);
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"drep-" + op,(stage,manifest) -> {
                List<String> warnings = new ArrayList<>();
                Path scratch = null;
                try {
                    List<String> flags = flags(opts);
                    scratch = Files.createTempDirectory("omicsmatic-drep-");
                    Map<String,Object> run = DrepOriginal.run(opts, flags, dereplicate, scratch, stage, warnings);
                    manifest.put("analysis", run);
                } catch (NoSuchFileException unavailable) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + unavailable.getMessage() + ". See ADAPTER.md and retry in a new directory.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Inspect runtime.log when present and retry in a new directory.");
                } finally {
                    if (scratch != null) FollowupSupport.removeTree(scratch);
                    if (code[0] != 0) {
                        for (String name : DrepOutputs.PRODUCTS) FollowupSupport.removeTree(stage.resolve(name));
                    }
                }
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed" : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(
                    Map.of("status",status,"exit_code",code[0],"operation",op,"release","2.6.2")) + "\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"), String.join("\n\n",warnings) + "\n");
            });
            if (code[0] == 0) out.println("Wrote dRep results to " + opts.get("out"));
            Path warningFile = Path.of(opts.get("out"),"WARNINGS.md");
            if (Files.isRegularFile(warningFile)) err.print(Files.readString(warningFile));
            return code[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See drep --help.");
            return 2;
        }
    }

    static List<String> flags(Map<String,String> opts) throws IOException {
        List<String> flags = new ArrayList<>();
        String algorithm = choice(opts,"algorithm","ANImf","fastANI","ANImf");
        add(flags,"--S_algorithm",algorithm);
        String coverage = choice(opts,"coverage-method","larger","larger","total");
        if (algorithm.equals("fastANI") && coverage.equals("total"))
            throw new IOException("fastANI in dRep 2.6.2 supports only larger coverage");
        add(flags,"-cm",coverage);
        add(flags,"--clusterAlg",choice(opts,"linkage","average","average","single","complete","weighted","median","centroid","ward"));
        add(flags,"-p",Integer.toString(FollowupSupport.integer(opts,"processors",6,1,Integer.MAX_VALUE)));
        if (opts.containsKey("timeout-seconds")) FollowupSupport.integer(opts,"timeout-seconds",1,1,Integer.MAX_VALUE);
        number(opts,flags,"primary-ani","-pa",1);
        number(opts,flags,"secondary-ani","-sa",1);
        number(opts,flags,"minimum-coverage","-nc",1);
        number(opts,flags,"min-length","-l",Double.MAX_VALUE);
        number(opts,flags,"completeness","-comp",100);
        number(opts,flags,"contamination","-con",Double.MAX_VALUE);
        boolean ignore = FollowupSupport.bool(opts,"ignore-genome-quality",false);
        if (ignore && Set.of("genome-info","completeness","contamination","checkm-method","completeness-weight",
                "contamination-weight","strain-weight").stream().anyMatch(opts::containsKey))
            throw new IOException("--ignore-genome-quality true conflicts with quality tables, quality filters and quality-dependent scoring");
        if (ignore) flags.add("--ignoreGenomeQuality");
        if (opts.containsKey("checkm-method")) {
            if (opts.containsKey("genome-info")) throw new IOException("--checkm-method applies when running CheckM without --genome-info");
            add(flags,"--checkM_method",choice(opts,"checkm-method","lineage_wf","lineage_wf","taxonomy_wf"));
        }
        for (var weight : Map.of("completeness-weight","-comW","contamination-weight","-conW","strain-weight","-strW",
                "n50-weight","-N50W","size-weight","-sizeW").entrySet()) {
            if (opts.containsKey(weight.getKey())) {
                FollowupSupport.number(opts,weight.getKey(),0);
                add(flags,weight.getValue(),opts.get(weight.getKey()));
            }
        }
        return flags;
    }

    private static void number(Map<String,String> opts,List<String> flags,String key,String flag,double max) throws IOException {
        if (!opts.containsKey(key)) return;
        double value = FollowupSupport.number(opts,key,0);
        if (value < 0 || value > max) throw new IOException("--" + key + " is outside its supported range");
        add(flags,flag,opts.get(key));
    }
    private static String choice(Map<String,String> opts,String key,String fallback,String... allowed) throws IOException {
        String value = opts.getOrDefault(key,fallback);
        if (!List.of(allowed).contains(value)) throw new IOException("--" + key + " must be one of " + String.join(", ",allowed));
        return value;
    }
    private static void add(List<String> args,String key,String value) {
        args.add(key);
        args.add(value);
    }
}
