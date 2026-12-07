/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class TracerCli {
    private TracerCli() {}
    static final String HELP = """
        Posterior trace diagnostics using Tracer 1.7 statistical definitions
        tracer summarize (--log FILE[.gz] | --logs FILE_LIST) --out NEW
          [--burnin-states N] [--parameters FILE] [--combine true|false] [--ess-threshold X]
        List files contain one chain path or parameter name per line. Relative chain paths
        resolve from the list directory. Burn-in defaults to floor(last state/10) per chain,
        then counts floor(burn-in/state spacing) rows. Combined summaries concatenate the
        retained chains in list order where their full headers, types and sampling steps match.
        Outputs: summary.tsv, frequencies.tsv, chains.tsv and optional ess-check.tsv.
        An ESS threshold checks retained sample precision. Inspect traces and compare chains
        to assess mixing and convergence.
        """;
    private static final Set<String> OPTIONS = Set.of("log", "logs", "parameters", "burnin-states", "out",
            "combine", "ess-threshold");

    static int run(String[] args, PrintStream stdout, PrintStream stderr) {
        if (args.length == 0 || args.length == 1 && Set.of("--help","-h","help").contains(args[0])) {
            stdout.print(HELP + TracerPlot.HELP);
            return 0;
        }
        if (args[0].equals("plot")) return TracerPlot.run(Arrays.copyOfRange(args,1,args.length), stdout, stderr);
        try {
            if (!args[0].equals("summarize")) throw new IllegalArgumentException("Unknown tracer command: " + args[0]);
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), OPTIONS);
            int[] code = {0};
            FollowupSupport.transaction(options,"tracer-summarize",(stage,manifest) -> {
                Path products = Files.createDirectory(stage.resolve("products"));
                var warnings = new ArrayList<String>();
                try {
                    summarize(options, products, manifest, warnings);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. Restore the missing trace or selection file: " + missing.getFile());
                } catch (Exception error) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + error.getMessage() + ". Check the input log or options and use a new output directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(products)) {
                        for (Path file : files.toList()) Files.move(file,stage.resolve(file.getFileName()));
                    }
                }
                FollowupSupport.removeTree(products);
                String status = code[0]==3 ? "skipped" : code[0]==2 ? "failed" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),
                        new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),
                        "# Tracer diagnostics\n\n" + String.join("\n\n", warnings) + "\n");
            });
            Path result = Path.of(options.get("out"));
            if (Files.isRegularFile(result.resolve("WARNINGS.md"))) stderr.print(Files.readString(result.resolve("WARNINGS.md")));
            if (code[0]==0) stdout.println("Wrote Tracer summaries to " + result);
            return code[0];
        } catch (Exception e) {
            stderr.println("FAIL2. " + e.getMessage() + ". See tracer --help.");
            return 2;
        }
    }

    private static List<String> selected(Map<String,String> opts, List<TracerChain> chains) throws IOException {
        LinkedHashSet<String> names = new LinkedHashSet<>();
        if (opts.containsKey("parameters")) {
            for (String value : Files.readAllLines(Path.of(opts.get("parameters")))) {
                if (value.isBlank()) continue;
                if (!names.add(value)) throw new IOException("Duplicate selected parameter: " + value);
            }
            if (names.isEmpty()) throw new IOException("Empty parameter selection");
            for (String name : names)
                for (TracerChain chain : chains)
                    if (!chain.names().contains(name)) throw new IOException("No trace " + name + " in " + chain.path);
        } else for (TracerChain chain : chains) names.addAll(chain.names());
        return List.copyOf(names);
    }

    private static String incompatible(TracerChain first, TracerChain next) {
        if (first.step != next.step) return "different sampling steps";
        if (!first.names().equals(next.names())) return "different trace names or order";
        for (String name : first.names()) if (first.type(name) != next.type(name)) return "different types for " + name;
        return "";
    }

    private static void summarize(Map<String,String> opts, Path products, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        var identities = new LinkedHashMap<String,String>();
        for (String key : List.of("logs", "parameters"))
            if (opts.containsKey(key)) identities.put(Path.of(opts.get(key)).toAbsolutePath().toString(),
                    FollowupSupport.hash(Path.of(opts.get(key))));
        List<TracerChain> chains = new ArrayList<>();
        Long burn = TracerChain.burnin(opts);
        for (Path path : TracerChain.inputs(opts)) {
            TracerChain chain = TracerChain.read(path, burn);
            chains.add(chain);
            identities.put(chain.path.toString(),chain.sha256);
        }
        List<String> parameters = selected(opts, chains);
        boolean combine = FollowupSupport.bool(opts,"combine",true) && chains.size()>1;
        var first = chains.get(0);
        if (combine) {
            for (TracerChain chain : chains) {
                String reason = incompatible(first, chain);
                if (reason.isEmpty()) continue;
                if (opts.containsKey("combine"))
                    throw new IOException("Cannot combine these chains: " + reason + ". Use --combine false for separate summaries");
                warnings.add("Combined summary unavailable because the input logs have " + reason + ". Per-chain results are available.");
                combine = false;
                break;
            }
        }
        if (combine) {
            Map<String,Path> firstByDigest = new HashMap<>();
            for (TracerChain chain : chains) {
                Path prior = firstByDigest.putIfAbsent(chain.sha256, chain.path);
                if (prior != null) warnings.add("Combined input files are byte-identical: " + prior + " and " + chain.path
                        + ". Their retained draws are counted separately. Verify that they represent independently sampled chains before interpreting pooled ESS.");
            }
        }
        Double threshold = opts.containsKey("ess-threshold") ? FollowupSupport.number(opts, "ess-threshold", 200) : null;
        if (threshold != null && threshold < 0) throw new IOException("ESS threshold must be nonnegative");
        try (var all=Files.newBufferedWriter(products.resolve("summary.tsv"));
             var freq=Files.newBufferedWriter(products.resolve("frequencies.tsv"));
             var index=Files.newBufferedWriter(products.resolve("chains.tsv"));
             var checks=threshold==null ? null : Files.newBufferedWriter(products.resolve("ess-check.tsv"))) {
            all.write(TracerStatistics.HEADER + "\n");
            freq.write(TracerStatistics.FREQ_HEADER + "\n");
            index.write("chain\tpath\tsha256\ttotal\tburnin_states\tdiscarded\tretained\tstep\tfirst_retained_state\tlast_state\n");
            if (checks!=null) checks.write("chain\tparameter\tess\tthreshold\tstrictly_greater\n");
            for (int i=0;i<chains.size();i++) {
                TracerChain chain=chains.get(i);
                String id="chain"+(i+1);
                long[] states=chain.sampleStates();
                if (chain.path.toString().matches("(?s).*[\\t\\r\\n].*")) throw new IOException("Cannot encode chain path containing tabs or line breaks");
                index.write(String.join("\t",id,chain.path.toString(),chain.sha256,Integer.toString(chain.total),
                        Long.toString(chain.burninStates),Integer.toString(chain.discarded),Integer.toString(chain.retained()),
                        Long.toString(chain.step),Long.toString(states[0]),Long.toString(states[states.length-1]))+"\n");
                for (String parameter : parameters) if (chain.names().contains(parameter))
                    write(TracerStatistics.analyse(id,parameter,chain.type(parameter),chain.values(parameter),
                            chain.categoryLabels(parameter),chain.step),all,freq,checks,threshold,warnings);
            }
            if (combine) {
                for (String name : parameters) {
                    List<String> labels=first.categoryLabels(name);
                    if (first.type(name)==TracerChain.Type.CATEGORICAL &&
                            chains.stream().anyMatch(c -> !c.categoryLabels(name).equals(labels))) {
                        warnings.add("Combined categorical trace " + name + " omitted. Tracer combines integer codes using the first chain’s labels, and the input codebooks differ. Use the per-chain category frequencies.");
                        continue;
                    }
                    int count=0;
                    for (TracerChain c:chains) count=Math.addExact(count,c.retained());
                    double[] values=new double[count];
                    int offset=0;
                    for (TracerChain chain:chains) {
                        double[] v=chain.values(name);
                        System.arraycopy(v,0,values,offset,v.length);
                        offset+=v.length;
                    }
                    write(TracerStatistics.analyse("combined",name,first.type(name),values,labels,first.step),
                            all,freq,checks,threshold,warnings);
                }
            }
        }
        for (var input : identities.entrySet()) if (!FollowupSupport.hash(Path.of(input.getKey())).equals(input.getValue()))
            throw new IOException("Input changed during trace analysis: " + input.getKey());
        manifest.put("scientific_input_sha256",identities);
        manifest.put("analysis",Map.of("chain_count",chains.size(),"parameters",parameters,"combined",combine,
                "statistical_definition","Tracer 1.7.2 core trace summary","interval_probability",0.95));
    }

    private static void write(TracerStatistics.Outcome row, Writer out, Writer freq, Writer check,
                              Double threshold, List<String> warnings) throws IOException {
        out.write(row.summary()+"\n");
        for (String category:row.frequencies()) freq.write(category+"\n");
        if (check==null && row.warning().isEmpty()) return;
        String[] result=row.summary().split("\t",-1);
        if (!row.warning().isEmpty()) warnings.add(result[0]+" / "+result[1]+". "+row.warning());
        if (check!=null) {
            String ess=result[22];
            check.write(String.join("\t",result[0],result[1],ess,Double.toString(threshold),
                    ess.equals("NA") ? "NA" : Boolean.toString(Double.parseDouble(ess)>threshold))+"\n");
        }
    }
}
