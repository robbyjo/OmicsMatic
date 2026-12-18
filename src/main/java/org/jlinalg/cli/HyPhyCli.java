/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** P017 all-branch BUSTED, full-codon model readback and family-table checks. */
public final class HyPhyCli {
    private HyPhyCli() {}
    private static final String HELP="""
            hyphy busted --alignment codons.fa --tree family.nwk --runtime DIR --out NEW
              [--tree-origin protein|codon|unspecified] [--seed N] [--timeout-seconds N]
            hyphy summarize --json fit.json --out NEW
            hyphy screen --stats FESNov_fams_stats.tab --out NEW
            Use HyPhy 2.5.14 and matching templates. See docs/literature/hyphy/install.py.
            One standard-code alignment and an unannotated tree with the same identifiers.
            The two Java-only readers do not perform model fitting.
            WARNING. Compare the unrounded full-codon dN/dS estimate. P017 Results and README
            use <0.5, while Methods exclude >0.5. These are separate from the BUSTED test.
            SKIP3. Supply missing inputs or install the pinned runtime if allowed. Otherwise skip.
            FAIL2. Check the frame, tree, model and options. See docs/literature/hyphy.md.
            """;

    public static int run(String[] args) { return run(args,System.out,System.err); }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length<=2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        List<String> warnings=new ArrayList<>();
        int[] exit={0};
        try {
            String mode=args[0];
            var inputs=switch(mode) {
                case "busted" -> List.of("alignment","tree");
                case "summarize" -> List.of("json");
                case "screen" -> List.of("stats");
                default -> throw new IllegalArgumentException("Choose busted, summarize or screen");
            };
            var allowed=new HashSet<>(inputs);
            allowed.add("out");
            if (mode.equals("busted")) allowed.addAll(List.of("runtime","tree-origin","seed","timeout-seconds"));
            var options=options(Arrays.copyOfRange(args,1,args.length),allowed);
            for (String input:inputs) required(options,input);
            if (mode.equals("busted")) required(options,"runtime");
            transaction(Map.of("out",required(options,"out")),"hyphy "+mode,(root,manifest)->{
                manifest.put("options",options);
                var stage=Files.createDirectory(root.resolve("run"));
                String status;
                try {
                    Map<String,Path> files=new TreeMap<>();
                    Map<String,String> hashes=new TreeMap<>();
                    for (String name:inputs) {
                        Path path=Path.of(FollowupSupport.required(options,name));
                        if (!Files.isRegularFile(path) || !Files.isReadable(path))
                            throw new NoSuchFileException("Supply readable --"+name);
                        hashes.put(name,FollowupSupport.hash(path));
                        files.put(name,path);
                    }
                    manifest.put("input_sha256",hashes);
                    warnings.add("WARNING. This checks one dN/dS criterion. Results and README require <0.5. "
                            +"Methods discard >0.5. Check both flags. Do not infer family inclusion or selection from a flag.");
                    Map<String,Long> metrics=switch(mode) {
                        case "busted" -> HyPhyRun.run(options,files,stage,warnings,manifest);
                        case "summarize" -> {
                            warnings.add("Reading an existing fit. Confirm the engine and input provenance independently.");
                            yield HyPhyResult.write(files.get("json"),stage,warnings,null);
                        }
                        default -> HyPhyScreen.run(files.get("stats"),stage,warnings);
                    };
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    status="completed";
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Supply readable inputs and pinned dependencies or skip. For Linux see hyphy/install.py. ":"FAIL2. Check inputs, runtime versions and options. ")+
                            message(ex)+". See hyphy --help and retry in a fresh directory.");
                    Path log=stage.resolve("hyphy.log");
                    if (Files.isRegularFile(log)) {
                        Files.move(log,root.resolve("hyphy.log"));
                        warnings.add("Check hyphy.log. Any partial fit has been discarded.");
                    }
                }
                if (exit[0]==0) {
                    try (var files=Files.list(stage)) {
                        for (Path p:files.toList()) Files.move(p,root.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(stage);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# hyphy "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See hyphy --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
