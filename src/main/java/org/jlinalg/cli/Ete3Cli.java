/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** P017 gene-family alignment, checked codon projection and separate tree inference. */
public final class Ete3Cli {
    private Ete3Cli() {}
    private static final String HELP="""
            ete3 build --protein family.faa [--cds family.cds] --runtime DIR --out NEW
              --tree none|protein|codon [--fasttree FILE] [--timeout-seconds N]
            ete3 project --alignment aligned.faa --cds family.cds --out NEW
            Use full unique FASTA IDs and matched, ungapped standard-code DNA. No stops.
            build uses ETE 3.1.2 with Clustal Omega 1.2.4 and statAl. See ete3/install.py.
            WARNING. ETE emits a placeholder. Select protein (P017 README) or codon (Methods)
            for separate FastTree 2.1.11 inference. Supply --fasttree for these modes.
            project uses Java only. It checks unambiguous codons and preserves ambiguous ones.
            SKIP3. Supply the missing files or install the runtime if allowed. Otherwise skip.
            FAIL2. Correct identifiers, translation, options or inputs. See docs/literature/ete3.md.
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
            boolean build=mode.equals("build");
            if (!build && !mode.equals("project")) throw new IllegalArgumentException("Choose build or project");
            Set<String> allowed=build ? Set.of("protein","cds","runtime","tree","fasttree","timeout-seconds","out")
                                      : Set.of("alignment","cds","out");
            var options=options(Arrays.copyOfRange(args,1,args.length),allowed);
            var inputs=build ? List.of("protein","cds") : List.of("alignment","cds");
            required(options,inputs.get(0));
            if (!build) required(options,"cds");
            if (build) {
                required(options,"runtime");
                String tree=required(options,"tree");
                if (!Set.of("none","protein","codon").contains(tree))
                    throw new IllegalArgumentException("Choose --tree none, protein or codon");
                if (tree.equals("codon")) required(options,"cds");
                if (tree.equals("none") && options.containsKey("fasttree"))
                    throw new IllegalArgumentException("Remove --fasttree for --tree none");
                if (!tree.equals("none")) required(options,"fasttree");
            }
            transaction(Map.of("out",required(options,"out")),"ete3 "+mode,(root,manifest)->{
                manifest.put("options",options);
                var stage=Files.createDirectory(root.resolve("run"));
                String status;
                try {
                    Map<String,Path> files=new TreeMap<>();
                    Map<String,String> hashes=new TreeMap<>();
                    for (String name:inputs) {
                        if (!options.containsKey(name)) continue;
                        Path path=Path.of(FollowupSupport.required(options,name));
                        if (!Files.isRegularFile(path) || !Files.isReadable(path))
                            throw new NoSuchFileException("Supply readable --"+name);
                        hashes.put(name,FollowupSupport.hash(path));
                        files.put(name,path);
                    }
                    manifest.put("input_sha256",hashes);
                    Map<String,Long> metrics;
                    if (build) {
                        metrics=EteBuild.run(options,files,stage,warnings,manifest);
                    } else {
                        warnings.add("Projection only. Confirm that both inputs use the standard genetic code.");
                        metrics=EteAlignment.project(EteAlignment.read(files.get("alignment"),false,true),
                                EteAlignment.read(files.get("cds"),true,false),stage.resolve("codon.fa"),warnings);
                    }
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
                    warnings.add(0,(skip?"SKIP3. Supply readable inputs and pinned dependencies or skip. For Linux see ete3/install.py. ":"FAIL2. Check inputs, runtime versions and options. ")+
                            message(ex)+". See ete3 --help and retry in a fresh directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# ete3 "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See ete3 --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
