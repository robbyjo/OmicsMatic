/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Human mitochondrial ancestry review from precomputed categorical calls. */
public final class ShimaoCli {
    private ShimaoCli() {}

    private static final String HELP = """
            shimao tree --calls HUMAN.tsv --labels LABELS.tsv [--order ascending|descending] --out NEW
              Fit an unrooted equal-cost parsimony tree to human mitochondrial marker states.
              Calls header is accession followed by distinct rCRS positions (1..16569).
              Use states 0..4, or . for unknown. Never expand one deletion into multiple sites.
              Labels header is accession followed by one or more named label sets (. = unknown).
              Input is tab separated, optionally gzip compressed. Provide 3..256 distinct accessions.
              Label checks use literal equality. A tree and label review do not identify haplogroups.
              This independent implementation cannot reproduce undocumented mtPhyl 5.003 decisions.
              SKIP3 means supply readable files if permitted or skip. FAIL2 means check inputs and
              retry with a fresh directory. NO_RESULT means no informative splits. See shimao.md.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length <= 2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        String action = args[0];
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            if (!action.equals("tree")) throw new IllegalArgumentException("Choose shimao tree");
            var inputs=List.of("calls","labels");
            var allowed=Set.of("calls","labels","order","out");
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("reference","P071, doi:10.1038/s41586-025-09799-x");
                Path work=Files.createDirectory(root.resolve("run"));
                Path output=Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    var files=new TreeMap<String,Path>();
                    var hashes=new TreeMap<String,String>();
                    for (String name:inputs) {
                        Path file=Path.of(FollowupSupport.required(options,name));
                        if (!Files.isRegularFile(file) || !Files.isReadable(file))
                            throw new NoSuchFileException("Supply a readable --"+name+" file");
                        files.put(name,file);
                        hashes.put(name,FollowupSupport.hash(file));
                    }
                    manifest.put("input_sha256",hashes);
                    String order=options.getOrDefault("order","ascending");
                    manifest.put("order",order);
                    manifest.put("method","Independent human marker parsimony with equal costs");
                    var stats=ShimaoStudy.analyze(files.get("calls"),files.get("labels"),order,output,warnings);
                    manifest.put("totals",new TreeMap<>(stats));
                    boolean matched=stats.get("informative") > 0;
                    for (String name:inputs) if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                        throw new IOException("Input changed while reading --"+name);
                    status=matched?"completed":"NO_RESULT";
                    if (!matched) warnings.add(0,"NO_RESULT. No informative sites. Check the marker data. No topology or label checks were produced.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore readable inputs or skip. ":"FAIL2. Check labels, options and values. ")+message(ex)+". See shimao --help and retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(output)) {
                        for (Path p : files.toList()) Files.move(p,root.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(work);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# shimao "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            FollowupSupport.transaction(options,"shimao "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See shimao --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
