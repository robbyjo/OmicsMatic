/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Transcript retrieval, numerical sequence summaries and P223 junction support. */
public final class SeqinrCli {
    private SeqinrCli() {}

    private static final String HELP = """
            seqinr analyze --ids IDS.tsv --fasta TRANSCRIPTS.fa[.gz] [--names seqinr|gencode] --out NEW
              IDS has a transcript header. Use gencode for pipe-delimited transcript headers.
              Reports length, GC, ambiguity-weighted GC and offset GC. No version substitution.
            seqinr support --measurements MEASUREMENTS.tsv --out NEW
              Tab-separated cohort, gene, transcript, junction (1-based ordinal), reads.
              Compares >=8 reads at >=75% and >75% of the listed junctions.
            seqinr junctions --ids IDS.tsv --gtf ANNOTATION.gtf[.gz] --counts FILE.jcounts
              --sample COLUMN --cohort NAME [--absent-zero true] --out NEW
              Map previously counted junctions. Explicitly justify any absent-as-zero assumption.
            Read WARNINGS.md and analysis-status.json. SKIP3 means restore readable files if
            permitted or skip. FAIL2 means repair invalid inputs and use a fresh directory.
            NO_RESULT means no matching data. See docs/literature/seqinr.md.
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
            List<String> inputs=switch (action) {
                case "analyze" -> List.of("ids","fasta");
                case "support" -> List.of("measurements");
                case "junctions" -> List.of("ids","gtf","counts");
                default -> throw new IllegalArgumentException("Choose analyze, support or junctions");
            };
            var allowed=new HashSet<>(inputs);
            allowed.add("out");
            if (action.equals("analyze")) allowed.add("names");
            if (action.equals("junctions")) allowed.addAll(List.of("sample","cohort","absent-zero"));
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("reference","P223, doi:10.1016/j.ajhg.2024.06.018");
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
                    boolean matched;
                    if (action.equals("analyze")) {
                        String names=options.getOrDefault("names","seqinr");
                        warnings.add("seqinr 4.2-36 is the comparison release. P223 did not specify its release, functions or the annotation version. Check exact transcript IDs before using summaries.");
                        manifest.put("names",names);
                        manifest.put("comparison_release","seqinr 4.2-36");
                        var stats=SeqinrReference.analyze(files.get("fasta"),SeqinrReference.ids(files.get("ids")),names,output,warnings);
                        manifest.put("totals",new TreeMap<>(stats));
                        matched=stats.get("exact")>0;
                    } else {
                        warnings.add("P223 support summarizes observed counts. Verify the transcript denominator and both 75% rules. This is not raw read counting, an MRSD estimate or clinical classification.");
                        Path table=files.get("measurements");
                        if (action.equals("junctions")) {
                            boolean zero=FollowupSupport.bool(options,"absent-zero",false);
                            var mapped=SeqinrJunctions.map(files.get("gtf"),files.get("counts"),
                                    SeqinrReference.ids(files.get("ids")),FollowupSupport.required(options,"sample"),
                                    FollowupSupport.required(options,"cohort"),zero,output,warnings);
                            manifest.put("mapped",new TreeMap<>(mapped));
                            manifest.put("absent_zero",zero);
                            table=output.resolve("measurements.tsv");
                        }
                        var stats=SeqinrSupport.summarize(table,output,warnings);
                        manifest.put("totals",new TreeMap<>(stats));
                        matched=stats.get("groups")>0;
                    }
                    for (String name:inputs) if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                        throw new IOException("Input changed while reading --"+name);
                    status=matched?"completed":"NO_RESULT";
                    if (!matched) warnings.add(0,"NO_RESULT. No matching records. Check versions, identifiers and input tables.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore readable inputs or skip. ":"FAIL2. Check labels, options and values. ")+message(ex)+". See seqinr --help and retry in a new directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# seqinr "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            FollowupSupport.transaction(options,"seqinr "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See seqinr --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
