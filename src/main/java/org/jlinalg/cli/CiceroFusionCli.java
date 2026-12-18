/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Native ranking of one annotated CICERO human RNA fusion report. */
public final class CiceroFusionCli {
    private CiceroFusionCli() {}
    private static final String HELP="""
            cicero-fusion rank --input annotated.all.txt.frame.tab --read-length N
              --known-fusions pairs.tsv --known-itds intervals.tsv --out NEW [--min-ratio 0.01]
              Rank one sample with the human CICERO 0.3.0 report rules. Use headerless prior tables
              from the same genome build. Pairs start with two symbols. Intervals start with gene,
              chromosome, start and end. Inputs may be gzip-compressed with a .gz suffix.
              Output: final_fusions.txt (55 columns), decisions.tsv, summary.tsv and diagnostics.
              WARNING. No discovery, annotation, clinical interpretation or study consensus is performed.
              SKIP3. Supply missing readable inputs or skip. FAIL2. Check format, options and paths.
              NO_RESULT. No retained events. Review decisions.tsv and WARNINGS.md.
              See docs/literature/cicero-fusion.md.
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
            if (!args[0].equals("rank")) throw new IllegalArgumentException("Choose rank");
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","known-fusions","known-itds","read-length","min-ratio","out"));
            FollowupSupport.required(options,"read-length");
            int length=FollowupSupport.integer(options,"read-length",0,1,Integer.MAX_VALUE);
            double minimum=FollowupSupport.number(options,"min-ratio",0.01);
            if (minimum<0 || minimum>1) throw new IllegalArgumentException("Use --min-ratio from 0 to 1");
            FollowupSupport.transaction(options,"cicero-fusion rank",(root,manifest)->{
                manifest.put("profile","CICERO 0.3.0, human annotated reports");
                manifest.put("read_length",length);
                manifest.put("minimum_ratio",minimum);
                warnings.add("WARNING. Ranking only. Original caller discovery and annotation were skipped. "
                        +"Scores and HQ ratings are not clinical classifications.");
                warnings.add("Check genome build, read length and partner lists. This version uses gene-only ITD "
                        +"lookup, open interval endpoints and a positive exponent for low nonzero ratios.");
                var stage=Files.createDirectory(root.resolve("run"));
                String status;
                try {
                    Map<String,Path> files=new TreeMap<>();
                    Map<String,String> hashes=new TreeMap<>();
                    for (String name:List.of("input","known-fusions","known-itds")) {
                        Path path=Path.of(FollowupSupport.required(options,name));
                        if (!Files.isRegularFile(path) || !Files.isReadable(path))
                            throw new NoSuchFileException("Supply readable --"+name);
                        hashes.put(name,FollowupSupport.hash(path));
                        files.put(name,path);
                    }
                    manifest.put("input_sha256",hashes);
                    var prior=CiceroTables.references(files.get("known-fusions"),files.get("known-itds"),warnings);
                    var events=CiceroTables.events(files.get("input"),warnings);
                    var ranked=CiceroRanking.rank(events,prior,length,minimum);
                    CiceroTables.write(stage,events,ranked);
                    Map<String,Long> metrics=new TreeMap<>();
                    metrics.put("candidates",(long)events.size());
                    metrics.put("duplicates",events.stream().filter(e->e.duplicateOf!=0).count());
                    metrics.put("bad",events.stream().filter(e->e.initial.equals("bad")).count());
                    metrics.put("retained",(long)ranked.size());
                    metrics.put("known_pairs",(long)prior.pairs().size());
                    metrics.put("known_itd_genes",(long)prior.intervals().size());
                    for (String label:List.of("HQ","LQ","RT"))
                        metrics.put(label,ranked.stream().filter(e->e.rating.equals(label)).count());
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    status=ranked.isEmpty()?"NO_RESULT":"completed";
                    if (ranked.isEmpty()) warnings.add(0,"NO_RESULT. No events retained. Review support and rejection decisions.");
                } catch (IOException | IllegalArgumentException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore the required files or skip. ":"FAIL2. Check data and profile. ")+
                            message(ex)+". See cicero-fusion --help and retry in a fresh directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# cicero-fusion rank — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See cicero-fusion --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
