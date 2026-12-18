/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** FusionCatcher 0.99.7c report processing for existing human evidence. */
public final class FusionCatcherCli {
    private FusionCatcherCli() {}
    private static final String FINAL="final-list_candidate-fusion-genes.txt";
    private static final String SUMMARY="summary_candidate_fusions.txt";
    private static final String HELP="""
            fusioncatcher merge --bowtie FILE --candidates FILE [--ambiguous FILE] [--long-report] --out NEW
              Optional reports: --blat, --star, --bowtie2, --bwa, --spotlight.
              Set --anchor2 N (40), --supporting-reads-METHOD N or --supporting-pairs-METHOD N (2).
              Produces 15-column merged.tsv. Identical junctions are consolidated by default.
            fusioncatcher squish --input merged.tsv --out NEW
              Rank and consolidate a 15-column long report.
            fusioncatcher filter --input annotated.tsv [--expected-summary FILE] --out NEW
              Apply the order-dependent 20-base rule to 16-column reports, then summarize.
            fusioncatcher summarize --input final-list_candidate-fusion-genes.txt [--expected-summary FILE] --out NEW
              Summarize 16-column results as supplied, without filtering. Review pairs.tsv.
            WARNING. Human 0.99.7c reports only. No read processing or effect prediction.
            SKIP3. Supply missing files or skip. FAIL2. Check options, report layout and output path.
            NO_RESULT. No retained candidates. Review analysis-status.json and WARNINGS.md.
            See docs/literature/fusioncatcher.md.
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
            if (!Set.of("merge","squish","filter","summarize").contains(mode))
                throw new IllegalArgumentException("Choose merge, squish, filter or summarize");
            boolean merge=mode.equals("merge"),summarize=mode.equals("summarize") || mode.equals("filter");
            Set<String> inputs=new TreeSet<>();
            if (merge) {
                inputs.addAll(List.of("candidates","bowtie","ambiguous"));
                inputs.addAll(FusionCatcherMerge.METHODS);
            } else inputs.add("input");
            if (summarize) inputs.add("expected-summary");
            Set<String> allowed=new HashSet<>(inputs);
            allowed.add("out");
            if (merge) allowed.addAll(FusionCatcherMerge.THRESHOLDS);
            List<String> values=new ArrayList<>(Arrays.asList(args).subList(1,args.length));
            boolean squish=!(merge && values.remove("--long-report"));
            Map<String,String> options=options(values.toArray(String[]::new),allowed);
            for (String key:merge?List.of("bowtie","candidates"):List.of("input")) required(options,key);
            transaction(options,"fusioncatcher "+mode,(root,manifest)->{
                manifest.put("profile","FusionCatcher 0.99.7c human reports");
                warnings.add("WARNING. Read processing and effect prediction skipped. Use one sample per analysis. "
                        +"Candidate labels do not establish clinical relevance.");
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
                    var metrics=new TreeMap<String,Integer>();
                    if (summarize) {
                        summarize(files,mode.equals("filter"),stage,warnings,metrics);
                    } else {
                        FusionCatcherMerge.Result result;
                        if (merge) {
                            Map<String,String> thresholds=new TreeMap<>();
                            for (String key:FusionCatcherMerge.THRESHOLDS)
                                thresholds.put(key,options.getOrDefault(key,key.equals("anchor2")?"40":"2"));
                            manifest.put("thresholds",thresholds);
                            result=FusionCatcherMerge.merge(files,options,squish,warnings);
                        } else {
                            var input=FusionCatcherFilter.read(files.get("input"),true);
                            result=FusionCatcherMerge.squish(input.header(),input.rows(),warnings);
                        }
                        manifest.put("squish",squish);
                        write(stage.resolve("merged.tsv"),result.header(),result.rows());
                        Files.writeString(stage.resolve("decisions.tsv"),result.audit());
                        metrics.putAll(result.metrics());
                        metrics.put("output_rows",result.rows().size());
                        warnings.add("WARNING. This 15-column intermediate lacks the annotation and effect "
                                +"needed by filter. Supply an annotated 16-column table for that step.");
                    }
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    status=metrics.get("output_rows")==0?"NO_RESULT":"completed";
                    if (metrics.get("output_rows")==0) warnings.add(0,"NO_RESULT. No events retained. Review support and rejection decisions.");
                } catch (IOException | IllegalArgumentException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore the required files or skip. ":"FAIL2. Check data and profile. ")+
                            message(ex)+". See fusioncatcher --help and retry in a fresh directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# fusioncatcher "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See fusioncatcher --help and choose a new output directory.");
            return 2;
        }
    }

    private static void summarize(Map<String,Path> paths,boolean filter,Path work,List<String> warnings,
                                  Map<String,Integer> metrics) throws IOException {
        var input=FusionCatcherFilter.read(paths.get("input"),false);
        var rows=input.rows();
        metrics.put("input_rows",rows.size());
        if (filter) {
            var result=FusionCatcherFilter.filter(rows,warnings);
            warnings.add("WARNING. Filtering depends on input order. Only retained earlier rows can suppress later rows. "
                    +"Inspect decisions.tsv before interpreting changed counts.");
            Files.writeString(work.resolve("decisions.tsv"),result.audit());
            metrics.put("suppressed",rows.size()-result.rows().size());
            rows=result.rows();
        }
        write(work.resolve(FINAL),input.header(),rows);
        var s=FusionCatcherSummary.summarize(rows);
        metrics.put("output_rows",rows.size());
        metrics.put("pairs",s.pairs());
        metrics.put("transcripts",s.transcripts());
        metrics.put("reciprocal",s.reciprocal());
        metrics.put("known",s.known());
        metrics.put("questionable",s.questionable());
        metrics.put("readthrough",s.readthrough());
        Files.writeString(work.resolve(SUMMARY),s.text());
        Files.writeString(work.resolve("pairs.tsv"),s.audit());
        if (paths.containsKey("expected-summary")) {
            List<String> original=new ArrayList<>();
            try (var reader=textReader(paths.get("expected-summary"))) {
                String line;
                while ((line=reader.readLine())!=null) original.add(line);
            }
            List<String> actual=s.text().lines().toList();
            var differences=new StringBuilder("line\tdifference\n");
            int count=0;
            for (int i=0;i<Math.max(actual.size(),original.size());i++) {
                if (i<actual.size() && i<original.size() && actual.get(i).equals(original.get(i))) continue;
                String diff=i>=actual.size()?"ONLY_EXPECTED":i>=original.size()?"ONLY_GENERATED":"CHANGED";
                differences.append(i+1).append('\t').append(diff).append('\n');
                count++;
            }
            Files.writeString(work.resolve("summary-differences.tsv"),differences.toString());
            metrics.put("different_summary_lines",count);
            if (count>0) warnings.add(0,"WARNING. Summary mismatch on "+count+" line(s). "
                    +"Check input revision, filtering and optional upstream sections. See summary-differences.tsv.");
        }
    }

    private static void write(Path path,List<String> header,List<String[]> rows) throws IOException {
        try (var writer=Files.newBufferedWriter(path)) {
            writer.write(String.join("\t",header)+"\n");
            for (String[] row:rows) writer.write(String.join("\t",row)+"\n");
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
