/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Filter, aggregate and compare existing FusionMap report evidence from one human sample. */
public final class FusionMapCli {
    private FusionMapCli() {}
    private static final String HELP="""
            fusionmap filter --input REPORT --out NEW [--profile all|ge2011|land] [--exclude-flagged]
              Keep all rows by default. ge2011 applies historical support and distance rules.
              land selects canonical, in-frame events with both ends on exon boundaries.
              land and --exclude-flagged require the 26-column format.
            fusionmap aggregate --input REPORT --groups GROUPS.tsv --out NEW
              Supply columns group and fusion_id. Use one disjoint assignment per ID.
              Verify group membership first. Top seed then rescued counts choose a representative.
            fusionmap compare --input REPORT --intervals TABLE --out NEW [--add-chr]
              Compare unordered endpoint positions to paired human intervals in the same assembly.
            Optional SRPKM for filter or aggregate requires --read-length N --mapped-reads N --mismatches N.
              Set --anchor N if the minimum mapped end differs from 25.
            WARNING. Existing single-sample human reports only. Alignment and discovery skipped.
            SKIP3. Supply missing inputs or skip. FAIL2. Check options, data and destination.
            NO_RESULT. No retained events, resolved groups or comparable data. See WARNINGS.md and docs/literature/fusionmap.md.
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
            if (!Set.of("filter","aggregate","compare").contains(mode))
                throw new IllegalArgumentException("Choose filter, aggregate or compare");
            boolean aggregate=mode.equals("aggregate"),compare=mode.equals("compare");
            var values=new ArrayList<>(Arrays.asList(args).subList(1,args.length));
            boolean addChr=compare && values.remove("--add-chr");
            boolean exclude=mode.equals("filter") && values.remove("--exclude-flagged");
            var options=options(values.toArray(String[]::new),compare?Set.of("input","out","intervals")
                    :Set.of("input","out","read-length",
                    "mismatches","anchor","mapped-reads",aggregate?"groups":"profile"));
            var inputs=compare?List.of("input","intervals"):aggregate?List.of("input","groups"):List.of("input");
            for (String key:inputs) required(options,key);
            String profile=options.getOrDefault("profile","all");
            if (!Set.of("all","ge2011","land").contains(profile))
                throw new IllegalArgumentException("Select all, ge2011 or land");
            var scale=FusionMapScoring.scale(options);
            // Hash inside the transaction so inaccessible files leave a skip record.
            var outputOptions=new TreeMap<>(options);
            outputOptions.remove("input");
            transaction(outputOptions,"fusionmap "+mode,(root,manifest)->{
                manifest.put("options",options);
                manifest.put("add_chr",addChr);
                manifest.put("profile",compare?"compare":aggregate?"aggregate":profile);
                manifest.put("exclude_flagged",exclude);
                warnings.add("WARNING. Alignment and discovery skipped. Use existing reports for one human sample. "
                        +"Review the caller version and settings before interpreting the results.");
                if (scale.mapped()>0)
                    warnings.add("WARNING. SRPKM assumes fixed read length. Confirm the pre-fusion mapped read count "
                            +"and anchor and mismatch settings for this sample.");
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
                    var table=FusionMapReport.read(files.get("input"));
                    manifest.put("sample",table.sample());
                    manifest.put("columns",table.modern()?26:21);
                    var metrics=compare
                            ? FusionMapIntervals.compare(table,files.get("intervals"),stage,addChr,warnings)
                            : aggregate
                            ? FusionMapScoring.aggregate(table,files.get("groups"),stage,scale,warnings)
                            : FusionMapScoring.filter(table,stage,profile,exclude,scale,warnings);
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    status=metrics.get("output_rows")==0?"NO_RESULT":"completed";
                    if (metrics.get("output_rows")==0) warnings.add(0,"NO_RESULT. No retained events, resolved groups or comparable data. Check the input tables and options.");
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore the required files or skip. ":"FAIL2. Check data and profile. ")+
                            message(ex)+". See fusionmap --help and retry in a fresh directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# fusionmap "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See fusionmap --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
