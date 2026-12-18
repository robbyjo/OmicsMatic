/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Reconstruct BD Rhapsody count metrics and split supplied sample calls. */
public final class BdRhapsodyCli {
    private BdRhapsodyCli() {}
    private static final String HELP="""
            bd-rhapsody summarize --matrix RSEC.csv|MEX_DIR --species human|mouse --out NEW
              [--calls Sample_Tag_Calls.csv] [--split] [--exclude-multiplets]
              [--tag-reads Sample_Tag_ReadsPerCell.csv] [--qc none|p051-molecules|p051-features]
              Plain or gzip inputs. Supply calls for splitting, multiplet removal and tag diagnostics.
              P051 mouse filters exclude above 20% mt or above 300 molecules or features respectively.
              No filtering of positive-depth cells by default. Metrics describe all input cells.
            WARNING. No raw processing or doublet detection. Experimental tag calls never assign samples.
            SKIP3. Restore missing files or skip. FAIL2. Correct inputs or options and use a fresh directory.
            NO_RESULT. No cells retained. Inspect WARNINGS.md. See docs/literature/bd-rhapsody.md.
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
            if (!mode.equals("summarize")) throw new IllegalArgumentException("Choose summarize");
            var values=new ArrayList<>(Arrays.asList(args).subList(1,args.length));
            boolean split=values.remove("--split");
            boolean remove=values.remove("--exclude-multiplets");
            var options=options(values.toArray(String[]::new),
                    Set.of("matrix","species","calls","tag-reads","qc","out"));
            var inputs=List.of("calls","tag-reads");
            String species=required(options,"species");
            Path matrix=Path.of(required(options,"matrix"));
            String qc=options.getOrDefault("qc","none");
            if (!Set.of("human","mouse").contains(species))
                throw new IllegalArgumentException("Supply --species human or mouse");
            if (!Set.of("none","p051-molecules","p051-features").contains(qc)
                    || (!qc.equals("none") && !species.equals("mouse")))
                throw new IllegalArgumentException("Use P051 profiles only for mouse. See --help for options");
            if (split || remove || options.containsKey("tag-reads")) required(options,"calls");
            transaction(options,"bd-rhapsody "+mode,(root,manifest)->{
                manifest.put("options",options);
                manifest.put("split",split);
                manifest.put("exclude_multiplets",remove);
                warnings.add("WARNING. Alignment, molecule correction, cell calling and doublet detection skipped. "
                        +"Use corrected counts. Check the pipeline version and gene symbols.");
                if (remove) warnings.add("WARNING. Only supplied Multiplet labels excluded by this option. "
                        +"Same-sample doublets may remain.");
                if (!qc.equals("none")) warnings.add("WARNING. P051 uses an upper bound of 300. "
                        +"This profile counts "+(qc.equals("p051-molecules")?"total molecules":"detected genes as a sensitivity check")
                        +". Confirm interpretation before using the retained set.");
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
                    if (!Files.exists(matrix)) throw new NoSuchFileException("Supply --matrix CSV or MEX folder");
                    var sources=BdMatrix.inputs(matrix);
                    int i=0;
                    for (Path path:sources) {
                        if (!Files.isRegularFile(path) || !Files.isReadable(path))
                            throw new NoSuchFileException("Supply readable matrix files");
                        String key=sources.size()==1?"matrix":List.of("matrix","barcodes","features").get(i++);
                        files.put(key,path);
                        hashes.put(key,FollowupSupport.hash(path));
                    }
                    var metrics=BdRhapsodyCounts.summarize(files,matrix,stage,species,qc,remove,split,warnings);
                    if (!sources.equals(BdMatrix.inputs(matrix)))
                        throw new IOException("Matrix file selection changed while reading");
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    status=metrics.get("output_rows")==0?"NO_RESULT":"completed";
                    if (metrics.get("output_rows")==0) warnings.add(0,"NO_RESULT. No retained cells. Check counts, filters and tag calls.");
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore the required files or skip. ":"FAIL2. Check matrix, labels and options. ")+
                            message(ex)+". See bd-rhapsody --help and retry in a fresh directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# bd-rhapsody "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See bd-rhapsody --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
