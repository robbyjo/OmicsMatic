/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** P027 paired-read CLAPAnalysis reconstruction and supplied coverage analysis. */
public final class ClapAnalysisCli {
    private ClapAnalysisCli() {}
    private static final String HELP="""
            clapanalysis align --r1 R1.fastq.gz --r2 R2.fastq.gz --runtime DIR --star-index DIR
              --repeat-index BOWTIE2_PREFIX [--threads N] --out NEW
            clapanalysis windows --bam unique.bam --genes genes.bed --out NEW
            clapanalysis enrich --nt-input1 FILE --nt-input2 FILE --tag-input1 FILE --tag-input2 FILE
              --nt-ip1 FILE --nt-ip2 FILE --tag-ip1 FILE --tag-ip2 FILE --out NEW
              Supply matched per-window tables in GEO or native format. Use separate libraries.
            WARNING. Confirm P027 reference choices, gene universe and normalization. No significance tests.
            SKIP3. Restore missing files or skip. FAIL2. Correct inputs or options and use a fresh directory.
            NO_RESULT. No eligible reads. Inspect WARNINGS.md. See docs/literature/clapanalysis.md.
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
            List<String> inputs=switch(mode) {
                case "align" -> List.of("r1","r2");
                case "windows" -> List.of("bam","genes");
                case "enrich" -> List.of("nt-input1","nt-input2","tag-input1","tag-input2",
                        "nt-ip1","nt-ip2","tag-ip1","tag-ip2");
                default -> throw new IllegalArgumentException("Choose align, windows or enrich");
            };
            var allowed=new HashSet<>(inputs);
            allowed.add("out");
            if (mode.equals("align")) allowed.addAll(List.of("runtime","star-index","repeat-index","threads"));
            var options=options(Arrays.copyOfRange(args,1,args.length),allowed);
            for (String name:allowed) if (!name.equals("threads")) required(options,name);
            transaction(Map.of("out",required(options,"out")),"clapanalysis "+mode,(root,manifest)->{
                manifest.put("options",options);
                warnings.add("WARNING. Confirm input provenance. Read the P027 scope in clapanalysis.md. "
                        +"No downstream significance tests or biological validation.");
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
                    Map<String,Long> metrics=switch(mode) {
                        case "align" -> ClapAlignment.run(options,files,stage,warnings,manifest);
                        case "windows" -> ClapCoverage.run(files.get("bam"),files.get("genes"),stage,warnings);
                        default -> ClapEnrichment.run(inputs.stream().map(files::get).toList(),stage,warnings);
                    };
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    boolean empty=metrics.get("output_rows")==0 || metrics.getOrDefault("window_overlaps",1L)==0;
                    status=empty?"NO_RESULT":"completed";
                    if (empty) warnings.add(0,"NO_RESULT. No eligible reads or overlaps. Check references and filtering.");
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Supply readable inputs and pinned dependencies or skip. For Linux see clapanalysis/install.py. ":"FAIL2. Check inputs, runtime versions and options. ")+
                            message(ex)+". See clapanalysis --help and retry in a fresh directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# clapanalysis "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See clapanalysis --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
