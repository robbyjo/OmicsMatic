/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** PE ChIP_Zwart 0.1.2, independent QC and released narrowPeak comparisons. */
public final class ChipZwartCli {
    private ChipZwartCli() {}
    private static final String HELP="""
            chip-zwart run --samples pairs.tsv --umi absent|present|ena --genome genome.fa
              --blacklist mask.bed --runtime DIR --out NEW [--timeout-seconds N]
            chip-zwart qc --bam marked.bam --peaks raw.narrowPeak --blacklist mask.bed
              --sample ID --mode narrow|broad --out NEW
            chip-zwart peaks --directory DIR --out NEW
            Use ChIP_Zwart 0.1.2 for paired hg38 reads. See docs/literature/chip-zwart.md.
            For run use the private Linux installer chip-zwart/install.py and a matched input.
            Verify the UMI convention. The ena option restores checked Illumina names.
            The Java QC uses RAW, pre-subtraction MACS2 calls. The peaks command reads supplied
            narrowPeak files and reports both q-value criteria without refitting or filtering.
            WARNING. P020 Methods, released environment and deposited metadata differ.
            SKIP3. Supply missing inputs or install the pinned runtime if allowed. Otherwise skip.
            FAIL2. Check the versions, sample table, mates, coordinates and output directory.
            """;

    public static int run(String[] args) { return run(args,System.out,System.err); }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("-h","--help").contains(args[0]) ||
                args.length>1 && Set.of("run","qc","peaks").contains(args[0]) && Set.of("-h","--help").contains(args[1])) {
            out.print(HELP);
            return 0;
        }
        List<String> warnings=new ArrayList<>();
        int[] exit={0};
        try {
            String mode=args[0];
            var inputs=switch(mode) {
                case "run" -> List.of("samples","genome","blacklist");
                case "qc" -> List.of("bam","peaks","blacklist");
                case "peaks" -> List.<String>of();
                default -> throw new IllegalArgumentException("Choose run, qc or peaks");
            };
            var allowed=new HashSet<>(inputs);
            allowed.add("out");
            switch (mode) {
                case "run" -> allowed.addAll(List.of("runtime","umi","timeout-seconds"));
                case "qc" -> allowed.addAll(List.of("sample","mode"));
                default -> allowed.add("directory");
            }
            var options=options(Arrays.copyOfRange(args,1,args.length),allowed);
            for (String key:allowed) if (!key.equals("timeout-seconds")) required(options,key);
            externalTransaction(Map.of("out",required(options,"out")),"chip-zwart "+mode,(root,manifest)->{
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
                    if (mode.equals("peaks")) {
                        var parent=Path.of(options.get("directory"));
                        if (!Files.isDirectory(parent) || !Files.isReadable(parent))
                            throw new NoSuchFileException("Supply a readable directory of narrowPeak files");
                        try (var paths=Files.list(parent)) {
                            for (var path:paths.filter(Files::isRegularFile).toList()) {
                                String name=path.getFileName().toString();
                                if (name.endsWith(".narrowPeak") || name.endsWith(".narrowPeak.gz")) {
                                    hashes.put(name,FollowupSupport.hash(path));
                                    files.put(name,path);
                                }
                            }
                        }
                    }
                    manifest.put("input_sha256",hashes);
                    warnings.add("WARNING. The P020 article, released environment and GEO metadata differ. "
                            +"Check versions, read naming, coordinate system and q-value convention before interpretation.");
                    Map<String,Long> metrics=switch(mode) {
                        case "run" -> ChipZwartRun.run(options,files,stage,warnings,manifest);
                        case "qc" -> ChipZwartQc.run(files.get("bam"),files.get("peaks"),files.get("blacklist"),
                                options.get("sample"),options.get("mode"),stage,warnings);
                        default -> ChipZwartPeaks.run(Path.of(options.get("directory")),stage,warnings);
                    };
                    if (mode.equals("peaks") && metrics.get("files")!=files.size())
                        throw new IOException("Input directory changed while reading peak calls");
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
                    warnings.add(0,(skip?"SKIP3. Supply readable inputs and pinned dependencies or skip. For Linux see chip-zwart/install.py. ":"FAIL2. Check inputs, runtime versions and options. ")+
                            message(ex)+". See chip-zwart --help and retry in a fresh directory.");
                    Path log=stage.resolve("chip-zwart.log");
                    if (Files.isRegularFile(log)) {
                        ChipZwartRun.diagnostics(stage.resolve("job"),log);
                        Files.move(log,root.resolve("chip-zwart.log"));
                        warnings.add("Check chip-zwart.log. Partial workflow results have been discarded.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# chip-zwart "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See chip-zwart --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
