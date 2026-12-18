/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Strand-specific annotation of reported human MapSplice junctions. */
public final class MapSpliceCli {
    private MapSpliceCli() {}
    private static final String HELP="""
            mapsplice annotate --input junctions.tsv --gtf genes.gtf.gz --out NEW
              Supply the first 57 tab-separated fields of each existing human junction.
            mapsplice audit --input fusions_well_annotated.txt --gtf genes.gtf.gz --out NEW
              Independently assign genes and compare with the supplied 62-field report.
            Both modes accept --add-chr, --gene-types TYPE,TYPE and --prefer-exon.
              Use one assembly and one-based coordinates. Match strands and gene spans.
              By default keep all candidates. Only unambiguous distinct partners enter the report.
            WARNING. Original mapping and discovery skipped. Review decisions.tsv and endpoints.tsv.
            SKIP3. Supply readable inputs or skip. FAIL2. Check the data, options and output path.
            NO_RESULT. No junctions retained. See WARNINGS.md and docs/literature/mapsplice.md.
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
            if (!Set.of("annotate","audit").contains(mode))
                throw new IllegalArgumentException("Choose annotate or audit");
            var values=new ArrayList<>(Arrays.asList(args).subList(1,args.length));
            boolean addChr=values.remove("--add-chr"),preferExon=values.remove("--prefer-exon");
            var options=options(values.toArray(String[]::new),Set.of("input","gtf","out","gene-types"));
            var inputs=List.of("input","gtf");
            for (String key:inputs) required(options,key);
            Set<String> types=new TreeSet<>();
            if (options.containsKey("gene-types")) {
                for (String type:required(options,"gene-types").split(",",-1))
                    if (type.isBlank() || type.chars().anyMatch(Character::isWhitespace) || !types.add(type))
                        throw new IllegalArgumentException("Supply distinct, comma-separated values for --gene-types");
            }
            // Hash both inputs inside the transaction so permissions failures also leave a skip record.
            var outputOptions=new TreeMap<>(options);
            outputOptions.remove("input");
            transaction(outputOptions,"mapsplice "+mode,(root,manifest)->{
                manifest.put("options",options);
                manifest.put("profile","Independent human fusion partner annotation");
                manifest.put("add_chr",addChr);
                manifest.put("prefer_exon",preferExon);
                manifest.put("gene_types",List.copyOf(types));
                warnings.add("WARNING. Original mapping and discovery skipped. Use the same human assembly and "
                        +"review the GTF release, strands and filters. Gene overlap alone does not establish a fusion.");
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
                    var metrics=MapSpliceAnnotation.annotate(files.get("input"),files.get("gtf"),stage,
                            mode.equals("audit"),addChr,types,preferExon,warnings);
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    status=metrics.get("output_rows")==0?"NO_RESULT":"completed";
                    if (metrics.get("output_rows")==0) warnings.add(0,"NO_RESULT. No events retained. Check assembly, GTF, filters and decisions.tsv.");
                } catch (IOException | IllegalArgumentException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore the required files or skip. ":"FAIL2. Check data and profile. ")+
                            message(ex)+". See mapsplice --help and retry in a fresh directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# mapsplice "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See mapsplice --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
