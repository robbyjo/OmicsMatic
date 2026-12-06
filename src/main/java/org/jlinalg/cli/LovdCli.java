/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class LovdCli {
    private LovdCli() {}
    static final String HELP="""
            LOVD human variant snapshots and published study controls
            lovd variants --export LOVD.txt[.gz] [--gene SYMBOL] [--transcript ACCESSION.VERSION] [--assembly BUILD]
                [--queries KEYS.tsv[.gz]] [--genome-class-column FIELD] [--transcript-class-column FIELD] --out NEW
            lovd study-apc --workbook TABLE-S2.xlsx --out NEW
            lovd study-jag1 --truth TABLE-S3.xlsx --assay TABLE-S2.xlsx --out NEW
            Query TSV requires query_id, namespace and value. Optional columns are gene, transcript and chromosome.
            Namespaces: record_id, dbid, hgvs_c (requires transcript), hgvs_g (requires chromosome).
            Variant coordinates, allele labels, effect IDs and assertion values are retained as stored in the snapshot.
            """;

    private static Set<String> options(String op) {
        Set<String> names=new HashSet<>(Set.of("out"));
        switch(op) {
            case "variants" -> names.addAll(LovdVariants.OPTIONS);
            case "study-apc" -> names.add("workbook");
            case "study-jag1" -> names.addAll(Set.of("truth","assay"));
            default -> throw new IllegalArgumentException("Unknown LOVD operation "+op);
        }
        return names;
    }
    private static Path file(Map<String,String> opts,String name) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,name)).toAbsolutePath().normalize();
        if(!Files.exists(path)) throw new NoSuchFileException("--"+name+" "+path);
        if(!Files.isRegularFile(path)) throw new IOException("--"+name+" requires a regular file: "+path);
        return path;
    }
    private static Map<String,String> hashes(Map<String,String> opts) throws IOException {
        Map<String,String> hashes=new TreeMap<>();
        for(String key:List.of("export","queries","workbook","truth","assay"))
            if(opts.containsKey(key)) hashes.put(key,FollowupSupport.hash(file(opts,key)));
        return hashes;
    }
    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if(args.length==0 || (args.length==1 && Set.of("help","--help","-h").contains(args[0]))) {
            stdout.print(HELP); return 0;
        }
        try {
            String op=args[0];
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            int[] exit={0};
            FollowupSupport.externalTransaction(opts,"lovd-"+op,(stage,manifest)->{
                var warnings=new LinkedHashSet<String>();
                var products=Files.createDirectory(stage.resolve("products"));
                try {
                    var sha=hashes(opts);
                    manifest.put("scientific_input_sha256",sha);
                    Map<String,Object> analysis=switch(op) {
                        case "variants" -> LovdVariants.run(file(opts,"export"),opts.containsKey("queries")?file(opts,"queries"):null,opts,products);
                        case "study-apc" -> LovdStudies.apc(file(opts,"workbook"),products);
                        case "study-jag1" -> LovdStudies.jag1(file(opts,"truth"),file(opts,"assay"),products);
                        default -> throw new IllegalArgumentException("Unknown LOVD operation "+op);
                    };
                    if(!hashes(opts).equals(sha)) throw new IOException("A supplied input changed during analysis");
                    manifest.put("analysis",analysis);
                    if(analysis.get("warnings") instanceof Collection<?> notes) notes.forEach(note->warnings.add(note.toString()));
                } catch(NoSuchFileException e) {
                    exit[0]=3;
                    warnings.add("SKIP3. "+e.getMessage()+". Restore the named input and select a new output directory.");
                } catch(Exception e) {
                    exit[0]=2;
                    warnings.add("FAIL2. "+e.getMessage()+". Check the original export, workbook or query and retry in a new directory.");
                }
                if(exit[0]==0) try(var paths=Files.list(products)) {
                    for(var p:paths.toList()) Files.move(p,stage.resolve(p.getFileName()));
                }
                FollowupSupport.removeTree(products);
                String status=exit[0]==3?"skipped":exit[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",exit[0]))+"\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# LOVD "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path output=Path.of(opts.get("out"));
            if(Files.isRegularFile(output.resolve("WARNINGS.md"))) stderr.print(Files.readString(output.resolve("WARNINGS.md")));
            if(exit[0]==0) stdout.println("Wrote LOVD "+op+" to "+output);
            return exit[0];
        } catch(Exception e) {
            stderr.println("FAIL2. "+e.getMessage()+". See lovd --help and select a new output directory.");
            return 2;
        }
    }
}
