/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class DeepRipeCli {
    private DeepRipeCli() { }

    static final String HELP="""
            DeepRiPe analysis of published human variant effects
            deepripe scores --scores FILE [--variants ALLELES.tsv --region CHROM:START-END --rbp NAME --model MODEL]
                [--variant-ids IDS --strand +|- --min-variant-max-abs X] --out NEW
            deepripe study-workbook --workbook P238-TableS3.xlsx --out NEW
            deepripe feature-importance --splits SPLIT_LEVEL_SHAP.tsv --out NEW
            deepripe paired-disruption --pairs MATCHED.tsv [--method auto|exact|asymptotic --continuity true|false] --out NEW
            deepripe panels [--panel original-mbnl1|p238] --out NEW
            deepripe predict-original --panel original-mbnl1|p238 --runtime-dir DIR [--ids IDS --python EXE --timeout-seconds N] --out NEW
            The workbook command reads the authors' two query-score sheets and two significant-RBP lists.
            Paired input columns: cohort, model, rbp, draw, pair_id, case_variant, control_variant,
            case_ref_score, case_alt_score, control_ref_score, control_alt_score. Separate fields with tabs.
            Original predictions use verified observed human variants from the packaged study panels.
            """;

    private static Set<String> options(String op) {
        var names=new HashSet<>(Set.of("out"));
        switch(op) {
            case "scores" -> names.addAll(DeepRipeScores.OPTIONS);
            case "study-workbook" -> names.add("workbook");
            case "feature-importance" -> names.add("splits");
            case "paired-disruption" -> names.addAll(Set.of("pairs","method","continuity"));
            case "panels" -> names.add("panel");
            case "predict-original" -> names.addAll(Set.of("panel","runtime-dir","ids","python","timeout-seconds"));
            default -> throw new IllegalArgumentException("Unknown deepripe operation "+op);
        }
        return names;
    }

    static Path file(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if(!Files.exists(path)) throw new NoSuchFileException("--"+key+" "+path);
        if(!Files.isRegularFile(path)) throw new IOException("--"+key+" requires a file: "+path);
        return path;
    }

    private static Map<String,String> inputs(Map<String,String> opts) throws IOException {
        var hashes=new TreeMap<String,String>();
        for(String key:List.of("workbook","pairs","splits","scores","variants","variant-ids","ids"))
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
            FollowupSupport.externalTransaction(opts,"deepripe-"+op,(stage,manifest)->{
                Path products=Files.createDirectory(stage.resolve("products"));
                var warnings=new LinkedHashSet<String>();
                try {
                    var hashes=inputs(opts);
                    manifest.put("scientific_input_sha256",hashes);
                    var analysis=switch(op) {
                        case "scores" -> DeepRipeScores.run(opts,products);
                        case "study-workbook" -> DeepRipeStudy.run(file(opts,"workbook"),products);
                        case "feature-importance" -> DeepRipeImportance.run(file(opts,"splits"),products);
                        case "paired-disruption" -> DeepRipeDisruption.run(file(opts,"pairs"),opts,products);
                        case "panels" -> DeepRipeOriginal.panels(opts,products);
                        default -> DeepRipeOriginal.run(opts,stage,products);
                    };
                    if(!hashes.equals(inputs(opts))) throw new IOException("A scientific input changed during analysis");
                    manifest.put("analysis",analysis);
                    if(analysis.get("warnings") instanceof Collection<?> notes) notes.forEach(note->warnings.add(note.toString()));
                } catch(NoSuchFileException missing) {
                    exit[0]=3;
                    warnings.add("SKIP3. "+missing.getMessage()+". Restore the named input or install the indicated runtime if permitted, then use a new output directory.");
                } catch(Exception invalid) {
                    exit[0]=2;
                    warnings.add("FAIL2. "+invalid.getMessage()+". Check the source layout, allele labels and runtime log, then retry in a new directory.");
                }
                if(exit[0]==0) {
                    try(var files=Files.list(products)) {
                        for(Path entry:files.toList()) Files.move(entry,stage.resolve(entry.getFileName()));
                    }
                } else Files.deleteIfExists(stage.resolve("original-result.json"));
                FollowupSupport.removeTree(products);
                String status=exit[0]==3?"skipped":exit[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",exit[0]))+"\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# DeepRiPe "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path out=Path.of(opts.get("out"));
            if(Files.isRegularFile(out.resolve("WARNINGS.md"))) stderr.print(Files.readString(out.resolve("WARNINGS.md")));
            if(exit[0]==0) stdout.println("Wrote DeepRiPe "+op+" to "+out);
            return exit[0];
        } catch(Exception error) {
            stderr.println("FAIL2. "+error.getMessage()+". See deepripe --help and select a new output directory.");
            return 2;
        }
    }
}
