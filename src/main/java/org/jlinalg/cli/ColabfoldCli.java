/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class ColabfoldCli {
    private ColabfoldCli() { }

    static final String HELP = """
        ColabFold structural models and confidence
        colabfold scores --results DIRECTORY|RESULT.zip [--job PREFIX --rank-by auto|plddt|ptm|iptm|multimer] --out NEW
        colabfold distances --model COORDINATES (--pairs TSV | --ranges TSV) [--model-number N] --out NEW
        colabfold compare-structures --model MOBILE --reference FIXED (--pairs TSV | --ranges TSV)
            [--model-number N --reference-model-number N] --out NEW
        colabfold predict-original --target JAG1|NOTCH2|APOB|JAG1-NOTCH2 --msa INPUT.a3m --data WEIGHTS_DIR
            --runtime-dir DIR [--model-type auto|alphafold2_ptm|alphafold2_multimer_v3 --num-models N
            --num-recycle N --num-seeds N --random-seed N --num-relax N --max-msa CLUSTERS:EXTRA --python EXE --timeout-seconds N] --out NEW
        colabfold relax-original --target JAG1|NOTCH2|APOB|JAG1-NOTCH2 --pdb INPUT.pdb --runtime-dir DIR
            [--max-iterations N --tolerance X --stiffness X --max-outer-iterations N --python EXE --timeout-seconds N] --out NEW
        Coordinates accept PDB and mmCIF, optionally .gz. Pairs use chain1, residue1, chain2, residue2,
        with optional id, insertion1 and insertion2. Use a dot for a blank chain or insertion.
        Range columns are chain1, start1, chain2, start2, length. Chain IDs in mmCIF are label_asym_id.
        Residues use author numbering. For a rigid fit, optional use_for_fit=0 rows are evaluated separately.
        Distances and proper-rotation residuals use alpha carbons and are reported in Angstroms.
        Original predictions run offline for the reference human study proteins with a supplied alignment.
        """;

    private static final Set<String> COMMON_ORIGINAL = Set.of("target","runtime-dir","python","timeout-seconds");
    private static Set<String> options(String op) {
        var opts = new HashSet<>(Set.of("out"));
        switch (op) {
            case "scores" -> opts.addAll(ColabfoldScores.OPTIONS);
            case "distances","compare-structures" -> {
                opts.addAll(Set.of("model","pairs","ranges","model-number"));
                if (op.equals("compare-structures")) opts.addAll(Set.of("reference","reference-model-number"));
            }
            case "predict-original" -> {
                opts.addAll(COMMON_ORIGINAL);
                opts.addAll(Set.of("msa","data","model-type","num-models","num-recycle","num-seeds","random-seed","num-relax","max-msa"));
            }
            case "relax-original" -> { opts.addAll(COMMON_ORIGINAL); opts.addAll(Set.of("pdb","max-iterations","tolerance","stiffness","max-outer-iterations")); }
            default -> throw new IllegalArgumentException("Unknown colabfold operation "+op);
        }
        return opts;
    }

    static Path file(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if(!Files.exists(path)) throw new NoSuchFileException("--"+key+" "+path);
        if(!Files.isRegularFile(path)) throw new IOException("--"+key+" requires a file: "+path);
        return path;
    }

    private static Map<String,String> inputs(Map<String,String> opts) throws IOException {
        var result=new TreeMap<String,String>();
        for(String key:List.of("model","reference","pairs","ranges","msa","pdb"))
            if(opts.containsKey(key)) result.put(key,FollowupSupport.hash(file(opts,key)));
        return result;
    }

    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if(args.length==0 || (args.length==1 && Set.of("help","--help","-h").contains(args[0]))) {
            stdout.print(HELP); return 0;
        }
        try {
            String op=args[0];
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            int[] exit={0};
            FollowupSupport.externalTransaction(opts,"colabfold-"+op,(stage,manifest)->{
                Path products=Files.createDirectory(stage.resolve("products"));
                var warnings=new LinkedHashSet<String>();
                try {
                    var hashes=inputs(opts);
                    manifest.put("scientific_input_sha256",hashes);
                    var report=switch(op) {
                        case "scores" -> ColabfoldScores.run(opts,products);
                        case "compare-structures","distances" -> ColabfoldCoordinates.run(op,opts,products);
                        default -> ColabfoldOriginal.run(op,opts,stage,products);
                    };
                    if(!hashes.equals(inputs(opts))) throw new IOException("Scientific inputs changed during the analysis");
                    manifest.put("analysis",report);
                    if(report.get("warnings") instanceof Collection<?> notes)
                        notes.forEach(note->warnings.add(note.toString()));
                } catch(NoSuchFileException e) {
                    exit[0]=3;
                    warnings.add("SKIP3. "+e.getMessage()+". Restore the indicated file, upstream package or weights and retry with a fresh output directory.");
                } catch(Exception e) {
                    exit[0]=2;
                    warnings.add("FAIL2. "+e.getMessage()+". Review the input numbering, score files or upstream diagnostics and retry with a fresh output directory.");
                }
                if(exit[0]==0) {
                    try(var entries=Files.list(products)) {
                        for(Path p:entries.toList()) Files.move(p,stage.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(products);
                String status=exit[0]==3?"skipped":exit[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# ColabFold "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path out=Path.of(opts.get("out"));
            if(Files.exists(out.resolve("WARNINGS.md"))) stderr.print(Files.readString(out.resolve("WARNINGS.md")));
            if(exit[0]==0) stdout.println("Wrote ColabFold "+op+" to "+out);
            return exit[0];
        } catch(Exception e) {
            stderr.println("FAIL2. "+e.getMessage()+". See colabfold --help and select a fresh output directory.");
            return 2;
        }
    }
}
