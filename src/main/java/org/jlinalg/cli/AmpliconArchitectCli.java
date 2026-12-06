/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class AmpliconArchitectCli {
    private AmpliconArchitectCli() {}
    static final String HELP="""
        ampliconarchitect run-original --bam FILE --seeds BED --reference hg19|GRCh37|GRCh38
            --source DIR --data-repo DIR [--python FILE] [--mode FULL|BPGRAPH|CYCLES|SVVIEW]
            [--extend EXPLORE|CLUSTERED|UNCLUSTERED] [--coverage-bam FILE] [--coverage-bed BED]
            [--coverage-stats FILE] [--sv-vcf FILE] [--pair-support N] [--insert-sdevs X]
            [--downsample X] [--foldback-support N] [--max-seed-length N] [--plot-style STYLE]
            [--sv-all-filters true|false] [--sv-single-ended true|false] --out NEW
        ampliconarchitect fit-flow --edges flow-1-edges.tsv --balance flow-1-balance.tsv --out NEW
        ampliconarchitect fit-flow-original --edges TSV --balance TSV --source DIR [--python FILE] --out NEW
        ampliconarchitect endpoint-bins --edges df_ecdna.tsv --tiles tiles.tsv --out NEW
        ampliconarchitect compare-overlap --counts groups.tsv [--correct true|false] --out NEW
        Original commands default to AmpliconArchitect 1.6.r2 with Clarabel and accept --timeout-seconds N.
        For release 1.2 use --release 1.2 --legacy-python PYTHON2.7 with a licensed MOSEK 8 installation.
        See docs/literature/ampliconarchitect/WORKFLOW.md for table formats, assemblies and warnings.
        """+AmpliconArchitectNative.HELP;

    static Path file(Map<String,String> opts,String k) throws IOException {
        Path p=Path.of(FollowupSupport.required(opts,k)).toAbsolutePath().normalize();
        if(!Files.isRegularFile(p)) throw new NoSuchFileException("--"+k+" "+p);
        return p;
    }
    private static Set<String> options(String op) {
        var keys=new HashSet<String>(Set.of("out"));
        switch(op) {
            case "run-original" -> {
                keys.addAll(AmpliconArchitectOriginal.RUN_INPUTS);
                keys.addAll(Set.of("source","data-repo","reference","python","release","legacy-python","mode","extend","downsample","foldback-support",
                        "max-seed-length","plot-style","sv-all-filters","sv-single-ended","pair-support","insert-sdevs","timeout-seconds"));
            }
            case "fit-flow-original" -> keys.addAll(Set.of("edges","balance","source","python","timeout-seconds"));
            case "fit-flow" -> keys.addAll(Set.of("edges","balance"));
            case "endpoint-bins" -> keys.addAll(Set.of("edges","tiles"));
            case "compare-overlap" -> keys.addAll(Set.of("counts","correct"));
            default -> keys.addAll(AmpliconArchitectNative.options(op));
        }
        return keys;
    }
    private static Map<String,String> hashes(String op,Map<String,String> opts) throws IOException {
        if(op.equals("run-original")) {
            FollowupSupport.required(opts,"bam"); FollowupSupport.required(opts,"seeds");
        }
        var hashes=new TreeMap<String,String>();
        var inputs=new TreeSet<>(AmpliconArchitectOriginal.RUN_INPUTS);
        inputs.addAll(Set.of("edges","balance","graph","cycles","repeats","tiles","counts"));
        for(String k:inputs) if(opts.containsKey(k)) hashes.put(k,FollowupSupport.hash(file(opts,k)));
        return hashes;
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || args.length==1 && Set.of("help","-h","--help").contains(args[0])) {out.print(HELP);return 0;}
        try {
            String op=args[0];
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"ampliconarchitect-"+op,(stage,manifest)->{
                Path dest=Files.createDirectory(stage.resolve("products"));
                var warnings=new LinkedHashSet<String>();
                try {
                    var inputs=hashes(op,opts);
                    manifest.put("scientific_input_sha256",inputs);
                    Map<String,Object> result=switch(op) {
                        case "run-original","fit-flow-original" -> AmpliconArchitectOriginal.run(op,opts,stage,dest);
                        case "fit-flow" -> AmpliconFlowFit.run(opts,dest);
                        case "endpoint-bins" -> AmpliconStudy.bins(opts,dest);
                        case "compare-overlap" -> AmpliconStudy.proportion(opts,dest);
                        default -> AmpliconArchitectNative.run(op,opts,dest);
                    };
                    if(!inputs.equals(hashes(op,opts))) throw new IOException("An input changed during the analysis");
                    manifest.put("analysis",result);
                    if(result.get("warnings") instanceof List<?> notes) for(Object note:notes) warnings.add(note.toString());
                } catch(NoSuchFileException missing) {
                    code[0]=3;warnings.add("SKIP3. "+missing.getMessage()+". Supply the indicated file or install the listed dependency and retry in a new output directory.");
                } catch(Exception failure) {
                    code[0]=2;warnings.add("FAIL2. "+failure.getMessage()+". Check the assembly, inputs and runtime diagnostics before retrying in a new output directory.");
                }
                if(code[0]==0) try(var paths=Files.list(dest)) {
                    for(Path file:paths.toList()) Files.move(file,stage.resolve(file.getFileName()));
                }
                FollowupSupport.removeTree(dest);
                String status=switch(code[0]) {case 3->"skipped";case 2->"failed";default->warnings.isEmpty()?"completed":"completed-with-warnings";};
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# AmpliconArchitect "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(opts.get("out"));
            if(Files.exists(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(code[0]==0) out.println("Wrote AmpliconArchitect "+op+" to "+dest);
            return code[0];
        } catch(Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See ampliconarchitect --help and choose a new output directory.");return 2;
        }
    }
}
