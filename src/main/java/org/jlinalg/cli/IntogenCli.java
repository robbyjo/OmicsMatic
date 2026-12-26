/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;

final class IntogenCli {
    private IntogenCli() {}
    static final String HELP="""
        intogen export-source --out NEW
        intogen run-original --input COHORT --datasets DIR --containers DIR [--nextflow FILE]
            [--profile local|bbglab] [--annotations TSV] [--seed N] [--singularity FILE] --out NEW
        intogen combine-original --datasets DIR [--python FILE] [--rng-seed N] --oncodriveclustl FILE
            --dndscv FILE --oncodrivefml FILE --hotmaps FILE --smregions FILE --cbase FILE --mutpanning FILE --out NEW
        intogen ballots-original --python FILE [--top N] --oncodriveclustl FILE --dndscv FILE --oncodrivefml FILE
            --hotmaps FILE --smregions FILE --cbase FILE --mutpanning FILE --out NEW
        intogen dndscv-original --mutations FILE --datasets DIR [--rscript FILE] [--r-library DIR] --out NEW
        intogen stouffer --pvalues COHORT.step1b --weights COHORT.step2 --fml FILE [--cgc FILE] --out NEW
        intogen schulze --ballots TSV --weights COHORT.step2 [--cgc FILE] --out NEW
        Original commands use the pinned v2023 source. Both accept --timeout-seconds N.
        Ballot columns are METHOD, SYMBOL and RANK. Supply original ranks and weights.
        Exit 3 denotes an unavailable input or runtime; exit 2 denotes an invalid or failed analysis.
        """ + IntogenHotmaps.HELP + IntogenMutPanning.HELP + IntogenCbase.HELP + OncodriveClustl.HELP + OncodriveFml.HELP + SmRegions.HELP + IntogenFit.HELP + IntogenNative.HELP + IntogenRoles.HELP;

    static Path file(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new NoSuchFileException("--"+key+" "+path);
        return path;
    }

    private static Set<String> options(String op) {
        var keys=new HashSet<String>(Set.of("out"));
        switch (op) {
            case "hotmaps-prepare" -> keys.addAll(Set.of("vep","chain"));
            case "hotmaps-correct" -> keys.addAll(Set.of("hotspots","mupit"));
            case "hotmaps-original" -> keys.addAll(Set.of("mutations","vep","chain","cohort","datasets","hg19",
                    "python","signature","seed","timeout-seconds"));
            case "mutpanning-prepare" -> keys.addAll(Set.of("vep","chain"));
            case "mutpanning-filter" -> keys.addAll(Set.of("raw","filter-dir","masked","query","pslx","cohort","uniform"));
            case "cbase-prepare" -> keys.addAll(Set.of("vep","reference"));
            case "cbase-original" -> keys.addAll(Set.of("mutations","vep","reference","datasets","python","seed","timeout-seconds"));
            case "clustl" -> keys.addAll(Set.of("mutations","regions","reference","signature","seed"));
            case "fml" -> keys.addAll(Set.of("mutations","elements","scores","reference","signature","seed","sampling","sampling-max","min-hits","chunk-millions"));
            case "smregions" -> keys.addAll(Set.of("mutations","elements","regions","reference","signature","seed","sampling","muts-min"));
            case "fit" -> {
                keys.addAll(IntogenTables.METHODS);
                keys.addAll(Set.of("cgc","top","stouffer","refine-python","rng-seed","timeout-seconds"));
            }
            case "export-source" -> { }
            case "run-original" -> keys.addAll(Set.of("input","datasets","containers","nextflow","profile","annotations","seed","singularity","timeout-seconds"));
            case "combine-original" -> {
                keys.addAll(Set.of("datasets","python","rng-seed","timeout-seconds"));
                keys.addAll(IntogenTables.METHODS);
            }
            case "dndscv-original" -> keys.addAll(Set.of("datasets","mutations","rscript","r-library","timeout-seconds"));
            case "ballots-original" -> {
                keys.addAll(Set.of("python","top","timeout-seconds"));
                keys.addAll(IntogenTables.METHODS);
            }
            case "stouffer" -> keys.addAll(Set.of("pvalues","weights","fml","cgc"));
            case "roles" -> keys.addAll(Set.of("dndscv","combined","review"));
            case "p111-selection" -> keys.add("dndscv");
            case "schulze" -> keys.addAll(Set.of("ballots","weights","cgc"));
            default -> keys.addAll(IntogenNative.options(op));
        }
        return keys;
    }

    private static void remove(Path root) throws IOException {
        Files.walkFileTree(root,new SimpleFileVisitor<>() {
            @Override public FileVisitResult visitFile(Path file,BasicFileAttributes attrs) throws IOException {
                Files.delete(file);return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult postVisitDirectory(Path dir,IOException failure) throws IOException {
                if(failure!=null) throw failure;
                Files.delete(dir);return FileVisitResult.CONTINUE;
            }
        });
    }

    private static Map<String,String> inputHashes(Map<String,String> opts) throws IOException {
        var hashes=new LinkedHashMap<String,String>();
        var names=new ArrayList<>(List.of("pvalues","weights","fml","cgc","ballots","drivers","cohorts","genes",
                "combined","annotations","input","mutations","review","elements","regions","reference","signature","scores","vep",
                "chain","raw","masked","query","pslx","hotspots","mupit"));
        names.addAll(IntogenTables.METHODS);
        for (String name:names) if (opts.containsKey(name)) {
            Path input=Path.of(opts.get(name)).toAbsolutePath().normalize();
            if (name.equals("input") && Files.isDirectory(input)) {
                if (Path.of(opts.get("out")).toAbsolutePath().normalize().startsWith(input))
                    throw new IOException("Place --out outside the OpenVariant input directory");
                try (var files=Files.walk(input)) {
                    for (var file:files.filter(Files::isRegularFile).sorted().toList())
                        hashes.put(file.toString(),FollowupSupport.hash(file));
                }
            } else if (Files.isRegularFile(input) && !hashes.containsKey(input.toString())) {
                hashes.put(input.toString(),FollowupSupport.hash(input));
                if (name.equals("scores") || name.equals("reference")) {
                    Path index=Path.of(input + (name.equals("scores") ? ".tbi" : ".fai"));
                    if (Files.isRegularFile(index)) hashes.put(index.toString(),FollowupSupport.hash(index));
                }
            }
        }
        IntogenMutPanning.hashReferences(opts,hashes);
        return hashes;
    }

    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if (args.length==0 || args.length==1 && Set.of("help","-h","--help").contains(args[0])) {stdout.print(HELP);return 0;}
        try {
            String op=args[0];
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            int[] exit={0};
            FollowupSupport.externalTransaction(opts,"intogen-"+op,(stage,manifest)->{
                Path work=Files.createDirectory(stage.resolve("work")),products=Files.createDirectory(stage.resolve("products"));
                var notes=new ArrayList<String>();
                try {
                    var hashes=inputHashes(opts);
                    manifest.put("scientific_input_sha256",hashes);
                    Map<String,Object> result=switch(op) {
                        case "export-source","run-original","combine-original","ballots-original","dndscv-original" -> new IntogenOriginal(opts,manifest,stage,work,products).run(op);
                        case "hotmaps-prepare","hotmaps-correct","hotmaps-original" -> IntogenHotmaps.run(op,opts,manifest,
                                work,products,new IntogenOriginal(opts,manifest,stage,work,products));
                        case "mutpanning-prepare","mutpanning-filter" -> IntogenMutPanning.run(op,opts,products);
                        case "cbase-original","cbase-prepare" -> IntogenCbase.run(op.equals("cbase-prepare"),opts,manifest,
                                work,products,new IntogenOriginal(opts,manifest,stage,work,products));
                        case "clustl" -> OncodriveClustl.run(opts,products);
                        case "fml" -> OncodriveFml.run(opts,products);
                        case "smregions" -> SmRegions.run(opts,products);
                        case "fit" -> IntogenFit.run(opts,products,new IntogenOriginal(opts,manifest,stage,work,products));
                        case "stouffer" -> IntogenStouffer.run(opts,products);
                        case "roles" -> IntogenRoles.run(opts,products);
                        case "p111-selection" -> IntogenSelection.run(opts,products);
                        case "schulze" -> IntogenElection.run(opts,products);
                        default -> IntogenNative.run(op,opts,products);
                    };
                    if (!hashes.equals(inputHashes(opts))) throw new IOException("An input changed while the analysis was running");
                    manifest.put("analysis",result);
                    if (result.get("warnings") instanceof List<?> warnings) for(var row:warnings) notes.add(row.toString());
                } catch (NoSuchFileException | IntogenOriginal.Unavailable missing) {
                    exit[0]=3;notes.add("SKIP3. "+missing.getMessage()+". Supply the indicated input or installed dependency and retry in a new output directory.");
                } catch (Exception fail) {
                    exit[0]=2;notes.add("FAIL2. "+fail.getMessage()+". Check the inputs, release and available diagnostics before retrying in a new directory.");
                } finally { remove(work); }
                if(exit[0]==0) try(var files=Files.list(products)) {
                    for (var file:files.toList()) Files.move(file,stage.resolve(file.getFileName()));
                }
                remove(products);
                String status=exit[0]==3?"skipped":exit[0]==2?"failed":notes.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                if (!notes.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# IntOGen "+status+"\n\n"+String.join("\n\n",notes)+"\n");
            });
            Path out=Path.of(opts.get("out"));
            if(Files.isRegularFile(out.resolve("WARNINGS.md"))) stderr.print(Files.readString(out.resolve("WARNINGS.md")));
            if(exit[0]==0) stdout.println("Wrote IntOGen "+op+" to "+out);
            return exit[0];
        } catch(Exception exc) {
            stderr.println("FAIL2. "+exc.getMessage()+". See intogen --help and use a new output directory.");return 2;
        }
    }
}
