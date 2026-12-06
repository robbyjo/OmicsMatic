/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;

final class WarpExomeCli {
    private WarpExomeCli() {}

    static final String HELP="""
        warp-exome validate-original --release 3.0.0|3.0.4 --womtool-jar FILE [--inputs JSON] --out NEW
        warp-exome run-original --release 3.0.0|3.0.4 --cromwell-jar FILE --inputs JSON [--config HOCON] --out NEW
        Both take --entry exome|bam-to-gvcf|haplotype-caller|scatter|contamination-resources|check-contamination|merge-vcfs.
        The default entry is the complete Broad exome workflow. Use validate-original to produce its input template.
        Use --engine-java FILE to select the engine JVM, --timeout-seconds N for a time limit,
        and --options JSON for supported Cromwell workflow options. Local WDL File inputs resolve beside the input JSON.
        outputs.json lists scientific products relative to the published directory or at their original remote URI.
        """ + WarpExomeNative.HELP;

    static Path input(Map<String,String> opts,String name) throws IOException {
        Path p=Path.of(FollowupSupport.required(opts,name)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new NoSuchFileException("--"+name+" "+p);
        return p;
    }

    private static void remove(Path root) throws IOException {
        Files.walkFileTree(root,new SimpleFileVisitor<>() {
            @Override public FileVisitResult visitFile(Path file,BasicFileAttributes attrs) throws IOException {
                Files.delete(file);return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult postVisitDirectory(Path dir,IOException failure) throws IOException {
                if (failure!=null) throw failure;
                Files.delete(dir);return FileVisitResult.CONTINUE;
            }
        });
    }

    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if (args.length==0 || args.length==1 && Set.of("-h","--help","help").contains(args[0])) {stdout.print(HELP);return 0;}
        try {
            String op=args[0];
            boolean validate=op.equals("validate-original"),original=validate || op.equals("run-original");
            var allowed=new HashSet<String>(Set.of("out"));
            if (original) {
                allowed.addAll(Set.of("entry","release","engine-java","timeout-seconds","inputs"));
                if (validate) allowed.add("womtool-jar");
                else allowed.addAll(Set.of("cromwell-jar","config","options"));
            } else allowed.addAll(WarpExomeNative.options(op));
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"warp-exome-"+op,(stage,manifest)->{
                Path products=Files.createDirectory(stage.resolve("products")),work=Files.createDirectory(stage.resolve("work"));
                var notes=new ArrayList<String>();
                try {
                    Map<String,Object> result;
                    if (original) result=new WarpExomeOriginal(opts,stage,work,products,manifest,validate).run();
                    else {
                        var inputs=new LinkedHashMap<Path,String>();
                        for (String k:List.of("targets","sites-bed","sites-ud","sites-mu","self-sm","intervals")) if (opts.containsKey(k)) {
                            Path p=input(opts,k);inputs.put(p,FollowupSupport.hash(p));
                        }
                        var provenance=new LinkedHashMap<String,String>();
                        inputs.forEach((p,h)->provenance.put(p.toString(),h)); manifest.put("scientific_input_sha256",provenance);
                        result=WarpExomeNative.run(op,opts,products);
                        for (var e:inputs.entrySet()) if (!FollowupSupport.hash(e.getKey()).equals(e.getValue())) throw new IOException("Input changed: "+e.getKey());
                    }
                    manifest.put("analysis",result);
                    if (result.get("warnings") instanceof List<?> warnings) for (var w:warnings) notes.add(w.toString());
                } catch (NoSuchFileException | WarpExomeOriginal.Missing missing) {
                    code[0]=3;notes.add("SKIP3. "+missing.getMessage()+". Supply the listed file, engine, or backend dependency and retry in a new output directory.");
                } catch (Exception failure) {
                    code[0]=2;notes.add("FAIL2. "+failure.getMessage()+". Check the release, inputs, engine logs and available task diagnostics, then retry in a new output directory.");
                } finally { remove(work); }
                if (code[0]==0) try (var list=Files.list(products)) {
                    for (var p:list.toList()) Files.move(p,stage.resolve(p.getFileName()));
                }
                remove(products);
                String status=switch (code[0]) {case 2->"failed";case 3->"skipped";default->notes.isEmpty()?"completed":"completed-with-warnings";};
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if (!notes.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# WARP exome "+status+"\n\n"+String.join("\n\n",notes)+"\n");
            });
            Path destination=Path.of(opts.get("out"));Path warning=destination.resolve("WARNINGS.md");
            if (Files.isRegularFile(warning)) stderr.print(Files.readString(warning));
            if (code[0]==0) stdout.println("Wrote WARP exome "+op+" to "+destination);
            return code[0];
        } catch (Exception e) {
            stderr.println("FAIL2. "+e.getMessage()+". See warp-exome --help and use a fresh output directory.");return 2;
        }
    }
}
