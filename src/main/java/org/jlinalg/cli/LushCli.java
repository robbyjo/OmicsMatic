/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** P171. Two pinned external single-sample operations and an independent Java cohort filter. */
public final class LushCli {
    private LushCli() {}
    private static final String HELP = """
            lush-dnaseq call --bam F --bam-index F --reference F --fai F --runtime DIR [--threads 1] [--timeout SEC] --out NEW
            lush-dnaseq genotype --gvcf F --runtime DIR [--timeout SEC] --out NEW
            lush-dnaseq filter --vcf F [--rules paper|authors] [--missing unresolved|ignore] --out NEW
              call uses a coordinate-sorted, indexed one-sample BAM, matching FASTA and FAI.
              genotype requires one LUSH diploid BGZF gVCF. Check sample.tsv for GENOTYPES.
              Use the pinned Bgi-LUSH Linux x86-64 runtime under CC BY-NC-SA 4.0 if permitted.
              These operations do not run the study's GTX joint caller. Timeout defaults to 86400 s.
              filter needs a GT-first cohort VCF (plain or gzip). Default paper rules treat
              missing measurements as unresolved. Authors adds MAF >= 5% and chromosome call rate.
              SKIP3. Supply readable files or install only if permitted. Otherwise skip.
              FAIL2. Check options, inputs and runtime.log. Retry in a new directory.
              NO_RESULT. No usable rows. Read WARNINGS.md and decisions.tsv. See lush-dnaseq.md.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length <= 2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        String action = args[0];
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            boolean call = action.equals("call"), filter = action.equals("filter");
            var inputs = switch (action) {
                case "call" -> List.of("bam","bam-index","reference","fai");
                case "genotype" -> List.of("gvcf");
                case "filter" -> List.of("vcf");
                default -> throw new IllegalArgumentException("Choose call, genotype or filter");
            };
            var allowed = new HashSet<>(inputs);
            allowed.add("out");
            allowed.addAll(filter ? List.of("rules","missing") : List.of("runtime","timeout"));
            if (call) allowed.add("threads");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("reference","P171, doi:10.1038/s41588-026-02678-9");
                Path work=Files.createDirectory(root.resolve("run"));
                Path output=Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    var files=new TreeMap<String,Path>();
                    var hashes=new TreeMap<String,String>();
                    for (String name:inputs) {
                        Path file=Path.of(FollowupSupport.required(options,name));
                        if (!Files.isRegularFile(file) || !Files.isReadable(file))
                            throw new NoSuchFileException("Supply a readable --"+name+" file");
                        files.put(name,file);
                        hashes.put(name,FollowupSupport.hash(file));
                    }
                    manifest.put("input_sha256",hashes);
                    long rows;
                    if (filter) {
                        String rules=options.getOrDefault("rules","paper");
                        if (!Set.of("paper","authors").contains(rules))
                            throw new IllegalArgumentException("Use --rules paper or authors");
                        String missing=options.getOrDefault("missing","unresolved");
                        manifest.put("rules",rules);
                        manifest.put("missing",missing);
                        if (missing.equals("ignore"))
                            warnings.add("WARNING. Absent quality metrics ignored. Review IGNORED_ flags in decisions.tsv. This cannot validate an unreported measurement.");
                        boolean authors=rules.equals("authors");
                        if (authors) warnings.add("Authors mode applies chromosome call rate and MAF >= 0.05 from the script. Check cohort membership.");
                        var s=WheatVariantFilter.apply(files.get("vcf"),output,missing,authors);
                        if (s.unresolved()>0) warnings.add("WARNING. "+s.unresolved()+" rows unresolved. Supply annotated calls or review MISSING_ flags in decisions.tsv.");
                        rows=s.retained();
                        Files.writeString(output.resolve("summary.tsv"),"records\tretained\trejected\tunresolved\tsamples\n"+
                                s.records()+"\t"+rows+"\t"+s.rejected()+"\t"+s.unresolved()+"\t"+s.samples()+"\n");
                    } else {
                        int threads=FollowupSupport.integer(options,"threads",1,1,128);
                        int timeout=FollowupSupport.integer(options,"timeout",86400,1,604800);
                        manifest.put("upstream_revision",LushRuntime.REVISION);
                        manifest.put("threads",threads);
                        manifest.put("timeout_seconds",timeout);
                        manifest.put("profile",call?"HC 2.2.0 GVCF PCR NONE BQ 20":"GenotypeGVCFs 1.1.0 confidence 10");
                        warnings.add("Single sample only. GTX joint genotyping was not run. Do not treat this output as cohort calls.");
                        Path exe=LushRuntime.verify(options.get("runtime"),call);
                        rows=LushRuntime.execute(call,exe,files,threads,timeout,work,output,root.resolve("runtime.log"),warnings);
                        LushRuntime.verify(options.get("runtime"),call);
                        Files.writeString(output.resolve("summary.tsv"),"operation\trecords\n"+action+"\t"+rows+"\n");
                    }
                    manifest.put("output_records",rows);
                    for (String name:inputs) if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                        throw new IOException("Input changed while reading --"+name);
                    status=rows>0?"completed":"NO_RESULT";
                    if (rows==0) warnings.add(0,"NO_RESULT. No retained calls. Review summary.tsv and any decisions.tsv. Do not infer biological absence.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore required inputs or install only if permitted. Otherwise skip. ":"FAIL2. Check data, settings and any runtime.log. ")+message(ex)+". See lush-dnaseq --help and retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(output)) {
                        for (Path p : files.toList()) Files.move(p,root.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(work);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# lush-dnaseq "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            if (filter) FollowupSupport.transaction(options,"lush-dnaseq filter",job);
            else FollowupSupport.externalTransaction(options,"lush-dnaseq "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See lush-dnaseq --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
