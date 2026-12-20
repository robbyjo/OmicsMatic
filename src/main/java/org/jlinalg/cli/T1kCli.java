/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** T1K human WGS adapter, existing-call conversion and P247 per-copy evaluation summary. */
public final class T1kCli {
    private T1kCli() {}

    private static final String HELP = """
            t1k run --runtime DIR --panel hla|kir --reference DNA.fa --read1 R1.fq --read2 R2.fq
              --sample ID [--timeout 21600] --out NEW
            t1k convert --genotype SAMPLE_genotype.tsv --allele SAMPLE_allele.tsv --sample ID --out NEW
            t1k evaluate --table t1k.csv.gz --out NEW
            Run uses T1K 1.0.5-r199 from install_t1k.py (Linux x86-64) and one CPU.
            Supply an unwrapped T1K DNA index and matching paired FASTQ, plain or gzip.
            Convert and evaluate run in Java. Keep both input tables from one sample/run.
            Evaluate summarizes existing P247 per-copy scores. Retain masked and missing copies.
            Review WARNINGS.md and analysis-status.json. SKIP3 missing prerequisites,
            FAIL2 invalid inputs or failed runtime, NO_RESULT no usable calls or comparisons.
            """;

    static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) { super(message); }
    }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            Set<String> allowed=switch(mode) {
                case "run" -> Set.of("runtime","panel","reference","read1","read2","sample","timeout","out");
                case "convert" -> Set.of("genotype","allele","sample","out");
                case "evaluate" -> Set.of("table","out");
                default -> throw new IllegalArgumentException("Use t1k run, convert or evaluate.");
            };
            var opts=options(Arrays.copyOfRange(args,1,args.length),allowed);
            var warnings=new ArrayList<String>();
            int[] code={0};
            externalTransaction(opts,"t1k "+mode,(dir,meta)->{
                String status;
                try {
                    boolean result=analyze(mode,opts,dir,meta,warnings);
                    status=result ? "completed":"no_result";
                    if (!result) warnings.add("NO_RESULT. No usable calls or comparisons. Check coverage, input availability and panel choice.");
                } catch (Unavailable unavailable) {
                    code[0]=3;
                    status="skipped";
                    warnings.add("SKIP3. ANALYSIS SKIPPED. "+unavailable.getMessage()
                            +" If installation is prohibited, leave this run skipped. Use convert only with existing outputs.");
                } catch (Exception failure) {
                    if (failure instanceof InterruptedException) Thread.currentThread().interrupt();
                    code[0]=2;
                    status="failed";
                    warnings.add("FAIL2. ANALYSIS FAILED. "+failure.getMessage()
                            +" Check t1k --help, file integrity and the original run. Retry in a new directory.");
                }
                if (code[0]!=0) {
                    for (String name:List.of("summary.tsv","calls.tsv","predictions.tsv","t1k_genotype.tsv","t1k_allele.tsv"))
                        Files.deleteIfExists(dir.resolve(name));
                }
                meta.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# T1K "+mode+" — "+status+"\n\n"
                        +(warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            });
            warnings.forEach(err::println);
            out.println("Read WARNINGS.md, analysis-status.json and manifest.yaml. Keep sample identifiers and calls private.");
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+" Use t1k --help and a new writable folder.");
            return 2;
        }
    }

    private static boolean analyze(String mode, Map<String,String> opts, Path dir,
                                   Map<String,Object> meta, List<String> warnings) throws Exception {
        boolean upstream=mode.equals("run");
        Path runtime=upstream ? T1kRuntime.runtime(opts.get("runtime")) : null;
        var inputs=new LinkedHashMap<String,Path>();
        var checks=new LinkedHashMap<String,String>();
        List<String> keys=switch(mode) {
            case "run" -> List.of("reference","read1","read2");
            case "convert" -> List.of("genotype","allele");
            default -> List.of("table");
        };
        for (String key:keys) {
            String name=opts.getOrDefault(key,"");
            Path p=Path.of(name);
            if (name.isBlank() || !Files.isRegularFile(p) || !Files.isReadable(p))
                throw new Unavailable("Supply a readable --"+key+" file.");
            inputs.put(key,p.toRealPath());
            checks.put(key,hash(p));
        }
        meta.put("input_sha256",checks);
        boolean result;
        if (mode.equals("evaluate")) {
            var s=T1kEvaluation.summarize(inputs.get("table"),dir.resolve("summary.tsv"));
            meta.put("rows",s.rows());
            meta.put("retained_rows",s.retained());
            meta.put("samples",s.samples());
            meta.put("genes",s.genes());
            meta.put("complete_gene_sample_grid",s.completeGrid());
            warnings.add("RECONSTRUCTED SELECTION. Excluded "+(s.rows()-s.retained())
                    +" rows with <INPUT_MISSING>. Missing copies stay in the denominator. Confirm sample and locus selection against the intended cohort.");
            if (s.retained()>0 && !s.completeGrid())
                warnings.add("INCOMPLETE GRID. Some retained genes lack a comparison for one or more samples.");
            result=s.retained()>0;
        } else {
            String sample=opts.getOrDefault("sample","");
            if (!sample.matches("[a-zA-Z0-9][a-zA-Z0-9_.-]{0,127}"))
                throw new IllegalArgumentException("Supply --sample with a simple identifier starting with a letter or digit.");
            Path genotype=inputs.get("genotype"), allele=inputs.get("allele");
            boolean empty=false;
            if (upstream) {
                int seconds=integer(opts,"timeout",21600,1,604800);
                String panel=opts.getOrDefault("panel","");
                var genes=T1kRuntime.reference(inputs.get("reference"),panel);
                long pairs=T1kReads.check(inputs.get("read1"),inputs.get("read2"));
                meta.put("runtime_sha256",new TreeMap<>(T1kRuntime.COMPONENTS));
                meta.put("upstream_version","1.0.5-r199");
                meta.put("reference_genes",genes.size());
                meta.put("read_pairs",pairs);
                meta.put("arguments",T1kRuntime.arguments(panel));
                warnings.add("REFERENCE VERSION. Record the DNA index release. P247 does not establish the exact T1K index from the truth annotation release.");
                empty=pairs==0;
                if (!empty) {
                    T1kRuntime.execute(dir,runtime,panel,inputs,genes,seconds);
                    genotype=dir.resolve("t1k_genotype.tsv");
                    allele=dir.resolve("t1k_allele.tsv");
                }
            } else if (Files.isSameFile(genotype,allele)) {
                throw new IOException("Use separate genotype and representative allele tables from one sample.");
            }
            if (empty) {
                result=false;
            } else {
                var s=T1kCalls.convert(genotype,allele,sample,dir.resolve("predictions.tsv"),dir.resolve("calls.tsv"),upstream);
                meta.put("genes",s.genes());
                meta.put("called_slots",s.calledSlots());
                meta.put("positive_slots",s.positiveSlots());
                meta.put("ambiguous_slots",s.ambiguousSlots());
                meta.put("secondary_groups",s.secondaryGroups());
                meta.put("refinements",s.refinements());
                if (s.calledSlots()>s.positiveSlots())
                    warnings.add("ZERO QUALITY. "+(s.calledSlots()-s.positiveSlots())+" calls with Q=0 were retained for comparison. Treat them as low confidence.");
                if (s.ambiguousSlots()>0 || s.secondaryGroups()>0)
                    warnings.add("AMBIGUITY. Inspect candidates in calls.tsv. P247 predictions use only the first secondary group and refine prefixes in input order.");
                if (s.calledSlots()<2*s.genes())
                    warnings.add("MISSING SLOTS. Do not duplicate single calls or infer copy number from an absent slot.");
                result=s.positiveSlots()>0;
            }
        }
        for (var item:inputs.entrySet()) {
            if (!hash(item.getValue()).equals(checks.get(item.getKey())))
                throw new IOException("Input changed. Supply stable source files.");
        }
        return result;
    }
}
