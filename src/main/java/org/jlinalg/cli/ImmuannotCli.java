/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Assembly annotations and per-copy P247 comparisons. */
public final class ImmuannotCli {
    private ImmuannotCli() {}

    private static final String HELP = """
            immuannot run --runtime DIR --sample ID --assembly H1.fa[.gz] [--assembly2 H2.fa[.gz]]
              [--timeout 21600] --out NEW
            immuannot convert --samples cohort.tsv --out NEW
            immuannot compare --baseline baseline.tsv --predictions predictions.tsv --out NEW
            Run requires Linux x86-64 and the pinned install_immuannot.py directory. One CPU per run.
            Convert accepts a tab-delimited manifest with header sample, hap1, hap2 in that order.
            Use . for a missing second GTF. Use compare with baseline.tsv and T1K predictions.tsv.
            Use t1k evaluate --table scores.tsv for pooled summary counts.
            Read WARNINGS.md. SKIP3 missing prerequisites, FAIL2 invalid data or software failure,
            NO_RESULT no consensus transcripts or no shared comparisons.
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
                case "run" -> Set.of("runtime","sample","assembly","assembly2","timeout","out");
                case "convert" -> Set.of("samples","out");
                case "compare" -> Set.of("baseline","predictions","out");
                default -> throw new IllegalArgumentException("Use immuannot run, convert or compare.");
            };
            var opts=options(Arrays.copyOfRange(args,1,args.length),allowed);
            var warnings=new ArrayList<String>();
            int[] code={0};
            externalTransaction(opts,"immuannot "+mode,(dir,meta)->{
                String status;
                try {
                    boolean result=analyze(mode,opts,dir,meta,warnings);
                    status=result ? "completed":"no_result";
                    if (!result) warnings.add("NO_RESULT. No consensus transcripts or no shared comparisons. Check the assembly, identifiers and annotations.");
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
                            +" Check immuannot --help, file integrity and any haplotype logs. Retry in a new directory.");
                }
                if (code[0]!=0) {
                    for (String name:List.of("hap1.gtf.gz","hap2.gtf.gz","baseline.tsv","scores.tsv","summary.tsv"))
                        Files.deleteIfExists(dir.resolve(name));
                }
                meta.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# Immuannot "+mode+" — "+status+"\n\n"
                        +(warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            });
            warnings.forEach(err::println);
            out.println("Read WARNINGS.md, analysis-status.json and manifest.yaml. Keep sample identifiers and calls private.");
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+" Use immuannot --help and a new writable folder.");
            return 2;
        }
    }

    private static Path input(String key, String value, Path relativeTo, Map<Path,String> hashes) throws IOException {
        if (value==null || value.isBlank()) throw new Unavailable("Supply "+key+".");
        Path p=relativeTo.resolve(value);
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new Unavailable("Check read access to "+key+".");
        p=p.toRealPath();
        if (!hashes.containsKey(p)) hashes.put(p,hash(p));
        return p;
    }

    private static String id(String value) {
        if (value==null || !value.matches("[A-Za-z0-9][A-Za-z0-9._-]{0,127}"))
            throw new IllegalArgumentException("Use a simple sample identifier starting with a letter or digit.");
        return value;
    }

    private static Map<String,List<Path>> cohort(Path file, Map<Path,String> hashes) throws IOException {
        var samples=new LinkedHashMap<String,List<Path>>();
        try (var reader=Files.newBufferedReader(file)) {
            if (!"sample\thap1\thap2".equals(reader.readLine()))
                throw new IOException("Expected TSV header sample, hap1, hap2. Use . for an absent second haplotype.");
            String line;
            int n=1;
            while ((line=reader.readLine())!=null) {
                n++;
                String[] cols=line.split("\t",-1);
                if (cols.length!=3 || cols[1].equals(".") || cols[1].isBlank() || cols[2].isBlank())
                    throw new IOException("Check annotation paths at line "+n+". Use . for an absent second GTF.");
                String sample=id(cols[0]);
                if (samples.containsKey(sample)) throw new IOException("Repeated sample identifier at line "+n+".");
                Path first=input("hap1 at line "+n,cols[1],file.getParent(),hashes);
                if (cols[2].equals(".")) samples.put(sample,List.of(first));
                else {
                    Path second=input("hap2 at line "+n,cols[2],file.getParent(),hashes);
                    if (Files.isSameFile(first,second))
                        throw new IOException("Repeated haplotype file at line "+n+". Check phase or use . for hap2.");
                    samples.put(sample,List.of(first,second));
                }
            }
        }
        return samples;
    }

    private static boolean analyze(String mode, Map<String,String> opts, Path dir, Map<String,Object> meta,
                                   List<String> alerts) throws Exception {
        Path cwd=Path.of("").toAbsolutePath();
        var hashes=new LinkedHashMap<Path,String>();
        Map<String,String> records=new LinkedHashMap<>();
        meta.put("input_sha256",records);
        boolean result;
        if (mode.equals("compare")) {
            Path base=input("--baseline",opts.get("baseline"),cwd,hashes);
            Path pred=input("--predictions",opts.get("predictions"),cwd,hashes);
            Path scores=dir.resolve("scores.tsv");
            var v=ImmuannotCompare.compare(base,pred,scores);
            var pooled=T1kEvaluation.summarize(scores,dir.resolve("summary.tsv"));
            meta.put("score_rows",v.rows());
            meta.put("gene_sample_pairs",v.pairs());
            meta.put("shared_pairs",v.sharedPairs());
            meta.put("unpaired_copies",v.unpairedCopies());
            meta.put("summary_rows_retained",pooled.retained());
            alerts.add("REFERENCE CHOICE. Confirm matching assemblies, allele releases and sample identifiers. "
                    +"Summary excludes unavailable inputs and retains missing copies. Panel availability is NA.");
            if (v.unpairedCopies()>0) alerts.add("UNPAIRED COPIES. Review "+v.unpairedCopies()
                    +" unmatched slots in scores.tsv. Distinguish unavailable inputs from unequal copy numbers.");
            result=v.sharedPairs()>0;
        } else {
            Map<String,List<Path>> samples;
            if (mode.equals("run")) {
                Path root=ImmuannotRuntime.check(opts.get("runtime"));
                int timeout=integer(opts,"timeout",21600,1,604800);
                String sample=id(opts.get("sample"));
                List<Path> assemblies=new ArrayList<>(), annotations=new ArrayList<>();
                assemblies.add(input("--assembly",opts.get("assembly"),cwd,hashes));
                if (opts.containsKey("assembly2")) {
                    Path second=input("--assembly2",opts.get("assembly2"),cwd,hashes);
                    if (Files.isSameFile(assemblies.get(0),second)) throw new IOException("Use distinct phased assemblies.");
                    assemblies.add(second);
                }
                meta.put("runtime_manifest_sha256",ImmuannotRuntime.INVENTORY);
                meta.put("revision","e8da19c10e3563bf5d7ffd35fd85fd01dbebd6d4");
                meta.put("references","IPD-IMGT/HLA 3.55.0, IPD-KIR 2.13.0, RefSeq C4");
                meta.put("threads",1);
                meta.put("original_allele_table_sha256",ImmuannotRuntime.ORIGINAL);
                meta.put("temporary_allele_table_sha256",ImmuannotRuntime.REPAIRED);
                alerts.add("REFERENCE ADJUSTMENT. Data-2024Feb02 line 41128 (HLA00895x, supplemental HLA-DRB3, "
                        +"labeled 3.52.0) joins two field pairs with spaces. Only these two separators are changed "
                        +"to tabs in a temporary copy. Both uncompressed digests are verified. The installed original is unchanged.");
                for (int i=0;i<assemblies.size();i++) {
                    int count=ImmuannotRuntime.execute(root,assemblies.get(i),dir,i+1,timeout);
                    meta.put("hap"+(i+1)+"_transcripts",count);
                    annotations.add(dir.resolve("hap"+(i+1)+".gtf.gz"));
                }
                ImmuannotRuntime.check(root.toString());
                samples=Map.of(sample,annotations);
            } else {
                samples=cohort(input("--samples",opts.get("samples"),cwd,hashes),hashes);
                alerts.add("EXISTING ANNOTATIONS. Verify the original database versions and haplotype order before comparing.");
            }
            var c=ImmuannotCalls.convert(samples,dir.resolve("baseline.tsv"));
            meta.put("samples",c.samples());
            meta.put("baseline_rows",c.rows());
            meta.put("consensus_transcripts",c.transcripts());
            meta.put("ambiguous_transcripts",c.ambiguous());
            meta.put("missing_cells",c.missing());
            meta.put("unknown_cells",c.unknown());
            meta.put("haploid_cells",c.haploid());
            meta.put("empty_annotations",c.emptyAnnotations());
            if (c.missing()>0) alerts.add("ZERO COPY. "+c.missing()+" cells are <MISSING>. On partial assemblies a locus may simply be outside the supplied sequence.");
            if (c.haploid()>0) alerts.add("HAPLOID. The study converter labels an omitted or empty second annotation as <HAPLOID>. Verify ploidy.");
            if (c.emptyAnnotations()>0) alerts.add("EMPTY ANNOTATION. Check "+c.emptyAnnotations()+" files with no gene information.");
            if (c.unknown()>0) alerts.add("UNKNOWN. "+c.unknown()+" cells lack a consensus. Review gene coverage in the GTF files.");
            if (c.ambiguous()>0) alerts.add("AMBIGUITY. Alternative alleles are separated by | and copies by semicolons. Retain their order.");
            result=c.transcripts()>0;
        }
        for (var e:hashes.entrySet()) {
            if (!hash(e.getKey()).equals(e.getValue())) throw new IOException("Input changed. Use stable files.");
            records.put(e.getKey().toString(),e.getValue());
        }
        return result;
    }
}
