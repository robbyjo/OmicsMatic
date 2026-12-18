/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** P109 and P247 pangenome genotyping, merge and aggregate comparisons. */
public final class PanGenieCli {
    private PanGenieCli() {}
    private static final String HELP = """
            pangenie index --release 3.0.2 --runtime DIR --reference ref.fa --panel phased.vcf --out NEW
            pangenie genotype --release 3.0.2 --runtime DIR --index INDEX_DIR --sample NAME
              --reads R1.fq.gz [--reads2 R2.fq.gz] --out NEW
            pangenie genotype --release 2.1.0 --runtime DIR --reference ref.fa --panel phased.vcf
              --sample NAME --reads R1.fq.gz [--reads2 R2.fq.gz] --out NEW
              Use --threads N and --hash-size N for index and genotype. Genotype accepts --count-threads N.
              Check memory first. Jellyfish defaults to 3000000000 hash entries. Use only trusted indexes.
              P109 reports 2.1.0 without a split executable. P247 v3.02 is interpreted as 3.0.2.
            pangenie merge --list genotype-directories.txt --out NEW
              External operations need Linux. Use --timeout SECONDS per process (default 86400).
            pangenie summarize --vcf result_genotyping.vcf --sample NAME --out NEW
            pangenie compare --source varcall-v0.15.1.csv.gz --loci cmrg.txt --out NEW
              Read WARNINGS.md and analysis-status.json. For SKIP3 restore missing inputs or tools
              when allowed. Otherwise skip. For FAIL2 check inputs, versions and logs before retrying.
              NO_RESULT means no callable records. See docs/literature/pangenie.md.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    private static boolean analyze(String action,PanGenieRun r) throws IOException,InterruptedException {
        return switch (action) {
            case "index","genotype" -> PanGenieWorkflow.call(r,action.equals("index"));
            case "merge" -> PanGenieWorkflow.merge(r);
            case "summarize" -> {
                long n=PanGenieVcf.summarize(r.file("vcf"),r.output.resolve("records.tsv"),r.required("sample"));
                r.manifest.put("called_records",n);
                r.warnings.add("Raw caller values retained. UK=0 is not proof of absence. No release inferred.");
                yield n>0;
            }
            case "compare" -> {
                long n=PanGenieComparison.summarize(r.file("source"),r.file("loci"),r.output.resolve("comparison.tsv"));
                r.manifest.put("comparison_rows",n);
                r.warnings.add("P247 published count analysis only. Use the full panel and selected loci. "
                        +"Missing FN is zero. Zero denominators give one. Preserve reported fractional counts and rounding differences. "
                        +"High thresholds are 10 for PanGenie and 1 for Locityper. Do not interpret this as held-out validation.");
                yield n>0;
            }
            default -> throw new IOException("Unknown action");
        };
    }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length <= 2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        String action = args[0];
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            var allowed = switch (action) {
                case "index" -> Set.of("release","runtime","reference","panel","threads","hash-size","timeout","out");
                case "genotype" -> Set.of("release","runtime","reference","panel","index","sample","reads","reads2",
                        "threads","count-threads","hash-size","timeout","out");
                case "merge" -> Set.of("list","timeout","out");
                case "summarize" -> Set.of("vcf","sample","out");
                case "compare" -> Set.of("source","loci","out");
                default -> throw new IllegalArgumentException("Use index, genotype, summarize, merge or compare");
            };
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            boolean external=Set.of("index","genotype","merge").contains(action);
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("external_execution",external);
                Path work=Files.createDirectory(root.resolve("run"));
                Path output=Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    var task=new PanGenieRun(options,root,work,output,manifest,warnings);
                    boolean result=analyze(action,task);
                    task.verify();
                    status=result ? "completed" : "NO_RESULT";
                    if (!result) warnings.add(0,"NO_RESULT. No callable results. Check the sample, coverage and panel.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof AccessDeniedException || ex instanceof NoSuchFileException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. Restore readable inputs. " + (external ?
                            "Check GNU time, bgzip, tabix, bcftools and use docs/literature/pangenie/prepare.py if permitted. Otherwise skip this analysis. " : "") :
                            "FAIL2. Check the inputs, options and any step logs. ") + message(ex) +
                            ". See pangenie --help and retry in a new directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# pangenie "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            if (external) FollowupSupport.externalTransaction(options,"pangenie "+action,job);
            else FollowupSupport.transaction(options,"pangenie "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See pangenie --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
