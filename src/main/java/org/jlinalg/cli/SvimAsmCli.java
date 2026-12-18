/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Structural variant comparisons for P109, with explicit roles and version provenance. */
public final class SvimAsmCli {
    private SvimAsmCli() {}
    private static final String HELP = """
            svim-asm call --release 1.0.2|1.0.3 --mode haploid|diploid --sample ID
              --reference LOCUS.fa --bam HAP1.bam [--bam2 HAP2.bam] --runtime DIR --out NEW
              [--fai FILE] [--bam-index FILE] [--bam2-index FILE]
            svim-asm bench --base BASE.vcf.gz --comp COMP.vcf.gz --regions CONFIDENT.bed
              --runtime DIR --out NEW
              For call and bench use --bcftools FILE if absent on PATH and --timeout SECONDS
              to change the per-step timeout. Supply existing assembly alignments to call.
              Supplementary Method 5 reports 1.0.2. The article reports 1.0.3.
              Truvari 4.1.0 rejects --multimatch. Bench uses --pick multi.
            svim-asm filter --vcf GRAPH.vcf.gz --stage reference|alleles|both|population --out NEW
              Native P109 vcfbub 0.1.0 filters. Use LV/PS graph VCFs only. Population applies the 100 kb REF limit.
            svim-asm metrics --summary summary.json --out NEW
              Verify unweighted metrics from a Truvari 4.1.0 summary in Java.
            For SKIP3 restore prerequisites or skip analysis. For FAIL2 inspect input layout,
            settings and step logs. Review WARNINGS.md and analysis-status.json, including
            NO_RESULT. Use a fresh output directory. See docs/literature/svim-asm.md.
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
            var allowed = switch (action) {
                case "call" -> Set.of("release","mode","sample","reference","bam","bam2","bam-index","bam2-index",
                        "fai","runtime","bcftools","timeout","out");
                case "bench" -> Set.of("base","comp","regions","runtime","bcftools","timeout","out");
                case "filter" -> Set.of("vcf","stage","out");
                case "metrics" -> Set.of("summary","out");
                default -> throw new IllegalArgumentException("Use call, bench, filter or metrics");
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            boolean external = action.equals("call") || action.equals("bench");
            FollowupSupport.Job job = (root,manifest) -> {
                manifest.put("external_execution",external);
                Path work = Files.createDirectory(root.resolve("run"));
                Path output = Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    boolean result;
                    if (external) {
                        String release = "4.1.0";
                        if (action.equals("call")) {
                            release = FollowupSupport.required(options,"release");
                            if (!Set.of("1.0.2","1.0.3").contains(release))
                                throw new IOException("Choose --release 1.0.2 or 1.0.3");
                            checkCall(options);
                        }
                        var runtime = new SvimAsmRuntime(options,root,work,manifest,release);
                        result = action.equals("call") ? call(options,runtime,output,manifest,warnings)
                                : GrapeBenchmark.run(runtime,options,manifest,output,warnings);
                        runtime.verify();
                    } else {
                        var pin = AnalysisFileSupport.input(options,action.equals("filter") ? "vcf" : "summary");
                        manifest.put("source_sha256",pin.sha256());
                        if (action.equals("filter")) {
                            manifest.put("version","0.1.0");
                            String stage = FollowupSupport.required(options,"stage");
                            long n = Vcfbub.filter(pin.path(),output.resolve("filtered.vcf"),stage);
                            manifest.put("retained",n);
                            warnings.add("P109 graph filtering only. LV and PS remain unchanged after rescue. " +
                                    "Review the selected stage before downstream normalization or genotyping.");
                            result = n > 0;
                        } else {
                            manifest.put("version","4.1.0");
                            result = TruvariMetrics.summarize(pin.path(),output.resolve("metrics.tsv"));
                        }
                        pin.check();
                        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Changed input file");
                    }
                    status = result ? "completed" : "NO_RESULT";
                    if (!result) warnings.add(0,(action.equals("metrics") || action.equals("bench"))
                            ? "NO_RESULT. F1 is undefined. Check empty call sets, TP counts, direction and region selection. NA is not zero."
                            : "NO_RESULT. No output records. Check reference, alignment or graph input and thresholds.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. Restore readable inputs. " + (external ?
                            "Check BCFtools and use docs/literature/svim-asm/prepare.py if permitted. Otherwise skip this analysis. " : "") :
                            "FAIL2. Check the inputs, options and any step logs. ") + message(ex) +
                            ". See svim-asm --help and retry in a new directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# svim-asm "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            if (external) FollowupSupport.externalTransaction(options,"svim-asm "+action,job);
            else FollowupSupport.transaction(options,"svim-asm "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See svim-asm --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }

    static void checkCall(Map<String,String> o) throws IOException {
        String mode = FollowupSupport.required(o,"mode");
        if (!Set.of("haploid","diploid").contains(mode)) throw new IOException("Use haploid or diploid");
        if (mode.equals("diploid") != o.containsKey("bam2") || mode.equals("haploid") && o.containsKey("bam2-index"))
            throw new IOException("Supply --bam2 only and always in diploid mode");
        if (!FollowupSupport.required(o,"sample").matches("[A-Za-z0-9_][A-Za-z0-9_.-]*"))
            throw new IOException("Supply a simple sample ID starting with a letter, digit or underscore");
    }

    static List<String> command(String exe,String mode,String sample) {
        var args = new ArrayList<>(List.of(exe,mode,"--query_names","--interspersed_duplications_as_insertions",
                "--min_sv_size","50","--sample",sample,"calls","first.bam"));
        if (mode.equals("diploid")) args.add("second.bam");
        args.add("reference.fa");
        return args;
    }

    private static void alignment(Map<String,String> o, SvimAsmRuntime rt,
                                  String key,String name,Path ref,Path fai) throws IOException {
        Path file = Path.of(FollowupSupport.required(o,key));
        String suffix = !Files.exists(Path.of(file+".bai")) && Files.exists(Path.of(file+".csi")) ? ".csi" : ".bai";
        Path index = Path.of(o.getOrDefault(key+"-index",file+suffix));
        Path bam = rt.link(file,name);
        Path idx = rt.link(index,name+(index.toString().endsWith(".csi") ? ".csi" : ".bai"));
        PbsvInput.validateSingleSample(bam,idx,ref,fai,null,false);
    }

    static void checkLog(Path log) throws IOException {
        boolean complete = false;
        try (var reader = Files.newBufferedReader(log)) {
            for (String s; (s=reader.readLine()) != null;) {
                if (s.contains("[ERROR") || s.contains("[CRITICAL") || s.startsWith("Traceback ("))
                    throw new IOException("Upstream caller reported a failure. Inspect caller.log");
                if (s.contains("[INFO")) complete = s.endsWith("]  Done.");
            }
        }
        if (!complete) throw new IOException("Missing caller completion marker. Inspect caller.log");
    }

    private static boolean call(Map<String,String> o, SvimAsmRuntime rt, Path output,
                                Map<String,Object> manifest,List<String> warnings)
            throws IOException, InterruptedException {
        String mode = o.get("mode"), sample = o.get("sample");
        Path source = Path.of(FollowupSupport.required(o,"reference"));
        Path ref = rt.link(source,"reference.fa");
        Path fai = rt.link(Path.of(o.getOrDefault("fai",source+".fai")),"reference.fa.fai");
        alignment(o,rt,"bam","first.bam",ref,fai);
        if (mode.equals("diploid")) {
            if (Files.isRegularFile(Path.of(o.get("bam2")))
                    && Files.isSameFile(rt.work.resolve("first.bam"),Path.of(o.get("bam2"))))
                throw new IOException("Diploid calling needs two distinct haplotype alignments");
            alignment(o,rt,"bam2","second.bam",ref,fai);
        }
        warnings.add("P109 names 1.0.3 in the article and 1.0.2 in Supplementary Method 5. Using "+o.get("release")+
                " with the supplementary options. Check the assembly, PNT2T coordinates and haplotype order. " +
                "GT values are caller labels. A haploid run can emit 1/1. Protect query IDs.");
        rt.run(command(rt.executable,mode,sample),"caller",false);
        Path calls = rt.work.resolve("calls");
        Path raw = calls.resolve("variants.vcf");
        Path plot = calls.resolve("sv-lengths.png");
        SvimAsmRuntime.requireOutput(raw);
        SvimAsmRuntime.requireOutput(plot);
        try (var paths = Files.list(calls)) {
            var logs = paths.filter(p->p.getFileName().toString().matches("SVIM_[0-9]{6}_[0-9]{6}\\.log")).toList();
            if (logs.size()!=1) throw new IOException("Expected one SVIM-asm run log. Inspect caller.log");
            checkLog(logs.get(0));
        }
        long count = SvimAsmVcf.summarize(raw,output.resolve("records.tsv"),sample,o.get("release"));
        manifest.put("vcf_records",count);
        rt.sort("calls/variants.vcf","variants.vcf.gz","caller");
        Files.move(raw,output.resolve("raw.vcf"));
        Files.move(plot,output.resolve("sv-lengths.png"));
        for (String f : List.of("variants.vcf.gz","variants.vcf.gz.tbi"))
            Files.move(rt.work.resolve(f),output.resolve(f));
        return count > 0;
    }
}
