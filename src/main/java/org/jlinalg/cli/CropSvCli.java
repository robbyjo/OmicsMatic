/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Run or filter the P248 long-read callers with their study-specific thresholds. */
public final class CropSvCli {
    private CropSvCli() {}

    private static final String HELP = """
            crop-sv call --caller cutesv|svim --bam FILE --reference FASTA --runtime DIR --out NEW
              [--bam-index BAI_OR_CSI] [--fai FAI] [--sample NAME] [--threads N] [--timeout SEC]
              Use one coordinate-sorted minimap2 BAM and the matching uncompressed reference.
              SVIM requires --sample. Only cuteSV accepts --threads (default 1).
              Timeout default is 86400 seconds. Use docs/literature/crop-sv/prepare.py for Linux.
            crop-sv filter --caller cutesv|svim --vcf RAW.vcf --out NEW [--sample NAME]
              Native P248 filter on the uncompressed, single-sample output of cuteSV 2.1.1
              or SVIM 2.0.0. Supply the SVIM sample. The default cuteSV sample is NULL.
              SKIP3 restore missing inputs or software. FAIL2 check caller, files and logs.
              NO_RESULT means zero retained records. Inspect decisions.tsv, WARNINGS.md and
              analysis-status.json. See docs/literature/crop-sv.md before merging.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && Set.of("call","filter").contains(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            boolean call = "call".equals(args[0]);
            if (!call && !"filter".equals(args[0])) throw new IllegalArgumentException("Choose crop-sv call or filter");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), call
                    ? Set.of("caller","runtime","bam","reference","fai","bam-index","threads","sample","out","timeout")
                    : Set.of("caller","vcf","sample","out"));
            String tool = options.getOrDefault("caller","");
            FollowupSupport.externalTransaction(options, "crop-sv " + args[0], (root, manifest) -> {
                String status;
                manifest.put("caller", tool);
                manifest.put("external_execution", call);
                Path dir = Files.createDirectory(root.resolve("run"));
                try {
                    long count = analyze(call, options, root, dir, manifest, warnings);
                    status = count == 0 ? "NO_RESULT" : "completed";
                    if (count == 0)
                        warnings.add("NO_RESULT. No retained variants. Check summary.tsv and decisions.tsv before interpretation.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Restore input files. " + (call ?
                            "Prepare the matching caller with docs/literature/crop-sv/prepare.py where permitted. " : "") :
                            "FAIL2. Check the caller, input layout, options and any step logs. ") + message(ex) +
                            ". See crop-sv --help and retry in a new directory.");
                }
                if (code[0] == 0)
                    for (String name : List.of("raw.vcf","filtered.vcf","decisions.tsv","summary.tsv"))
                        if (Files.exists(dir.resolve(name))) Files.move(dir.resolve(name), root.resolve(name));
                FollowupSupport.removeTree(dir);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# crop-sv — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. " + message(ex) + ". See crop-sv --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static void verify(AnalysisFileSupport.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("File changed during analysis");
    }



    record Caller(String key, String program, String version, String sha) {
        boolean cute() { return key.equals("cutesv"); }
    }
    static Caller caller(String key) throws IOException {
        return switch (key) {
            case "cutesv" -> new Caller(key,"cuteSV","2.1.1",
                    "af4c50a3d0091275a09e50a025047fdf1afc7f8df5c98cf9ab27ea0ea559bc70");
            case "svim" -> new Caller(key,"svim","2.0.0",
                    "6a6e5d963055651bb6d89e574e06c405f5a2b2cc88c31a1ea8992a412d5edbe8");
            default -> throw new IOException("Choose --caller cutesv or svim");
        };
    }

    private static AnalysisFileSupport.Pin track(Path p, List<AnalysisFileSupport.Pin> pins) throws IOException {
        var pin = AnalysisFileSupport.Pin.read(p.toAbsolutePath().normalize());
        pins.add(pin);
        return pin;
    }

    // Both pinned Python packages ship an empty __init__.py. Still pin its identity and hash.
    static AnalysisFileSupport.Pin packageMarker(Path file) throws IOException {
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Restore the required local file " + file);
        var attrs = Files.readAttributes(file,java.nio.file.attribute.BasicFileAttributes.class);
        var pin = new AnalysisFileSupport.Pin(file,attrs,FollowupSupport.hash(file));
        pin.check();
        return pin;
    }

    static Path runtime(Path home, Caller c, List<AnalysisFileSupport.Pin> pins,
                        Map<String,Object> manifest) throws IOException {
        var marker = track(home.resolve(c.key()+".tsv"),pins);
        List<String> lines = Files.readAllLines(marker.path());
        if (lines.size() < 5 || !String.join("\t",c.key(),c.version(),c.sha()).equals(lines.get(0)))
            throw new IOException("Expected runtime for " + c.program() + " " + c.version() + ". Check prepare.py");
        String launcher = "bin/" + c.program();
        var required = Set.of(launcher,"bin/python","dependencies.txt");
        String modules = "lib/python3.12/site-packages/" + c.program() + "/";
        var seen = new HashSet<String>();
        for (String line : lines.subList(1,lines.size())) {
            String[] pair = line.split("\t",-1);
            if (pair.length != 2 || !seen.add(pair[1]) || !required.contains(pair[1])
                    && !(pair[1].startsWith(modules) && pair[1].substring(modules.length()).matches("[A-Za-z0-9_]+\\.py")))
                throw new IOException("Unexpected file in the " + c.program() + " runtime receipt");
            var file = home.resolve(pair[1]).toAbsolutePath().normalize();
            var pin = pair[1].equals(modules+"__init__.py") ? packageMarker(file) : AnalysisFileSupport.Pin.read(file);
            pins.add(pin);
            if (!pin.sha256().equals(pair[0])) throw new IOException("Changed caller runtime file " + pair[1]);
        }
        if (!seen.containsAll(required) || !seen.contains(modules+"__init__.py"))
            throw new IOException("Incomplete caller runtime receipt");
        Path exe = home.resolve(launcher);
        if (!Files.isExecutable(exe) || !Files.isExecutable(home.resolve("bin/python")))
            throw new VariantScoreAnalysis.Unavailable("Check execute permissions for " + c.program());
        manifest.put("distribution_sha256",c.sha());
        manifest.put("runtime_receipt_sha256",marker.sha256());
        return exe;
    }

    static List<String> command(Caller c, Path exe, String sample, Map<String,String> options) throws IOException {
        if (!c.cute()) {
            if (options.containsKey("threads")) throw new IOException("SVIM alignment has no --threads option");
            return List.of(exe.toString(),"alignment","--sample",sample,"scratch","reads.bam","reference.fa");
        }
        int threads = FollowupSupport.integer(options,"threads",1,1,128);
        var cmd = new ArrayList<>(List.of(exe.toString(),"reads.bam","reference.fa","raw.vcf","scratch",
                "--max_cluster_bias_INS","1000","--diff_ratio_merging_INS","0.9",
                "--max_cluster_bias_DEL","1000","--diff_ratio_merging_DEL","0.5","--threads",Integer.toString(threads)));
        if (options.containsKey("sample")) cmd.addAll(List.of("--sample",sample));
        return cmd;
    }

    private static Path call(Map<String,String> o, Caller c, String sample, Path root, Path dir,
                             Map<String,Object> manifest, List<AnalysisFileSupport.Pin> pins) throws IOException, InterruptedException {
        int timeout = FollowupSupport.integer(o,"timeout",86400,1,Integer.MAX_VALUE);
        if (!c.cute() && o.containsKey("threads")) throw new IOException("SVIM alignment has no --threads option");
        if (!o.containsKey("runtime") || o.get("runtime").isBlank())
            throw new VariantScoreAnalysis.Unavailable("Supply --runtime for " + c.program()+" "+c.version());
        Path home = Path.of(o.get("runtime")).toAbsolutePath().normalize();
        Path exe = runtime(home,c,pins,manifest);
        Path version = root.resolve("version.log");
        execute(List.of(exe.toString(),"--version"),dir,version,Math.min(60,timeout),true);
        if (!Files.readString(version).strip().equals(c.program()+" "+c.version()))
            throw new IOException("Inconsistent caller version. Check version.log");
        Path bam = Path.of(FollowupSupport.required(o,"bam")).toAbsolutePath().normalize();
        Path ref = Path.of(FollowupSupport.required(o,"reference")).toAbsolutePath().normalize();
        String suffix = !Files.exists(Path.of(bam+".bai")) && Files.exists(Path.of(bam+".csi")) ? ".csi" : ".bai";
        Path index = Path.of(o.getOrDefault("bam-index",bam+suffix)).toAbsolutePath().normalize();
        Path fai = Path.of(o.getOrDefault("fai",ref+".fai")).toAbsolutePath().normalize();
        var files = new LinkedHashMap<String,Path>();
        files.put("reads.bam",bam);
        files.put(index.toString().endsWith(".csi") ? "reads.bam.csi" : "reads.bam.bai",index);
        files.put("reference.fa",ref);
        files.put("reference.fa.fai",fai);
        var hashes = new LinkedHashMap<String,String>();
        manifest.put("source_sha256",hashes);
        for (var entry : files.entrySet()) {
            var pin = track(entry.getValue(),pins);
            hashes.put(entry.getKey(),pin.sha256());
            Files.createSymbolicLink(dir.resolve(entry.getKey()),pin.path());
        }
        CropSvInput.validate(bam,index,ref,fai);
        List<String> cmd = command(c,exe,sample,o);
        manifest.put("caller_argv",cmd);
        if (c.cute()) Files.createDirectory(dir.resolve("scratch"));
        execute(cmd,dir,root.resolve("caller.log"),timeout,false);
        Path raw = dir.resolve("raw.vcf");
        if (!c.cute()) Files.move(dir.resolve("scratch/variants.vcf"),raw);
        if (!Files.isRegularFile(raw,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("No caller VCF. Check caller.log");
        return raw;
    }


    private static long analyze(boolean invoke, Map<String,String> o, Path root, Path dir,
                                Map<String,Object> manifest, List<String> warnings)
            throws IOException, InterruptedException {
        Caller c = caller(o.getOrDefault("caller",""));
        String sample = o.getOrDefault("sample",c.cute() ? "NULL" : "");
        if (!sample.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*"))
            throw new IOException("Supply --sample NAME using letters, digits, underscores, dots or hyphens");
        var pins = new ArrayList<AnalysisFileSupport.Pin>();
        manifest.put("version",c.version());
        manifest.put("sample",sample);
        Path raw;
        if (invoke) {
            raw = call(o,c,sample,root,dir,manifest,pins);
            warnings.add("Confirm a single accession and the matching reference. The article names CLv4.0. "
                    + "The guide shows NearC.V1.fa. A sample label does not establish BAM identity.");
        } else {
            var file = AnalysisFileSupport.input(o,"vcf");
            pins.add(file);
            raw = file.path();
        }
        manifest.put("raw_vcf_sha256",FollowupSupport.hash(raw));
        Path filtered = dir.resolve("filtered.vcf");
        var r = CropSvFilter.apply(raw,filtered,dir.resolve("decisions.tsv"),c.key(),sample);
        if (c.cute())
            warnings.add("P248 cuteSV uses INFO/RE, not genotype depth. The guide leaves genotyping off. "
                    + "Do not interpret missing genotypes as reference calls. The caller default minimum "
                    + "support is 10 before the study's RE >= 4 filter.");
        else
            warnings.add("P248 SVIM uses QUAL and FORMAT/DP. The INV length rule uses the absolute "
                    + "difference between END and POS. Check decisions.tsv before merging.");
        if (r.missing() > 0)
            warnings.add("WARNING. Excluded " + r.missing() + " non-breakend records lacking required evidence. "
                    + "Check decisions.tsv and the original VCF.");
        // Admission to the merger is a separate check. Never mutate source fields to force a match.
        String merge = "NO_RESULT";
        if (r.retained() != 0) {
            try {
                var s = SurvivorInput.validate(filtered,true);
                if (s.records() != r.retained() || s.outsideLimit() != 0)
                    throw new IOException("Check length evidence, coordinates and the 20 kb cutoff");
                merge = "input_check_passed";
            } catch (IOException ex) {
                merge = "incompatible";
                warnings.add("WARNING. Skip SURVIVOR for this file. " + message(ex) +
                        ". Inspect the filtered VCF. No alleles or type names were rewritten.");
            }
        }
        Files.writeString(dir.resolve("summary.tsv"),
                "caller\tversion\tsample\trecords\tretained\texcluded\tmissing_evidence\tsurvivor_p248\n"
                + c.key()+"\t"+c.version()+"\t"+sample+"\t"+r.records()+"\t"+r.retained()+"\t"
                + (r.records()-r.retained())+"\t"+r.missing()+"\t"+merge+"\n");
        for (var pin : pins) verify(pin);
        return r.retained();
    }

    private static void execute(List<String> cmd, Path dir, Path log,
                                int seconds, boolean prerequisite) throws IOException, InterruptedException {
        var builder = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("LC_ALL","C");
        var env = builder.environment();
        env.remove("PYTHONHOME");
        env.remove("PYTHONPATH");
        env.put("PYTHONNOUSERSITE","1");
        env.put("PYTHONDONTWRITEBYTECODE","1");
        env.put("OPENBLAS_NUM_THREADS","1");
        env.put("OMP_NUM_THREADS","1");
        env.put("MPLCONFIGDIR",dir.toString());
        env.put("TMPDIR",dir.toString());
        Process p;
        try {
            p = builder.start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot execute " + cmd.get(0) + ". Check installation and permissions");
        }
        try {
            p.getOutputStream().close();
            if (!p.waitFor(seconds, TimeUnit.SECONDS))
                throw new IOException("Timeout. Check " + log.getFileName() + " and --timeout");
            if (p.exitValue() != 0) {
                String msg = "Exit " + p.exitValue() + ". Inspect " + log.getFileName();
                if (prerequisite) throw new VariantScoreAnalysis.Unavailable("Cannot run prerequisite. " + msg);
                throw new IOException(msg);
            }
        } finally {
            if (p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
            }
        }
    }
}
