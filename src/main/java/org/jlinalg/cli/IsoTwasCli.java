/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class IsoTwasCli {
    private IsoTwasCli() {}
    private static final String HELP = """
            isotwas stagewise --input ASSOCIATIONS.tsv --out NEW_DIR [--mode P|Z] [--workflow components|p108-fdr]
            isotwas burden --model WEIGHTS.tsv --ld NAMED_LD.tsv --gwas GWAS.tsv --gene GENE --out NEW_DIR
                [--engine auto|native|original] [--r2-cutoff 0.01] [--alpha 2.5e-6] [--nperms 1000]
                [--seed 1] [--use-pos false] [--rscript Rscript] [--timeout-seconds 3600]
                [--model-a1 ALT --model-a2 REF --gwas-a1 A1 --gwas-a2 A2]
            Test each transcript using isoTWAS 1.0.0 burdenTest. Model fields: Feature, SNP, Weight, R2 and alleles.
            GWAS fields: SNP, alleles and Z (or Beta and SE). Position mode uses Chromosome and Position instead of SNP.
            Input is plain or gzip TSV. Preserve the original LD labels and allele orientation.
            Auto uses native Java for unique matched SNPs and the original R function when duplicate join keys occur.
            See docs/literature/isotwas/NATIVE.md for the original sign rule, permutation test and warnings.
            """;
    private static final String SOURCE_HASH = "0630163d668de2ee8446f222c109a30d01140b43dd182e4e49964013d9fd44d8";
    private static final String RESOURCE = "/org/jlinalg/omics/isotwas/";
    record Settings(String gene, double r2Cutoff, double alpha, int permutations, int seed, boolean usePos) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("stagewise")) {
            return IsoTwasStagewise.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        }
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("burden")) throw new IllegalArgumentException("Expected isotwas burden or isotwas stagewise");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("model","ld","gwas","gene","out",
                    "engine","r2-cutoff","alpha","nperms","seed","use-pos","rscript","timeout-seconds",
                    "model-a1","model-a2","gwas-a1","gwas-a2"));
            String gene = FollowupSupport.required(opts, "gene");
            if (gene.chars().anyMatch(Character::isISOControl)) throw new IllegalArgumentException("Gene contains a control character");
            String engine = opts.getOrDefault("engine", "auto");
            if (!Set.of("native","original","auto").contains(engine)) throw new IllegalArgumentException("Unknown engine " + engine);
            var opt = new Settings(gene, FollowupSupport.number(opts, "r2-cutoff", 0.01), FollowupSupport.number(opts, "alpha", 2.5e-6),
                    FollowupSupport.integer(opts,"nperms",1000,1,Integer.MAX_VALUE), FollowupSupport.integer(opts,"seed",1,Integer.MIN_VALUE+1,Integer.MAX_VALUE),
                    FollowupSupport.bool(opts,"use-pos",false));
            if (opt.alpha < 0 || opt.alpha > 1) throw new IllegalArgumentException("--alpha must be in [0,1]");
            var inputs = List.of("model","gwas","ld").stream().map(k -> Path.of(FollowupSupport.required(opts,k)).toAbsolutePath()).toList();
            var alleles = List.of(opts.getOrDefault("model-a1","ALT"), opts.getOrDefault("model-a2","REF"),
                                  opts.getOrDefault("gwas-a1","A1"), opts.getOrDefault("gwas-a2","A2"));
            if (alleles.get(0).equals(alleles.get(1)) || alleles.get(2).equals(alleles.get(3))) {
                throw new IllegalArgumentException("The first and second allele column names must be distinct.");
            }
            int timeout = FollowupSupport.integer(opts,"timeout-seconds",3600,1,86400);
            String rscript = FollowupSupport.executable(opts.getOrDefault("rscript", "Rscript"));
            int[] code = {2};
            FollowupSupport.externalTransaction(opts, "isotwas-burden", (dest, manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dest, ".isotwas-");
                try {
                    code[0] = calculate(inputs, alleles, opt, engine, rscript, timeout, work, dest, manifest, warnings);
                    if (code[0] == 0) {
                        summarizeStatuses(work.resolve("status.tsv"), warnings);
                        Files.move(work.resolve("results.tsv"), dest.resolve("results.tsv"));
                        Files.move(work.resolve("status.tsv"), dest.resolve("status.tsv"));
                    }
                } finally { PredictDbTraining.remove(work); }
                manifest.put("analysis_status", code[0] == 0 ? "completed" : code[0] == 3 ? "skipped" : "failed");
                if (!warnings.isEmpty()) {
                    String heading = switch (code[0]) {
                        case 3 -> "ANALYSIS SKIPPED";
                        case 2 -> "ANALYSIS FAILED";
                        default -> "ANALYSIS WARNINGS";
                    };
                    String note = heading + "\n" + String.join("\n", warnings) + "\n";
                    Files.writeString(dest.resolve("WARNINGS.md"), note, StandardCharsets.UTF_8);
                    err.print(note);
                }
            });
            if (code[0] == 0) out.println("isoTWAS results and per-transcript status: " + Path.of(opts.get("out")));
            return code[0];
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt();
            err.println("FAIL2 isoTWAS interrupted. Rerun in a new output directory.");
        } catch (Exception e) {
            err.println("FAIL2 isoTWAS failed. Check input schemas, settings and a new output path. " + e.getMessage());
        }
        return 2;
    }

    private static void summarizeStatuses(Path table, List<String> warnings) throws IOException {
        int below = 0, absent = 0, tested = 0;
        try (var input = Files.newBufferedReader(table)) {
            input.readLine();
            for (String line; (line = input.readLine()) != null;) {
                String state = line.substring(line.lastIndexOf('\t') + 1);
                switch (state) {
                    case "below_R2_cutoff" -> below++;
                    case "no_matching_SNPs" -> absent++;
                    case "tested" -> tested++;
                    default -> throw new IOException("Unknown transcript status " + state);
                }
            }
        }
        if (tested == 0) warnings.add("No transcript produced a burden statistic. See status.tsv.");
        if (below > 0) warnings.add(below + " transcript(s) fell at or below the R2 cutoff. Check model R2 and --r2-cutoff.");
        if (absent > 0) warnings.add(absent + " transcript(s) had no matching SNPs. Verify identifiers, genome build and --use-pos.");
    }

    private static int calculate(List<Path> inputs, List<String> alleles, Settings opt, String engine, String rscript,
                                 int timeout, Path work, Path dest, Map<String,Object> manifest, List<String> warnings)
            throws InterruptedException {
        try {
            for (Path path : inputs) {
                if (!Files.isRegularFile(path) || !Files.isReadable(path)) {
                    warnings.add("SKIP3 Supply a readable input file: " + path); return 3;
                }
            }
            manifest.put("input_files_sha256", Map.of("model",FollowupSupport.hash(inputs.get(0)),
                    "gwas",FollowupSupport.hash(inputs.get(1)), "ld",FollowupSupport.hash(inputs.get(2))));
            manifest.put("effective_settings", Map.of("gene", opt.gene(), "r2_cutoff", opt.r2Cutoff(),
                    "permutation_alpha", opt.alpha(), "permutations", opt.permutations(), "seed", opt.seed(),
                    "use_position", opt.usePos(), "model_allele_columns", alleles.subList(0, 2),
                    "gwas_allele_columns", alleles.subList(2, 4), "engine_requested", engine));
            manifest.put("source_version","1.0.0");
            manifest.put("source_sha256",SOURCE_HASH);
            if (!engine.equals("original")) {
                var data = IsoTwasInputs.load(inputs.get(0),inputs.get(1),opt.usePos,alleles.get(0),alleles.get(1),alleles.get(2),alleles.get(3));
                if (!data.repeatedKeys()) {
                    manifest.put("engine_used","native");
                    warnings.addAll(IsoTwasBurden.run(data, IsoTwasInputs.readLd(inputs.get(2)), opt, work));
                    return 0;
                }
                if (engine.equals("native")) throw new IOException("Repeated matched SNP keys. Use --engine auto or original to retain base R Cartesian merge ordering.");
                warnings.add("Repeated matched SNP keys selected the original R function to preserve base R merge and permutation ordering.");
            }
            manifest.put("engine_used","original");
            return original(inputs,alleles,opt,rscript,timeout,work,dest,warnings);
        } catch (AccessDeniedException denied) {
            warnings.add("SKIP3 Provide readable inputs and a writable output location. " + denied.getMessage()); return 3;
        } catch (IOException | IllegalArgumentException e) {
            warnings.add("FAIL2 Verify the model, GWAS alleles, named LD and input values. " + e.getMessage()); return 2;
        }
    }

    private static int original(List<Path> inputs, List<String> alleles, Settings opt, String rscript,
                                int timeout, Path work, Path dest, List<String> warnings) throws IOException, InterruptedException {
        for (String name : List.of("burdenTest.R", "run_burden.R")) {
            try (var in = IsoTwasCli.class.getResourceAsStream(RESOURCE + name)) {
                if (in == null) throw new IOException("Packaged source missing: " + name);
                Files.copy(in, work.resolve(name));
            }
        }
        if (!FollowupSupport.hash(work.resolve("burdenTest.R")).equals(SOURCE_HASH)) throw new IOException("Original function hash differs. Rebuild the JAR.");
        var cmd = new ArrayList<>(List.of(rscript,"--vanilla",work.resolve("run_burden.R").toString()));
        for (Path p : inputs) cmd.add(p.toString());
        cmd.addAll(List.of(opt.gene,Double.toString(opt.r2Cutoff),Double.toString(opt.alpha),Integer.toString(opt.permutations),
                Integer.toString(opt.seed),Boolean.toString(opt.usePos)));
        cmd.addAll(alleles);
        Path log = dest.resolve("original.log");
        Process process;
        try { process = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch (IOException missing) { warnings.add("SKIP3 Install R and boot or correct --rscript. " + missing.getMessage()); return 3; }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Original R timed out. Check original.log and increase --timeout-seconds if needed.");
            int status = process.exitValue();
            if (status != 0) {
                try (var in = Files.newInputStream(log)) {
                    String detail = new String(in.readNBytes(4096),StandardCharsets.UTF_8).strip();
                    warnings.add((status == 3 ? "SKIP3 Install R and boot. " : "FAIL2 Check original.log and the supplied data. ") + detail);
                }
                return status == 3 ? 3 : 2;
            }
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly(); process.waitFor();
            }
        }
        if (!Files.isRegularFile(work.resolve("results.tsv")) || !Files.isRegularFile(work.resolve("status.tsv"))) throw new IOException("Original R output is incomplete.");
        if (Files.size(log) > 0) {
            try (var in = Files.newInputStream(log)) {
                String detail = new String(in.readNBytes(4096), StandardCharsets.UTF_8).strip();
                warnings.add("Original R diagnostics (full text in original.log):\n" + detail);
            }
        }
        Files.move(work.resolve("original-version.txt"), dest.resolve("original-version.txt"));
        return 0;
    }
}
