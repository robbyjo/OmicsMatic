/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Executes the pinned upstream sumstats-harmoniser release in a configured Python environment. */
final class GwasHarmoniserOriginal {
    private GwasHarmoniserOriginal() {}
    static final String COMMIT = "9151eef7e99cba7b30393ba98a2b0781979e3876";
    private static final String INSTALL = "Run tools/literature/gwas-sumstats-harmoniser/install_original.sh, then supply --source DIR and --python VENV/bin/python";
    private static final Set<String> OPTIONS = Set.of("stage", "sumstats", "source", "python", "reference", "out",
            "threshold", "palin-mode", "af-vcf-field", "infer-maf-threshold", "metadata", "nextflow", "chromosomes", "timeout-seconds");
    private static final String HELP = """
            gwas-sumstats-harmoniser original --stage aligned --sumstats GWAS_SSF.tsv --reference INDEXED.vcf.gz
              --source DIR --python VENV/bin/python --out NEW [--threshold 0.99]
              [--palin-mode consensus|forward|reverse|drop|infer] [--af-vcf-field AF_NFE] [--infer-maf-threshold 0.42]
            gwas-sumstats-harmoniser original --stage workflow --sumstats GWAS_SSF.tsv --metadata GWAS_SSF.tsv-meta.yaml
              --reference GRCh38_REF_DIR --source DIR --python VENV/bin/python --nextflow PATH --out NEW
              [--chromosomes 1,2,...,22,X,Y,MT] [--threshold 0.99] [--timeout-seconds 3600]
            Aligned mode uses all records for strand consensus and requires coordinates on the VCF assembly.
            Workflow mode runs the original Nextflow mapping, adaptive strand consensus, harmonisation and QC.
            See WARNINGS.md and analysis-status.json for unavailable prerequisites or failed runs.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help", "-h", "help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("GWAS-Sumstats-Harmoniser", "original", options, out, err,
                    (dir, manifest, warnings) -> execute(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gwas-sumstats-harmoniser original --help.");
            return 2;
        }
    }

    private static String executable(String value) {
        return value.contains("/") || value.contains("\\") ? Path.of(value).toAbsolutePath().normalize().toString() : value;
    }

    private static void execute(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        String stage = options.getOrDefault("stage", "workflow");
        if (!Set.of("aligned", "workflow").contains(stage)) throw new IOException("Choose --stage aligned or workflow");
        Path products = dir.toAbsolutePath();
        var driver = products.resolve("gwas-harmoniser-original.py");
        try (var resource = GwasHarmoniserOriginal.class.getResourceAsStream("/org/jlinalg/cli/gwas-harmoniser-original.py")) {
            if (resource == null) throw new IOException("Missing packaged original driver. Rebuild the executable");
            Files.copy(resource, driver);
        }
        var command = new ArrayList<>(List.of(executable(options.getOrDefault("python", "python3")), driver.toString(),
                "--stage", stage, "--out", products.toString()));
        for (String key : List.of("sumstats", "reference", "source")) {
            Path path = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
            if (!Files.exists(path)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " at " + path + ". " + INSTALL);
            Collections.addAll(command, "--" + key, path.toString());
        }
        if (stage.equals("workflow")) {
            var metadata = Path.of(FollowupSupport.required(options, "metadata")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(metadata)) throw new VariantScoreAnalysis.Unavailable("Supply the study metadata YAML via --metadata");
            Collections.addAll(command, "--metadata", metadata.toString(), "--nextflow", executable(options.getOrDefault("nextflow", "nextflow")));
        }
        var disallowed = stage.equals("workflow") ? Set.of("palin-mode","af-vcf-field","infer-maf-threshold")
                : Set.of("metadata","nextflow","chromosomes");
        for (String key : disallowed) if (options.containsKey(key)) throw new IOException("--" + key + " is unavailable for --stage " + stage);
        for (String key : List.of("chromosomes", "palin-mode", "threshold", "af-vcf-field", "infer-maf-threshold")) {
            if (options.containsKey(key)) Collections.addAll(command, "--" + key, FollowupSupport.required(options, key));
        }
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, 604800);
        Path log = products.resolve("original.log");
        var builder = new ProcessBuilder(command).directory(products.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONDONTWRITEBYTECODE", "1");
        Process process;
        try { process = builder.start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not launch Python. " + INSTALL); }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Timed out. Check input size and --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue() != 0) {
            String detail = Files.readString(log).strip();
            if (detail.length() > 2000) detail = detail.substring(detail.length() - 2000);
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail);
            throw new IOException(detail.isEmpty() ? "Original driver failed" : detail);
        }
        Path notices = products.resolve("upstream-warnings.txt");
        warnings.addAll(Files.readAllLines(notices));
        Files.delete(notices);
        Files.delete(driver);
        manifest.put("stage", stage);
        manifest.put("release", "v1.1.12");
        manifest.put("source_commit", COMMIT);
    }
}
