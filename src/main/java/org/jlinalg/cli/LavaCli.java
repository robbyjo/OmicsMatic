/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

import static org.jlinalg.cli.FollowupSupport.*;

final class LavaCli {
    private static final String COMMIT = "6f993a3ca3a3708e6237bd2835449282ee65b901";
    private static final String SETUP = "Select an Rscript with the original LAVA 0.1.0 installed using --rscript "
            + "and, if needed, --lava-library. See docs/lava.md.";
    private static final Set<String> OPTIONS = Set.of("input-info", "ref-prefix", "loci", "sample-overlap", "phenotypes",
            "mode", "univ-threshold", "seed", "adaptive", "rscript", "lava-library", "input-dir", "timeout-seconds", "out");
    private static final String HELP = """
            lava --input-info INFO --ref-prefix PLINK_PREFIX --loci LOCI --sample-overlap FILE|none --out NEW_DIR
                 [--phenotypes TRAIT1,TRAIT2] [--mode screened|all|univariate]
                 [--univ-threshold 0.05] [--adaptive default|none] [--seed 42]
                 [--rscript PATH] [--lava-library DIR] [--input-dir DIR] [--timeout-seconds N]
            Runs original LAVA 0.1.0 on the BED/BIM/FAM reference, summary statistics and locus definitions.
            Screened mode uses the original rounded univariate P < threshold gate for both traits.
            All mode requests every retained pair. Univariate mode requests local heritability only.
            Supply bivariate LDSC intercepts when the studies overlap. Use none for known independent samples.
            lava partition --help and lava r051 --help describe native LD partitioning and chromosome X ratios.
            lava hotspots --help lists the downstream hotspot filter and ranking options.
            See docs/lava.md for input formats, locus status codes and historical study coverage.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("partition"))
            return LavaPartitionCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length > 0 && args[0].equals("r051"))
            return LavaPartitionCli.study(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length > 0 && args[0].equals("hotspots"))
            return LavaHotspotsCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(args, OPTIONS);
            for (String key : List.of("input-info", "ref-prefix", "loci", "sample-overlap")) required(opts, key);
            int[] exit = {0};
            externalTransaction(opts, "lava", (dest, manifest) -> {
                Path work = Files.createDirectory(dest.resolve("work"));
                Path products = Files.createDirectory(work.resolve("products"));
                var warnings = new ArrayList<String>();
                try {
                    Path r = runtime(opts);
                    if (r == null || !Files.isExecutable(r) || !Files.isRegularFile(r)) {
                        warnings.add("SKIPPED. No Rscript runtime was available. " + SETUP);
                        exit[0] = 3;
                    } else {
                        exit[0] = analyze(opts, work, products, r, manifest, warnings);
                    }
                } catch (IOException | IllegalArgumentException failure) {
                    exit[0] = 2;
                    warnings.add("ERROR. " + failure.getMessage() + " Review the input paths and locus settings before rerunning.");
                } finally {
                    if (Files.isRegularFile(work.resolve("lava.log"))) Files.move(work.resolve("lava.log"), dest.resolve("lava.log"));
                    if (Boolean.TRUE.equals(manifest.get("complete_output_tables"))) Files.move(products, dest.resolve("results"));
                    else if (Files.isRegularFile(products.resolve("runtime.tsv")) || Files.isRegularFile(products.resolve("loci.tsv")))
                        Files.move(products, dest.resolve("diagnostics"));
                    PredictDbTraining.remove(work);
                }
                manifest.put("analysis_status", exit[0] == 0 ? "completed" : exit[0] == 3 ? "skipped" : "failed-or-partial");
                if (!warnings.isEmpty()) {
                    String report = "# LAVA warnings and required action\n\n" + String.join("\n\n", warnings) + "\n";
                    Files.writeString(dest.resolve("WARNINGS.md"), report);
                    err.print(report);
                }
            });
            if (exit[0] == 0) out.println("LAVA results written to " + Path.of(opts.get("out"), "results"));
            return exit[0];
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt();
            err.println("ERROR. LAVA was interrupted. Rerun in a fresh directory.");
        } catch (Exception failure) {
            err.println("ERROR. " + failure.getMessage());
        }
        return 2;
    }

    private static Path runtime(Map<String, String> opts) {
        String name = opts.getOrDefault("rscript", System.getenv("LAVA_RSCRIPT"));
        if (name != null && (Path.of(name).isAbsolute() || Path.of(name).getNameCount() != 1 || Files.isRegularFile(Path.of(name))))
            return Path.of(name).toAbsolutePath().normalize();
        if (name == null) {
            Path installed = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "lava", "0.1.0", "bin", "Rscript");
            if (Files.isExecutable(installed)) return installed;
            name = System.getProperty("os.name").startsWith("Windows") ? "Rscript.exe" : "Rscript";
        }
        for (String dir : System.getenv().getOrDefault("PATH", "").split(java.io.File.pathSeparator)) {
            if (dir.isBlank()) continue;
            Path candidate = Path.of(dir, name);
            if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate.toAbsolutePath();
        }
        return null;
    }

    private static Path input(String path) throws IOException {
        Path file = Path.of(path).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new IOException("Missing input file " + file);
        return file;
    }

    private static int analyze(Map<String, String> opts, Path work, Path products, Path r,
                               Map<String, Object> manifest, List<String> warnings) throws Exception {
        String mode = opts.getOrDefault("mode", "screened"), adaptive = opts.getOrDefault("adaptive", "default");
        if (!Set.of("screened", "all", "univariate").contains(mode)) throw new IOException("Choose --mode screened, all or univariate.");
        if (!Set.of("default", "none").contains(adaptive)) throw new IOException("Choose --adaptive default or none.");
        if (opts.containsKey("univ-threshold") && !mode.equals("screened")) throw new IOException("--univ-threshold applies to screened mode.");
        double gate = number(opts, "univ-threshold", 0.05);
        if (gate < 0 || gate > 1) throw new IOException("Univariate screening threshold must be between 0 and 1.");
        int seed = integer(opts, "seed", 42, 0, Integer.MAX_VALUE);
        int timeout = integer(opts, "timeout-seconds", Integer.MAX_VALUE, 1, Integer.MAX_VALUE);
        String phenos = opts.getOrDefault("phenotypes", "");
        if (opts.containsKey("phenotypes")) {
            var list = Arrays.asList(phenos.split(",", -1));
            if (list.stream().anyMatch(String::isBlank) || new HashSet<>(list).size() != list.size())
                throw new IOException("Supply distinct comma-separated phenotype names with no empty entries.");
        }
        Path info = input(opts.get("input-info")), loci = input(opts.get("loci"));
        Path ref = Path.of(opts.get("ref-prefix")).toAbsolutePath().normalize();
        String overlap = opts.get("sample-overlap").equals("none") ? "" : input(opts.get("sample-overlap")).toString();
        String lib = opts.containsKey("lava-library") ? Path.of(opts.get("lava-library")).toAbsolutePath().normalize().toString() : "";
        String base = opts.containsKey("input-dir") ? Path.of(opts.get("input-dir")).toAbsolutePath().normalize().toString() : "";
        if (!lib.isEmpty() && !Files.isDirectory(Path.of(lib))) {
            warnings.add("SKIPPED. The selected LAVA library directory does not exist. " + SETUP);
            return 3;
        }
        if (!base.isEmpty() && !Files.isDirectory(Path.of(base))) throw new IOException("Missing summary-statistics input directory " + base);
        Map<String, String> inputs = new LinkedHashMap<>();
        inputs.put("input-info", hash(info));
        inputs.put("loci", hash(loci));
        if (!overlap.isEmpty()) inputs.put("sample-overlap", hash(Path.of(overlap)));
        for (String suffix : List.of(".bed", ".bim", ".fam")) inputs.put("ref" + suffix, hash(input(ref + suffix)));
        manifest.put("input_sha256", inputs);
        manifest.put("target_lava_version", "0.1.0");
        manifest.put("target_source_revision", COMMIT);
        manifest.put("seed", seed);
        manifest.put("mode", mode);
        manifest.put("adaptive", adaptive);
        if (mode.equals("screened")) manifest.put("univariate_threshold", gate);
        Path script = work.resolve("lava_local.R");
        try (var source = LavaCli.class.getResourceAsStream("lava_local.R")) {
            if (source == null) throw new IOException("Packaged LAVA driver is missing.");
            Files.copy(source, script);
        }
        List<String> command = List.of(r.toString(), "--vanilla", script.toString(), info.toString(), overlap,
                ref.toString(), loci.toString(), phenos, mode, Double.toString(gate), Integer.toString(seed),
                adaptive, lib, base, products.toString(), Path.of("").toAbsolutePath().normalize().toString());
        Path log = work.resolve("lava.log");
        ProcessBuilder builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for (String key : List.of("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"))
            builder.environment().put(key, "1");
        manifest.put("blas_openmp_threads", 1);
        Process process = builder.start();
        int code;
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("LAVA exceeded --timeout-seconds. See lava.log.");
            code = process.exitValue();
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
        if (Files.isRegularFile(products.resolve("runtime-unavailable.txt"))) {
            warnings.add("SKIPPED. " + Files.readString(products.resolve("runtime-unavailable.txt")).trim() + " " + SETUP);
            return 3;
        }
        if (!Files.isRegularFile(products.resolve("loci.tsv"))) {
            throw new IOException("LAVA ended without a completed locus-status table (exit " + code + "). " + tail(log));
        }
        if (Files.isRegularFile(products.resolve("source-warnings.txt")))
            warnings.add(Files.readString(products.resolve("source-warnings.txt")).strip());
        for (String file : List.of("univariate.tsv", "bivariate.tsv", "runtime.tsv", "summary-inputs.tsv"))
            if (!Files.isRegularFile(products.resolve(file))) throw new IOException("Incomplete LAVA output: " + file);
        try (var reader = Files.newBufferedReader(products.resolve("summary-inputs.tsv"))) {
            if (!"phenotype\tpath".equals(reader.readLine())) throw new IOException("Unexpected summary-input provenance schema.");
            for (String line; (line = reader.readLine()) != null;) {
                String[] parts = line.split("\t", -1);
                if (parts.length != 2) throw new IOException("Unreadable summary-input provenance row.");
                inputs.put("summary:" + parts[0], hash(input(parts[1])));
            }
        }
        manifest.putAll(checkTables(products));
        manifest.put("complete_output_tables", true);
        if (code != 0) warnings.add("At least one locus failed. Review results/loci.tsv and lava.log before using the completed locus rows.");
        return code == 0 ? 0 : 2;
    }

    static Map<String, Object> checkTables(Path products) throws IOException {
        long loci = 0, expectedUniv = 0, expectedBivar = 0, failed = 0;
        try (var reader = Files.newBufferedReader(products.resolve("loci.tsv"))) {
            String header = reader.readLine();
            if (!"locus\tchr\tstart\tstop\tn.snps\tn.pcs\tstatus\tunivariate_rows\tbivariate_rows\tdetail".equals(header))
                throw new IOException("Invalid LAVA locus-status table header.");
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t", -1);
                if (row.length != 10) throw new IOException("Invalid LAVA locus-status row width.");
                int u = Integer.parseInt(row[7]), b = Integer.parseInt(row[8]);
                if (u < 0 || b < 0) throw new IOException("Negative LAVA output row count.");
                if (!Set.of("completed", "no-bivariate-pairs", "no-testable-locus", "analysis-error").contains(row[6]))
                    throw new IOException("Unknown LAVA locus outcome " + row[6]);
                expectedUniv += u; expectedBivar += b; loci++;
                if (row[6].equals("analysis-error")) failed++;
            }
        }
        if (loci == 0) throw new IOException("The LAVA status table contains no attempted loci.");
        verifyStatTable(products.resolve("univariate.tsv"), List.of("phen", "h2.obs", "p"), expectedUniv);
        verifyStatTable(products.resolve("bivariate.tsv"), List.of("phen1", "phen2", "rho", "p"), expectedBivar);
        return Map.of("loci_attempted", loci, "loci_with_errors", failed,
                "univariate_rows", expectedUniv, "bivariate_rows", expectedBivar);
    }

    private static void verifyStatTable(Path path, List<String> fields, long expected) throws IOException {
        try (var reader = Files.newBufferedReader(path)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Missing LAVA table header in " + path.getFileName());
            var names = Arrays.asList(header.split("\t", -1));
            if (!names.containsAll(fields) || !names.contains("locus")) throw new IOException("Incomplete LAVA table header in " + path.getFileName());
            long count = 0;
            for (String line; (line = reader.readLine()) != null;) {
                if (line.split("\t", -1).length != names.size()) throw new IOException("Invalid LAVA result row width in " + path.getFileName());
                count++;
            }
            if (count != expected) throw new IOException("LAVA table row count differs from locus-status totals: " + path.getFileName());
        }
    }

    private static String tail(Path log) throws IOException {
        try (var f = new RandomAccessFile(log.toFile(), "r")) {
            long n = f.length(), start = Math.max(0, n - 4096L);
            f.seek(start);
            byte[] data = new byte[(int) (n - start)];
            f.readFully(data);
            return new String(data, StandardCharsets.UTF_8).strip();
        }
    }

    private LavaCli() {}
}
