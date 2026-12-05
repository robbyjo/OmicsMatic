/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class SouporcellCli {
    private SouporcellCli() {}

    private static final String COMMIT = "12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e";
    private static final String CLUSTER_SHA = "a592cd5736e58695332505713789c5f488cd2489db60f034e4909dc056040c99";
    private static final String DOUBLET_SHA = "30a471ebd2aaf0d821aae4bb8c5712b76ade5f57888b6bdc5ef8604bb4cc0f58";
    private static final Set<String> STATUSES = Set.of("singlet", "doublet", "unassigned");
    private static final String INSTALL = "Install the pinned Linux x86-64 Souporcell 2.5 binaries as documented in docs/literature/souporcell/WORKFLOW.md and select their bin directory with --bin-dir.";
    private static final String HELP = """
            souporcell count --bam ALIGNED.bam --vcf SITES.vcf --fasta REF.fa --barcodes BARCODES.tsv --out NEW
            Count reference and alternate alleles at supplied sites using the original VarTrix runtime.
            souporcell assign --ref REF.mtx[.gz] --alt ALT.mtx[.gz] --barcodes BARCODES.tsv[.gz]
              --donors K --out NEW [--bin-dir DIR] [--threads 1] [--restarts 100]
              [--min-ref 10] [--min-alt 10] [--seed 4] [--timeout-seconds 86400]
            Run the original donor clustering and doublet classifier on paired locus-by-cell counts.
            Use the same coordinate order in both matrices, including explicit zeros.
            souporcell match --experiment1 DIR --experiment2 DIR --shared N --out NEW
            Rank candidate donor pairs across two completed runs using the Java implementation.
            Missing inputs or runtime return 3. Invalid files or upstream failures return 2.
            See WARNINGS.md in the output directory for recovery.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("count")) {
            return SouporcellCountCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        }
        if (args.length > 0 && args[0].equals("match")) {
            return SouporcellMatchCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        }
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("assign")) throw new IOException("Choose souporcell count, assign or match.");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("ref", "alt", "barcodes", "donors", "out", "bin-dir", "threads", "restarts", "min-ref", "min-alt", "seed", "timeout-seconds"));
            int[] code = {2};
            FollowupSupport.externalTransaction(options, "souporcell-assign", (dest, manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createDirectory(dest.resolve(".work"));
                try {
                    assign(options, work, dest, manifest, warnings);
                    code[0] = 0;
                } catch (NoSuchFileException | AccessDeniedException | Unavailable problem) {
                    warnings.add("SKIP3. " + problem.getMessage());
                    code[0] = 3;
                } catch (IOException | IllegalArgumentException problem) {
                    warnings.add("FAIL2. " + problem.getMessage() + " Check the inputs and stage logs, then retry in a new output directory.");
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("analysis_status", switch (code[0]) {
                    case 3 -> "skipped";
                    case 2 -> "failed";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                });
                if (!warnings.isEmpty()) {
                    Files.write(dest.resolve("WARNINGS.md"), warnings);
                    warnings.forEach(err::println);
                }
            });
            return code[0];
        } catch (Exception problem) {
            err.println("SOUPORCELL FAIL2. " + problem.getMessage() + " Check --help and select a new writable output directory.");
            return 2;
        }
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }

    private static Path input(Map<String,String> opts, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath();
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) {
            throw new Unavailable("Restore a readable --" + key + " file at " + path);
        }
        return path.toRealPath();
    }

    private static Path program(Path bin, String name, String sha) throws IOException {
        Path file = bin.resolve(name);
        if (!Files.isRegularFile(file) || !Files.isExecutable(file)) throw new Unavailable(INSTALL + " Missing executable: " + file);
        if (!sha.equals(FollowupSupport.hash(file))) throw new Unavailable(INSTALL + " SHA-256 differs for " + name + ".");
        return file.toRealPath();
    }

    private static void assign(Map<String,String> opts, Path work, Path dest, Map<String,Object> manifest,
                               List<String> warnings) throws Exception {
        FollowupSupport.required(opts, "donors");
        int donors = FollowupSupport.integer(opts, "donors", 0, 2, Integer.MAX_VALUE);
        int threads = FollowupSupport.integer(opts, "threads", 1, 1, Integer.MAX_VALUE);
        int restarts = FollowupSupport.integer(opts, "restarts", 100, 1, Integer.MAX_VALUE);
        int minRef = FollowupSupport.integer(opts, "min-ref", 10, 0, Integer.MAX_VALUE);
        int minAlt = FollowupSupport.integer(opts, "min-alt", 10, 0, Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(opts, "seed", 4, 0, 255);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        Path refs = input(opts, "ref"), alts = input(opts, "alt"), barcodes = input(opts, "barcodes");
        manifest.put("source_commit", COMMIT);
        manifest.put("source_version", "2.5");
        manifest.put("settings", Map.of("donors", donors, "threads", threads, "restarts", restarts,
                "min_ref", minRef, "min_alt", minAlt, "seed", seed, "timeout_seconds_per_stage", timeout));
        String fallback = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "souporcell", "2.5", "bin").toString();
        Path bin = Path.of(opts.getOrDefault("bin-dir", System.getenv().getOrDefault("SOUPORCELL_BIN_DIR", fallback))).toAbsolutePath();
        Path souporcell = program(bin, "souporcell", CLUSTER_SHA);
        Path troublet = program(bin, "troublet", DOUBLET_SHA);
        Map<Path,String> original = new LinkedHashMap<>();
        for (Path p : List.of(refs, alts, barcodes)) original.put(p, FollowupSupport.hash(p));
        manifest.put("source_file_sha256", Map.of("ref", original.get(refs), "alt", original.get(alts), "barcodes", original.get(barcodes)));
        manifest.put("runtime_sha256", Map.of("souporcell", CLUSTER_SHA, "troublet", DOUBLET_SHA));
        var inputs = SouporcellCountInputs.prepare(refs, alts, barcodes, work);
        if (donors > inputs.shape().cells()) throw new IOException("The requested number of donors exceeds the number of barcodes.");
        manifest.put("input_dimensions", Map.of("loci", inputs.shape().loci(), "barcodes", inputs.shape().cells(),
                "paired_coordinates", inputs.shape().entries()));
        Path result = Files.createDirectory(work.resolve("results"));
        Path clusters = result.resolve("clusters_tmp.tsv"), calls = result.resolve("clusters.tsv");
        execute(List.of(souporcell.toString(), "-k", String.valueOf(donors), "-a", "alt.mtx", "-r", "ref.mtx",
                "--restarts", String.valueOf(restarts), "-b", "barcodes.tsv", "--min_ref", String.valueOf(minRef),
                "--min_alt", String.valueOf(minAlt), "--threads", String.valueOf(threads), "--seed", String.valueOf(seed)),
                work, clusters, dest.resolve("clustering.log"), timeout);
        verifyRows(clusters, inputs.barcodes(), donors, false, warnings);
        execute(List.of(troublet.toString(), "--alts", "alt.mtx", "--refs", "ref.mtx", "--clusters", clusters.toAbsolutePath().toString()),
                work, calls, dest.resolve("doublets.log"), timeout);
        manifest.put("assignment_counts", verifyRows(calls, inputs.barcodes(), donors, true, warnings));
        original.put(souporcell, CLUSTER_SHA);
        original.put(troublet, DOUBLET_SHA);
        RegenieRuntime.verify(original);
        Files.move(result, dest.resolve("results"));
    }

    private static void execute(List<String> command, Path work, Path output, Path log, int timeout) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile()).redirectOutput(output.toFile()).redirectError(log.toFile()).start();
        } catch (IOException failure) {
            throw new Unavailable(INSTALL + " Could not start " + Path.of(command.get(0)).getFileName() + ": " + failure.getMessage());
        }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Stage timed out. Inspect " + log.getFileName() + " or increase --timeout-seconds.");
            if (process.exitValue() != 0) throw new IOException("Stage exited " + process.exitValue() + ". Inspect " + log.getFileName() + ".");
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt();
            throw new IOException("Stage interrupted. Inspect " + log.getFileName() + ".", interrupted);
        } finally {
            if (process.isAlive()) {
                // The native stage reads only files in this attempt. Wait for it before removing them.
                process.destroyForcibly().onExit().join();
            }
        }
    }

    static Map<String,Integer> verifyRows(Path path, List<String> barcodes, int donors, boolean calls,
                                           List<String> warnings) throws IOException {
        Map<String,Integer> counts = new TreeMap<>();
        long nonfinite = 0;
        try (var reader = Files.newBufferedReader(path)) {
            if (calls) {
                var header = new StringBuilder("barcode\tstatus\tassignment\tsinglet_posterior\tdoublet_posterior\tlog_prob_singleton\tlog_prob_doublet");
                for (int donor = 0; donor < donors; donor++) header.append("\tcluster").append(donor);
                if (!header.toString().equals(reader.readLine())) throw new IOException("Unexpected troublet header. Check the donor count and represented clusters.");
            }
            for (String barcode : barcodes) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Upstream output is missing barcodes.");
                String[] fields = line.split("\t", -1);
                if (fields.length != donors + (calls ? 7 : 2) || !fields[0].equals(barcode)) {
                    throw new IOException("Upstream barcode order or number of likelihood columns differs at " + barcode + ".");
                }
                if (calls) {
                    if (!STATUSES.contains(fields[1])) throw new IOException("Unknown doublet status " + fields[1]);
                    counts.merge(fields[1], 1, Integer::sum);
                }
                String[] labels = fields[calls ? 2 : 1].split("/", -1);
                if (labels.length > (calls ? 2 : 1) || calls && (fields[1].equals("doublet") && labels.length != 2 || fields[1].equals("singlet") && labels.length != 1)) {
                    throw new IOException("Invalid cluster assignment for " + barcode);
                }
                for (String label : labels) {
                    int donor = Integer.parseInt(label);
                    if (donor < 0 || donor >= donors) throw new IOException("Cluster ID outside requested range.");
                }
                for (int i = calls ? 3 : 2; i < fields.length; i++) {
                    String field = fields[i];
                    if (field.equals("inf") || field.equals("-inf") || !Double.isFinite(Double.parseDouble(field))) nonfinite++;
                }
            }
            if (reader.readLine() != null) throw new IOException("Upstream reports extra barcode rows.");
        }
        if (nonfinite > 0) warnings.add("WARNING. " + path.getFileName() + " contains " + nonfinite
                + " nonfinite values from the original release. Inspect allele coverage and possible empty donor clusters before interpreting calls.");
        if (calls && !counts.containsKey("singlet")) warnings.add("WARNING. No singlets were called. Inspect allele coverage, donor count and pool composition.");
        return counts;
    }
}
