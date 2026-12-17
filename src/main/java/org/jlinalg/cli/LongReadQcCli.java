/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

/** Quality control for human long-read FASTQ from P217 and P068. */
public final class LongReadQcCli {
    private LongReadQcCli() {}

    private static final String HELP = """
            longread-qc porechop --input FILE --executable PATH_TO_PORECHOP_RUNNER_PY --out NEW
            longread-qc hifi --input FILE --script PATH_TO_HIFIADAPTERFILT_SH --blastn PATH --out NEW
              Supply a plain or gzipped four-line FASTQ. Use Porechop 0.2.4 for
              trimming or HiFiAdapterFilt v3.0.0 (script 3.0.1) for whole-read exclusion.
              --timeout SECONDS limits each external call (default 86400, shorter preflight limits).
              SKIP3 restore inputs or software. FAIL2 check options, files and log.
              NO_RESULT means no retained reads. Inspect WARNINGS.md and analysis-status.json.
              See docs/literature/longread-qc.md for installation and supported layouts.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && Set.of("porechop", "hifi").contains(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            boolean pore = switch (args[0]) {
                case "porechop" -> true;
                case "hifi" -> false;
                default -> throw new IllegalArgumentException("Choose porechop or hifi");
            };
            String tool = pore ? "Porechop 0.2.4" : "HiFiAdapterFilt v3.0.0 and BLAST+";
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    pore ? Set.of("input", "out", "executable", "timeout")
                            : Set.of("input", "out", "script", "blastn", "timeout"));
            FollowupSupport.externalTransaction(options, "longread-qc " + args[0], (root, manifest) -> {
                String status;
                manifest.put("required_tool", tool);
                Path dir = Files.createDirectory(root.resolve("run"));
                Path pending = Files.createDirectory(root.resolve("pending"));
                try {
                    int seconds = FollowupSupport.integer(options, "timeout", 86400, 1, Integer.MAX_VALUE);
                    var input = AnalysisFileSupport.input(options, "input");
                    Path plain = dir.resolve("reads.fastq");
                    long n = LongReadQcFiles.prepare(input.path(), plain);
                    long count = 0;
                    Path decisions = pending.resolve("decisions.tsv");
                    Path reads = pending.resolve("reads.fastq.gz");
                    if (n > 0 && pore) {
                        boolean unchanged = LongReadQcRuntime.porechop(dir, options, seconds, n, manifest, warnings);
                        Path trimmed = dir.resolve("trimmed.fastq");
                        count = LongReadQcFiles.porechop(plain, trimmed, decisions, unchanged);
                        if (count > 0) {
                            try (var gzip = new GZIPOutputStream(Files.newOutputStream(reads))) {
                                Files.copy(trimmed, gzip);
                            }
                        }
                    } else if (n > 0) {
                        LongReadQcRuntime.hifi(dir, options, seconds, manifest);
                        count = LongReadQcHifi.audit(plain, dir, decisions);
                        if (count > 0) Files.move(dir.resolve("reads.filt.fastq.gz"), reads);
                        for (String suffix : List.of("contaminant.blastout", "blocklist", "stats"))
                            Files.move(dir.resolve("reads." + suffix), pending.resolve("reads." + suffix));
                        if (count == n) warnings.add("WARNING. No reads flagged. Review reads.stats and the input provenance.");
                    }
                    verify(input);
                    manifest.put("input_records", n);
                    manifest.put("output_records", count);
                    Files.writeString(pending.resolve("summary.tsv"), "mode\tinput_records\toutput_records\n"
                            + args[0] + "\t" + n + "\t" + count + "\n");
                    status = count == 0 ? "NO_RESULT" : "completed";
                    if (count == 0)
                        warnings.add("NO_RESULT. No retained reads. Check summary.tsv and any decision rows before continuing.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Install or configure " + tool + " and check file paths. " :
                            "FAIL2. Check the " + tool + " version, input layout and options. ") + message(ex) +
                            ". See longread-qc --help and retry in a new directory.");
                }
                FollowupSupport.removeTree(dir);
                if (code[0] == 0) {
                    try (var files = Files.list(pending)) {
                        for (Path path : files.toList()) Files.move(path, root.resolve(path.getFileName()));
                    }
                }
                FollowupSupport.removeTree(pending);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# LONGREAD-QC — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. " + message(ex) + ". See longread-qc --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static void verify(AnalysisFileSupport.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input changed during analysis");
    }

}
