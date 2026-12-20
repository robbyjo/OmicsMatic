/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** R006 exome burden using MuTect2-filtered somatic calls for a single tumour. */
public final class ExomeTmbCli {
    private ExomeTmbCli() {}
    private static final String HELP = """
            exome-tmb --input filtered.vcf[.gz] --unit record|allele (--bases N | --targets measured.bed) --out NEW
            Supply the complete filtered small-variant VCF for ONE tumour or matched pair.
            Count PASS records once each, or passing alleles using pipe-separated AS_FilterStatus.
            The allele unit requires per-ALT evidence at multiallelic PASS sites.
            Supply the measured captured and sequenced size in bases or as zero-based half-open BED.
            The BED union gives the denominator. It does not restrict the numerator.
            Check summary.tsv, records.tsv, WARNINGS.md and analysis-status.json.
            SKIP3. Restore unreadable inputs. FAIL2. Fix the data or options and retry in a new folder.
            NO_RESULT. No variants were supplied. Keep VCFs and reports private.
            """;

    private static Path readable(Map<String, String> opts, String key) throws IOException {
        String value = opts.get(key);
        if (value == null || value.isBlank() || !Files.isRegularFile(Path.of(value)) || !Files.isReadable(Path.of(value)))
            throw new NoSuchFileException("Supply a readable file for --" + key);
        return Path.of(value);
    }

    private static long size(String value) throws IOException {
        if (value.matches("[0-9]+")) {
            try {
                long n = Long.parseLong(value);
                if (n > 0) return n;
            } catch (NumberFormatException overflow) { /* report the domain below */ }
        }
        throw new IOException("Supply --bases as a positive 64-bit integer in bases");
    }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input", "out", "bases", "targets", "unit"));
            int[] exit = {0};
            var warnings = new ArrayList<String>();
            transaction(opts, "exome-tmb", (dir, manifest) -> {
                manifest.put("study", "R006");
                manifest.put("doi", "10.1038/s41588-024-01929-x");
                manifest.put("method", "PASS variants per captured and sequenced megabase");
                String status;
                try {
                    Path input = readable(opts, "input");
                    if (opts.containsKey("bases") == opts.containsKey("targets"))
                        throw new IOException("Supply exactly one of --bases and --targets");
                    Path bed = opts.containsKey("targets") ? readable(opts, "targets") : null;
                    String before = bed == null ? null : hash(bed);
                    ExomeTargets regions = bed == null ? null : ExomeTargets.read(bed);
                    long bases = regions == null ? size(opts.get("bases")) : regions.bases();
                    long total = ExomeBurden.calculate(input, bases, regions, opts.get("unit"), dir, warnings);
                    if (!(manifest.get("input_sha256") instanceof Map<?, ?> inputs)
                            || !hash(input).equals(inputs.get("input")) || (bed != null && !hash(bed).equals(before)))
                        throw new IOException("Inputs changed during analysis. Supply stable files");
                    if (bed != null) manifest.put("targets_sha256", before);
                    manifest.put("exome_bases", bases);
                    manifest.put("vcf_records", total);
                    warnings.add("R006 research calculation only. Confirm one tumour per VCF and the measured denominator."
                            + " Counted unit is " + opts.get("unit") + ". No additional SNV screens were applied."
                            + " Keep variant records and paths private.");
                    status = total == 0 ? "no_result" : "completed";
                } catch (IOException | IllegalArgumentException | ArithmeticException e) {
                    Files.deleteIfExists(dir.resolve("records.tsv"));
                    Files.deleteIfExists(dir.resolve("summary.tsv"));
                    boolean skip = e instanceof NoSuchFileException || e instanceof AccessDeniedException;
                    exit[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.clear();
                    warnings.add((skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + Objects.toString(e.getMessage(), e.getClass().getSimpleName())
                            + ". Check exome-tmb --help and retry in a new directory.");
                }
                manifest.put("analysis_status", status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + exit[0] + "}\n");
                Files.writeString(dir.resolve("WARNINGS.md"), "# R006 exome burden — " + status + "\n\n"
                        + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. ANALYSIS FAILED. " + e.getMessage()
                    + ". Check exome-tmb --help and choose a new directory.");
            return 2;
        }
    }

}
