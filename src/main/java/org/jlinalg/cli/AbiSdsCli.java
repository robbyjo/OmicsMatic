/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Retrospective expression analysis for P040 and independent ABI export controls. */
public final class AbiSdsCli {
    private AbiSdsCli() {}

    private static final String HELP = """
            abi-sds results --input SDS_sample.txt[.gz] --out NEW
              SDS 2.3 RQ Results 1.2 only. Inspect wells.tsv, summary.tsv and delta-ct.tsv.
              Delta Ct uses non-omitted numeric wells, including flagged calls.
            abi-sds curves --eds plate.eds --thresholds thresholds.tsv --out NEW
              7500 Software v2.3 RQ only. Log interpolation on exported Delta Rn.
              Supply sample_id, well, detector, threshold as four tab-separated columns.
              For a matching Results XLS use export_abi_thresholds.py if available.
            abi-sds references --input measured.tsv[.gz] --out NEW
              Supply sample_id, ACTB, HPRT1 and optionally PLA2G2D in that order.
              Tab-separated, one measured Cq per assay and sample. See references.tsv.
            Original P040 SDS 1.5.1 execution unavailable. No automatic baseline or threshold.
            Read WARNINGS.md. SKIP3 missing input, FAIL2 invalid input, NO_RESULT no usable values.
            """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String mode = args[0];
            List<String> keys = switch (mode) {
                case "results", "references" -> List.of("input");
                case "curves" -> List.of("eds", "thresholds");
                default -> throw new IllegalArgumentException("Choose results, curves or references.");
            };
            Set<String> allowed = new HashSet<>(keys);
            allowed.add("out");
            var opts = options(Arrays.copyOfRange(args, 1, args.length), allowed);
            List<String> warnings = new ArrayList<>();
            int[] exit = {0};
            externalTransaction(opts, "abi-sds " + mode, (dir, meta) -> {
                String status;
                try {
                    Map<String, Path> files = new LinkedHashMap<>();
                    Map<String, String> hashes = new LinkedHashMap<>();
                    for (String key : keys) {
                        String value = opts.get(key);
                        if (value == null || value.isBlank() || !Files.isRegularFile(Path.of(value))
                                || !Files.isReadable(Path.of(value))) {
                            warnings.add("SKIP3. ANALYSIS SKIPPED. Supply a readable --" + key + " file. "
                                    + "See abi-sds --help. If the required export is unavailable, skip this analysis.");
                            exit[0] = 3;
                            break;
                        }
                        Path p = Path.of(value).toRealPath();
                        for (Path prior : files.values()) if (Files.isSameFile(prior, p))
                            throw new IOException("Provide distinct EDS and threshold files.");
                        files.put(key, p);
                        hashes.put(key, hash(p));
                    }
                    meta.put("input_sha256", hashes);
                    if (exit[0] == 3) {
                        status = "skipped";
                    } else {
                        boolean ok = switch (mode) {
                            case "results" -> {
                                boolean observed = AbiSdsResults.read(files.get("input"), dir, warnings);
                                AbiSdsDelta.summarize(dir.resolve("wells.tsv"), dir.resolve("delta-ct.tsv"), warnings);
                                yield observed;
                            }
                            case "curves" -> AbiSdsCurves.analyze(files.get("eds"), files.get("thresholds"), dir, warnings);
                            case "references" -> AbiSdsReferences.summarize(files.get("input"), dir, warnings);
                            default -> throw new IllegalStateException(mode);
                        };
                        for (String key : keys) if (!hash(files.get(key)).equals(hashes.get(key)))
                            throw new IOException("Input changed during analysis. Check --" + key + ".");
                        status = ok ? "completed" : "no_result";
                        if (!ok) warnings.add("NO_RESULT. No usable measurements. Inspect the source and QC warnings.");
                    }
                } catch (Exception e) {
                    status = "failed";
                    exit[0] = 2;
                    warnings.add("FAIL2. ANALYSIS FAILED. " + e.getMessage()
                            + " Verify file integrity and the format in abi-sds --help. Retry with a new --out.");
                    for (String name : List.of("wells.tsv", "summary.tsv", "delta-ct.tsv", "curves.tsv",
                            "references.tsv", "cycles.tsv")) Files.deleteIfExists(dir.resolve(name));
                }
                warnings.add("SCOPE. P040 used ABI SDS 1.5.1. Its original Cq calling remains unavailable. "
                        + "Keep exported calls, independent estimates and downstream summaries separate.");
                meta.put("analysis_status", status);
                Files.writeString(dir.resolve("analysis-status.json"), "{\"status\":\"" + status
                        + "\",\"exit_code\":" + exit[0] + "}\n");
                Files.writeString(dir.resolve("WARNINGS.md"), "# ABI SDS " + mode + " — " + status + "\n\n"
                        + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Read WARNINGS.md, analysis-status.json and manifest.yaml. Keep sample data private.");
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + " See abi-sds --help and supply a new writable --out directory.");
            return 2;
        }
    }
}
