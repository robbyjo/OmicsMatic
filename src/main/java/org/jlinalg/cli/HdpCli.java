/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class HdpCli {
    private HdpCli() {}
    static final String HELP = """
        hdp attribute --profiles TSV --exposures TSV [--observations TSV] --out NEW
        hdp fit-original --counts TSV --nodes TSV --chains TSV --burnin N --draws N --space N
            --initial-clusters N [--priors TSV --prior-pseudocount N --prior-seed N] --out NEW
        Supply --state RDS --categories TSV --nodes TSV in place of the count/model inputs
        to sample a saved original state, retaining its frozen priors and hyperparameters.
        hdp sample-original uses the same inputs and writes chains for later extraction.
        hdp extract-original --posterior RDS --categories TSV --nodes TSV --out NEW
        Sampling accepts --cpiter N, --hh X, --alphaa X and --alphab X.
        Extraction accepts --cos-merge X and --min-sample N. It uses the first chain's sampling seed.
        Original commands accept --rscript FILE, --r-library DIR and --timeout-seconds N.
        Counts are sample by category. Fit nodes have columns node, parent, cp (root parent .).
        Chain columns are chain, activation_seed, sampling_seed. Supply trusted original RDS files.
        Extraction sidecars list all category and DP labels in original order.
        See docs/literature/hdp/WORKFLOW.md for formats, diagnostics and installation.
        """ + HdpNative.HELP;

    private static Set<String> options(String op) {
        var keys = new HashSet<String>(Set.of("out"));
        if (op.equals("attribute")) {
            keys.addAll(Set.of("profiles", "exposures", "observations"));
            return keys;
        }
        if (op.equals("summarize")) {
            keys.addAll(HdpNative.OPTIONS);
            return keys;
        }
        if (!Set.of("fit-original", "sample-original", "extract-original").contains(op))
            throw new IllegalArgumentException("Unknown hdp operation " + op);
        keys.addAll(Set.of("rscript", "r-library", "timeout-seconds", "nodes"));
        if (op.equals("extract-original")) keys.addAll(Set.of("posterior", "categories"));
        else keys.addAll(Set.of("counts", "state", "categories", "chains", "burnin", "draws", "space", "initial-clusters",
                "priors", "prior-pseudocount", "prior-seed", "hh", "alphaa", "alphab", "cpiter"));
        if (!op.equals("sample-original")) keys.addAll(Set.of("cos-merge", "min-sample"));
        return keys;
    }

    private static Map<String,String> inputs(String op, Map<String,String> opts) throws IOException {
        var names = switch (op) {
            case "extract-original" -> List.of("posterior", "categories", "nodes");
            case "summarize" -> List.of("category-counts", "dp-counts");
            case "attribute" -> opts.containsKey("observations") ? List.of("profiles", "exposures", "observations") : List.of("profiles", "exposures");
            default -> {
                if (opts.containsKey("state")) {
                    for (String fitted : List.of("counts", "priors", "prior-pseudocount", "prior-seed", "hh", "alphaa", "alphab")) {
                        if (opts.containsKey(fitted)) throw new IllegalArgumentException("--" + fitted + " cannot override a saved --state");
                    }
                    yield List.of("state", "categories", "nodes", "chains");
                }
                if (opts.containsKey("categories")) throw new IllegalArgumentException("For a fresh fit the category axis comes from --counts");
                yield opts.containsKey("priors") ? List.of("counts", "nodes", "chains", "priors") : List.of("counts", "nodes", "chains");
            }
        };
        var hashes = new LinkedHashMap<String,String>();
        for (String key : names) {
            Path file = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new NoSuchFileException("--" + key + " " + file);
            hashes.put(key, FollowupSupport.hash(file));
        }
        return hashes;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), options(op));
            int[] code = {0};
            FollowupSupport.externalTransaction(opts, "hdp-" + op, (stage, manifest) -> {
                var warnings = new LinkedHashSet<String>();
                Path products = Files.createDirectory(stage.resolve("products"));
                try {
                    var hashes = inputs(op, opts);
                    manifest.put("scientific_input_sha256", hashes);
                    Map<String,Object> result = switch (op) {
                        case "summarize" -> HdpNative.run(opts, products);
                        case "attribute" -> HdpAttribution.run(opts, products);
                        default -> HdpOriginal.run(op, opts, stage, products);
                    };
                    if (!inputs(op, opts).equals(hashes)) throw new IOException("Scientific inputs changed during the run");
                    manifest.put("analysis", result);
                    if (result.get("warnings") instanceof List<?> notes)
                        for (Object note : notes) warnings.add(note.toString());
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Supply the indicated file or install the required hdp runtime and retry in a new output directory.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Inspect the inputs and runtime log before retrying in a new output directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(products)) {
                        for (Path file : files.toList()) Files.move(file, stage.resolve(file.getFileName()));
                    }
                }
                FollowupSupport.removeTree(products);
                String status = switch (code[0]) {
                    case 3 -> "skipped";
                    case 2 -> "failed";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("analysis_status", status);
                Files.writeString(stage.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),
                        "# hdp " + status + "\n\n" + String.join("\n\n", warnings) + "\n");
            });
            Path dest = Path.of(opts.get("out"));
            if (Files.isRegularFile(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote hdp " + op + " to " + dest);
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See hdp --help and choose a new output directory.");
            return 2;
        }
    }
}
