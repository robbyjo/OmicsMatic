/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** JAFFA 1.09 final reporting on existing tabular evidence (R006). */
public final class JaffaCli {
    private JaffaCli() {}

    private static final String HELP = """
            jaffa report --input candidates.tsv[.gz] --out NEW [--known pairs.tsv] [--keep-regular yes|no]
            jaffa audit --input jaffa_results.csv[.gz] --out NEW [--keep-regular yes|no]
              Report groups prepared fields by sample and breakpoint. Supply gap in kb.
              Audit checks labels and rank in a final CSV without regrouping or changing known flags.
              PotentialRegularTranscript is excluded by default. See docs/literature/jaffa.md.
              Original caller execution is skipped. No external software is required.
              SKIP3 restore missing input. FAIL2 correct data or options. NO_RESULT means no retained rows.
              Check analysis-status.json and WARNINGS.md before using the output.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && Set.of("report", "audit").contains(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            boolean audit = switch (args[0]) {
                case "audit" -> true;
                case "report" -> false;
                default -> throw new IllegalArgumentException("Choose report or audit");
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    audit ? Set.of("input", "out", "keep-regular") : Set.of("input", "out", "known", "keep-regular"));
            FollowupSupport.externalTransaction(options, "jaffa " + args[0], (root, manifest) -> {
                String status;
                Path pending = Files.createDirectory(root.resolve("pending"));
                try {
                    boolean keep = switch (options.getOrDefault("keep-regular", "no")) {
                        case "yes" -> true;
                        case "no" -> false;
                        default -> throw new IOException("Choose --keep-regular yes or no");
                    };
                    var pin = AnalysisFileSupport.input(options, "input");
                    var known = options.containsKey("known") ? AnalysisFileSupport.input(options, "known") : null;
                    manifest.put("source_sha256", pin.sha256());
                    manifest.put("report_version", "1.09");
                    manifest.put("keep_regular", keep);
                    if (known != null) manifest.put("known_sha256", known.sha256());
                    int retained = JaffaReports.process(pin.path(), known == null ? null : known.path(),
                            audit, keep, pending, warnings);
                    if (known != null) verify(known);
                    verify(pin);
                    manifest.put("rows_retained", retained);
                    status = retained == 0 ? "NO_RESULT" : "completed";
                    if (retained == 0)
                        warnings.add("NO_RESULT. No rows retained. Check the input and exclusion reasons in decisions.tsv.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Restore the indicated file. " :
                            "FAIL2. Check inputs and options. ") + message(ex) +
                            ". See jaffa --help and retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(pending)) {
                        for (Path path : files.toList()) Files.move(path, root.resolve(path.getFileName()));
                    }
                }
                FollowupSupport.removeTree(pending);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# JAFFA — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + message(ex) + ". See jaffa --help and retry in a new directory.");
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
