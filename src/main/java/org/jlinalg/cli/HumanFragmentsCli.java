/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Retrospective human tandem mass spectrum scoring. */
final class HumanFragmentsCli {
    private HumanFragmentsCli() {}
    private static final String HELP = """
            human-fragments export --input MSFragger.tsv --out NEW
              Check exported intensity arrays, unshifted hyperscores and localization maxima.
            human-fragments match (--input candidates.tsv | --precursors DIRECTORY)
              --spectra run.mzML (--da WIDTH | --ppm WIDTH) --out NEW
              [--max-charge 1] [--top-peaks 150] [--min-peaks 1] [--min-ratio 0.01]
              [--exclude-precursor 0] [--unique-only false] [--details false]
              The fragment half-width is measured from the observed peak. Supply a single centroid
              MS2 run. Use a human-precursors --emit-candidates directory or a table containing
              scannum, precursor_neutral_mass, charge, hit_rank, peptide and modification_info.
              Empty modification_info means unmodified. Include all applicable shifts explicitly.
              Strict mode withholds ambiguous scores. --unique-only true scores isolated pairs.
            Licensed MSFragger search skipped. These operations cannot estimate FDR.
            SKIP3. Restore missing inputs. FAIL2. Correct invalid data and use a new directory.
            Read WARNINGS.md and docs/literature/human-fragments.md before interpretation.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-config") && !s.equals("--no-log"))
                .toArray(String[]::new);
        if (args.length == 0 || Arrays.stream(args).anyMatch(Set.of("-h","--help","help")::contains)) {
            out.print(HELP);
            return 0;
        }
        int[] code = {0};
        try {
            boolean match = args[0].equals("match");
            if (!match && !args[0].equals("export")) throw new IllegalArgumentException("Choose match or export");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), match
                    ? Set.of("out","input","precursors","spectra","da","ppm","max-charge","top-peaks","min-peaks",
                            "min-ratio","exclude-precursor","unique-only","details") : Set.of("out","input"));
            var warnings = new ArrayList<String>();
            warnings.add("Licensed MSFragger execution skipped. Scores cannot establish peptide identity or FDR.");
            // Hash all inputs together after the readability check, so missing access also produces SKIP3.
            var transaction = new TreeMap<>(opts);
            transaction.remove("input");
            FollowupSupport.transaction(transaction,"human-fragments " + args[0], (root, manifest) -> {
                manifest.put("options", opts);
                String state;
                Path stage = Files.createDirectory(root.resolve("pending"));
                try {
                    var inputs = new TreeMap<String,Path>();
                    Path directory = null;
                    if (match) inputs.put("spectra",Path.of(FollowupSupport.required(opts,"spectra")));
                    if (opts.containsKey("precursors")) {
                        if (opts.containsKey("input")) throw new IOException("Choose only one candidate source");
                        directory = Path.of(FollowupSupport.required(opts,"precursors"));
                        for (String name : Set.of("matches.tsv","candidates.tsv")) inputs.put(name,directory.resolve(name));
                    } else inputs.put("input",Path.of(FollowupSupport.required(opts,"input")));
                    var hashes = new TreeMap<String,String>();
                    for (var e : inputs.entrySet()) {
                        if (!Files.isRegularFile(e.getValue()) || !Files.isReadable(e.getValue()))
                            throw new NoSuchFileException("Provide a readable file for " + e.getKey());
                        hashes.put(e.getKey(), FollowupSupport.hash(e.getValue()));
                    }
                    manifest.put("input_sha256",hashes);
                    manifest.put("method","Kong et al. 2017, doi:10.1038/nmeth.4256");
                    Map<String,Long> totals = new TreeMap<>();
                    if (match) {
                        var settings = HumanFragmentMatch.Settings.parse(opts);
                        var candidates = directory == null ? HumanFragmentCandidates.direct(inputs.get("input"))
                                : HumanFragmentCandidates.precursor(directory);
                        HumanFragmentMatch.run(inputs.get("spectra"),candidates,settings,stage,totals,warnings);
                    } else {
                        HumanFragmentExport.run(inputs.get("input"),stage,totals,warnings);
                    }
                    for (var e : inputs.entrySet()) if (!hashes.get(e.getKey()).equals(FollowupSupport.hash(e.getValue())))
                        throw new IOException("Input changed during analysis. Restore " + e.getKey());
                    try (var summary = Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        summary.write("metric\tvalue\n");
                        for (var e : totals.entrySet()) summary.write(e.getKey() + "\t" + e.getValue() + "\n");
                    }
                    manifest.put("totals",totals);
                    if (totals.getOrDefault("missing_scans",0L) > 0) {
                        state = "skipped";
                        code[0] = 3;
                        warnings.add(0,"SKIP3. Partial results. Supply the matching mzML run for every MISSING_SCAN row.");
                    } else if (totals.get(match ? "scored" : "rows") == 0) {
                        state = "no_result";
                        warnings.add(0,"NO_RESULT. No eligible comparisons. Check inputs, ion series and tolerances.");
                    } else state = "completed";
                } catch (IOException | IllegalArgumentException | java.io.UncheckedIOException failure) {
                    code[0] = failure instanceof NoSuchFileException || failure instanceof java.nio.file.AccessDeniedException ? 3 : 2;
                    state = code[0] == 3 ? "skipped" : "failed";
                    warnings.add(0, (code[0] == 3 ? "SKIP3. Restore the required inputs. " :
                            "FAIL2. Check arrays, candidate identifiers, modifications and spectrum encoding. ")
                            + failure.getMessage() + ". Retry in a new output directory.");
                }
                if (Files.isRegularFile(stage.resolve("summary.tsv")) && !state.equals("failed")) {
                    try (var outputs = Files.list(stage)) {
                        for (Path file : outputs.toList()) Files.move(file,root.resolve(file.getFileName()));
                    }
                }
                FollowupSupport.removeTree(stage);
                manifest.put("analysis_status",state);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + state + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# Human fragments " + state + "\n\n"
                        + String.join("\n\n",warnings) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + opts.get("out"));
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". Check human-fragments --help and use a new destination.");
            return 2;
        }
    }
}
