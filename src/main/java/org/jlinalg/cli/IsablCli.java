/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.cli.IsablAnalyses.Analysis;

/** Native Isabl analysis lookup and explicitly bound local Mondrian operations. */
final class IsablCli {
    private IsablCli() {}

    private static final String HELP = """
            isabl inventory --analyses EXPORT.json --application APP --project TITLE --individual ID --out NEW
            isabl fetch --application APP --project TITLE --individual ID --out NEW
            isabl run --analyses EXPORT.json --jobs BINDINGS.tsv --out NEW
              [--runinfo CSV --cell-support CSV.gz] [--source-dir DIR --cromwell JAR
               --imports ZIP --backend-config CONF --options JSON --java JAVA]
            Use --no-log --no-config and a private output directory. Supply ISABL_API_URL and
            ISABL_API_TOKEN privately for read-only fetch. No credentials are required for local work.
            Lookup selects FINISHED or SUCCEEDED analyses of MONDRIAN-QC, MONDRIAN-SNVGENOTYPING
            or SIGNALS. Local run accepts CREATED and STAGED jobs and never writes to Isabl.
            BINDINGS.tsv header (tab separated)
            analysis_id\tapplication\tversion\ttarget_ids\treference_ids\toperation\tinput\tsha256
            Sort numeric IDs in each comma-separated list. Use - for no references. Pin local inputs.
            Operations are study, manifest, cell-counts, alignment and breakpoint. Review the bindings
            and WDL configuration before execution. See docs/literature/catalog-20261220/ISABL.md.
            """;
    private static final Map<String,List<String>> FILES = Map.of(
            "MONDRIAN-QC", List.of("reads", "metrics"),
            "MONDRIAN-SNVGENOTYPING", List.of("vartrix"), "SIGNALS", List.of("hscn"));

    static boolean done(Analysis a) {
        return a.status().equals("SUCCEEDED") || a.status().equals("FINISHED");
    }

    private static int inventory(Map<String,String> opts, List<Analysis> rows, Path stage, List<String> notes)
            throws IOException {
        String app = opts.get("application");
        var results = new ArrayList<String[]>();
        var targets = new ArrayList<String[]>();
        int incomplete = 0;
        for (Analysis a : rows.stream().sorted(Comparator.comparingLong(Analysis::pk)).toList()) {
            if (!done(a) || !app.equals(a.application())) continue;
            String id = Long.toString(a.pk());
            boolean matched = false, partial = a.targets().isEmpty();
            for (var t : a.targets()) {
                if (t.individual().isBlank() || t.projects().isEmpty()) partial = true;
                if (opts.get("individual").equals(t.individual()) && t.projects().contains(opts.get("project"))) {
                    targets.add(new String[]{id, Long.toString(t.pk()), t.systemId()});
                    matched = true;
                }
            }
            if (matched) for (String key : FILES.get(app)) {
                String value = a.results().getOrDefault(key, "");
                if (value.isBlank()) partial = true;
                else results.add(new String[]{id, app, a.version(), a.status(), key, value});
            }
            if (partial) incomplete++;
        }
        FollowupSupport.table(stage.resolve("targets.tsv"), List.of("analysis_id", "target_id", "system_id"), targets);
        FollowupSupport.table(stage.resolve("results.tsv"),
                List.of("analysis_id", "application", "version", "status", "key", "file"), results);
        if (incomplete != 0) {
            notes.add(incomplete + " analyses have incomplete target metadata or missing result paths. "
                    + "Request expanded targets, project titles, individual identifiers and file results. Tables are partial.");
            return 3;
        }
        if (targets.isEmpty()) {
            notes.add("No eligible records. Check the application, status and both selectors on the same target.");
            return -1;
        }
        return 0;
    }

    private static int process(String mode, Map<String,String> opts, Path stage, Map<String,Object> manifest,
                               List<String> notes) throws IOException, InterruptedException {
        boolean run = mode.equals("run");
        List<Analysis> rows;
        if (mode.equals("fetch")) {
            String api = System.getenv("ISABL_API_URL");
            String token = System.getenv("ISABL_API_TOKEN");
            if (api == null || api.isBlank() || token == null || token.isBlank())
                throw new IsablApi.Unavailable("Set ISABL_API_URL and ISABL_API_TOKEN privately or use isabl inventory.");
            rows = IsablApi.fetch(api, token, opts.get("application"), opts.get("project"), opts.get("individual"));
        } else {
            var hashes = new LinkedHashMap<String,String>();
            for (String key : run ? List.of("analyses", "jobs", "runinfo", "cell-support") : List.of("analyses")) {
                if (!opts.containsKey(key)) continue;
                Path file = Path.of(opts.get(key));
                if (!Files.isRegularFile(file) || !Files.isReadable(file))
                    throw new IsablApi.Unavailable("Supply a readable local file for --" + key + ".");
                hashes.put(key, FollowupSupport.hash(file));
            }
            manifest.put("input_sha256", hashes);
            rows = IsablAnalyses.read(Path.of(opts.get("analyses")));
            manifest.put("analyses", rows.size());
            int code = run ? IsablDispatch.run(opts, rows, stage, notes) : inventory(opts, rows, stage, notes);
            for (var entry : hashes.entrySet()) {
                if (!entry.getValue().equals(FollowupSupport.hash(Path.of(opts.get(entry.getKey())))))
                    throw new IOException("Source changed during processing. Discard these outputs and restore the original files.");
            }
            return code;
        }
        manifest.put("analyses", rows.size());
        return inventory(opts, rows, stage, notes);
    }

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-config") && !s.equals("--no-log"))
                .toArray(String[]::new);
        if (args.length == 0 || Arrays.stream(args).anyMatch(Set.of("-h", "--help", "help")::contains)) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode = args[0];
            if (!Set.of("inventory", "fetch", "run").contains(mode))
                throw new IllegalArgumentException("Choose inventory, fetch or run.");
            boolean run = mode.equals("run");
            var required = new HashSet<>(run ? Set.of("analyses", "jobs", "out")
                    : Set.of("application", "project", "individual", "out"));
            if (mode.equals("inventory")) required.add("analyses");
            var allowed = new HashSet<>(required);
            if (run) {
                allowed.addAll(IsablDispatch.RUNTIME);
                allowed.addAll(IsablDispatch.STUDY);
            }
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            for (String key : required) FollowupSupport.required(opts, key);
            if (!run && !FILES.containsKey(opts.get("application")))
                throw new IllegalArgumentException("Choose MONDRIAN-QC, MONDRIAN-SNVGENOTYPING or SIGNALS.");
            int[] rc = {0};
            FollowupSupport.externalTransaction(Map.of("out", opts.get("out")), "isabl-" + mode, (stage, manifest) -> {
                var notes = new ArrayList<String>();
                if (!run) manifest.put("application", opts.get("application"));
                try {
                    rc[0] = process(mode, opts, stage, manifest, notes);
                } catch (IsablApi.Unavailable e) {
                    rc[0] = 3;
                    notes.add(e.getMessage());
                } catch (InterruptedException e) {
                    Thread.currentThread().interrupt();
                    rc[0] = 3;
                    notes.add("Request interrupted. Retry when the endpoint is available.");
                } catch (IOException e) {
                    rc[0] = 2;
                    notes.add(e.getMessage() == null ? "Check input and output access." : e.getMessage());
                } catch (IllegalArgumentException e) {
                    rc[0] = 2;
                    notes.add("Check the IDs and paths in the local bindings.");
                }
                String status = switch (rc[0]) {
                    case 2 -> "failed";
                    case 3 -> "skipped";
                    case -1 -> "no_result";
                    default -> "completed";
                };
                rc[0] = Math.max(rc[0], 0);
                manifest.put("analysis_status", status);
                Files.writeString(stage.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + rc[0] + "}\n");
                if (!notes.isEmpty()) {
                    String header = switch (rc[0]) {
                        case 2 -> "FAIL2. Check inputs and individual job states before using any outputs.";
                        case 3 -> "SKIP3. Required work is incomplete. Check prerequisites and retry in a new directory.";
                        default -> "Isabl " + status + ". Review the following limits.";
                    };
                    String msg = header + "\n\n" + String.join("\n\n", notes);
                    Files.writeString(stage.resolve("WARNINGS.md"), "# " + msg + "\n");
                    err.println(msg);
                }
                if (rc[0] == 0) out.println("Isabl " + mode + " " + status + ". No remote state was changed.");
            });
            return rc[0];
        } catch (Exception error) {
            err.println("FAIL2. " + error.getMessage() + " Check options and select a fresh output path. See isabl --help.");
            return 2;
        }
    }
}
