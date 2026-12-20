/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.stream.Collectors;
import org.jlinalg.cli.IsablAnalyses.Analysis;

/** Execute explicitly bound local Mondrian jobs. Isabl exports supply metadata only. */
final class IsablDispatch {
    private IsablDispatch() {}

    private record Job(Analysis row, String operation, Path input, String sha) {}
    private static final String HEADER =
            "analysis_id\tapplication\tversion\ttarget_ids\treference_ids\toperation\tinput\tsha256";
    private static final Set<String> READY = Set.of("CREATED", "STAGED");
    private static final Set<String> OPS = Set.of("manifest", "study", "alignment", "breakpoint", "cell-counts");
    static final List<String> RUNTIME = List.of("source-dir", "cromwell", "imports", "backend-config", "options", "java");
    static final List<String> STUDY = List.of("runinfo", "cell-support");

    private static String ids(List<Long> values) {
        return values.isEmpty() ? "-" : values.stream().sorted().map(String::valueOf).collect(Collectors.joining(","));
    }

    private static Map<Long,Job> bind(Path file, Map<Long,Analysis> index) throws IOException {
        var jobs = new TreeMap<Long,Job>();
        try (var reader = Files.newBufferedReader(file)) {
            if (!HEADER.equals(reader.readLine())) throw new IOException("Use this exact jobs header\n" + HEADER);
            String line;
            int n = 1;
            while ((line = reader.readLine()) != null) {
                n++;
                String[] v = line.split("\t", -1);
                if (v.length != 8 || !v[0].matches("[1-9][0-9]{0,18}") || !v[7].matches("[a-f0-9]{64}")
                        || !OPS.contains(v[5]) || v[6].isBlank()) {
                    throw new IOException("Invalid jobs row " + n + ". Check the operation, input and SHA-256.");
                }
                Analysis a = index.get(Long.parseLong(v[0]));
                if (a == null || !a.application().equals(v[1]) || !a.version().equals(v[2]) || v[2].isBlank()
                        || a.targets().isEmpty() || !ids(a.targets().stream().map(IsablAnalyses.Target::pk).toList()).equals(v[3])
                        || !ids(a.referenceIds()).equals(v[4]) || jobs.containsKey(a.pk())) {
                    throw new IOException("Binding mismatch or duplicate on jobs row " + n
                            + ". Verify pk, application, version and ordered target/reference IDs against the export.");
                }
                jobs.put(a.pk(), new Job(a, v[5], file.toAbsolutePath().resolveSibling(v[6]).normalize(), v[7]));
            }
        }
        return jobs;
    }

    // Only pending jobs actually wait for their parents. Finished external rows are immutable evidence.
    private static List<Job> order(Map<Long,Job> jobs) throws IOException {
        var waiting = new HashMap<Long,Integer>();
        var children = new HashMap<Long,List<Long>>();
        var queue = new PriorityQueue<Long>();
        for (Job job : jobs.values()) {
            Analysis a = job.row();
            int n = 0;
            if (READY.contains(a.status())) for (Long parent : a.dependencies()) if (jobs.containsKey(parent)) {
                children.computeIfAbsent(parent, k -> new ArrayList<>()).add(a.pk());
                n++;
            }
            waiting.put(a.pk(), n);
            if (n == 0) queue.add(a.pk());
        }
        var sorted = new ArrayList<Job>();
        while (!queue.isEmpty()) {
            long pk = queue.remove();
            sorted.add(jobs.get(pk));
            for (long child : children.getOrDefault(pk, List.of())) {
                if (waiting.merge(child, -1, Integer::sum) == 0) queue.add(child);
            }
        }
        if (sorted.size() != jobs.size()) throw new IOException("Cycle in active analyses. Correct the dependency links.");
        return sorted;
    }

    private static List<String> args(Job job, Map<String,String> opts, Path dest) {
        String op = job.operation();
        boolean wdl = op.equals("alignment") || op.equals("breakpoint");
        var args = new ArrayList<String>();
        if (wdl) args.addAll(List.of("run", "--workflow", op));
        else args.add(op);
        args.add(switch (op) {
            case "study" -> "--runs";
            case "cell-counts" -> "--reads";
            default -> "--inputs";
        });
        args.add(job.input().toString());
        for (String key : wdl ? RUNTIME : op.equals("study") ? STUDY : List.<String>of()) {
            if (opts.containsKey(key)) args.addAll(List.of("--" + key, opts.get(key)));
        }
        args.addAll(List.of("--out", dest.toString()));
        return args;
    }

    private record Outcome(String state, int code, String note) {}

    private static Outcome execute(Job job, Map<String,String> opts, Set<Long> finished, Path stage,
                                   List<String[]> events) throws IOException {
        Analysis a = job.row();
        String id = Long.toString(a.pk());
        if (IsablCli.done(a)) return new Outcome("EXISTING", 0, "Already terminal. No local results produced.");
        if (!READY.contains(a.status())) return new Outcome("HELD", 3,
                "Review the existing status with your administrator. Never resubmit an active or failed job here.");
        for (Long pk : a.dependencies()) if (!finished.contains(pk))
            return new Outcome("BLOCKED", 3, "Resolve dependency " + pk + " and supply its completed record.");
        if (!Files.isRegularFile(job.input()) || !Files.isReadable(job.input()))
            return new Outcome("SKIPPED", 3, "Restore the readable local input named in the jobs table.");
        if (!FollowupSupport.hash(job.input()).equals(job.sha()))
            return new Outcome("FAILED", 2, "Input SHA-256 mismatch. Verify the source and the job binding.");
        if (job.operation().equals("alignment") || job.operation().equals("breakpoint")) {
            if (!opts.containsKey("source-dir") || !opts.containsKey("cromwell"))
                return new Outcome("SKIPPED", 3, "Supply trusted --source-dir and --cromwell paths and the task backend. See mondrian run --help.");
        }
        var dest = stage.resolve("jobs").resolve(id);
        events.add(new String[]{id, "SUBMITTED"});
        events.add(new String[]{id, "STARTED"});
        int code;
        try (var out = new PrintStream(OutputStream.nullOutputStream());
             var err = new PrintStream(Files.newOutputStream(stage.resolve(id + ".stderr.txt")), false,
                     java.nio.charset.StandardCharsets.UTF_8)) {
            code = MondrianCli.run(args(job, opts, dest).toArray(String[]::new), out, err);
        }
        if (!Files.isRegularFile(job.input()) || !FollowupSupport.hash(job.input()).equals(job.sha()))
            return new Outcome("FAILED", 2, "Input changed. Discard this job's products and restore the pinned input.");
        if (code != 0 || !Files.isRegularFile(dest.resolve("manifest.yaml")))
            return new Outcome(code == 3 ? "SKIPPED" : "FAILED", code == 3 ? 3 : 2,
                    "Inspect " + id + ".stderr.txt and any job WARNINGS.md. Restore prerequisites or correct inputs.");
        return new Outcome("FINISHED", 0, Files.exists(dest.resolve("WARNINGS.md"))
                ? "Read jobs/" + id + "/WARNINGS.md before using results." : "");
    }

    static int run(Map<String,String> opts, List<Analysis> rows, Path stage, List<String> notes) throws IOException {
        Map<Long,Analysis> index = new HashMap<>();
        var finished = new TreeSet<Long>();
        for (Analysis a : rows) {
            index.put(a.pk(), a);
            if (IsablCli.done(a)) finished.add(a.pk());
        }
        var ordered = order(bind(Path.of(opts.get("jobs")), index));
        var events = new ArrayList<String[]>();
        var table = new ArrayList<String[]>();
        boolean ran = false;
        int code = 0;
        for (Job job : ordered) {
            Analysis a = job.row();
            String id = Long.toString(a.pk());
            Outcome result;
            try {
                result = execute(job, opts, finished, stage, events);
            } catch (IOException ex) {
                result = new Outcome("FAILED", 2, "Check input integrity and output permissions before retrying.");
            }
            if (result.state().equals("FINISHED")) {
                ran = true;
                finished.add(a.pk());
            }
            if (result.code() == 2 || code == 0) code = result.code();
            events.add(new String[]{id, result.state()});
            table.add(new String[]{id, a.status(), job.operation(), result.state(), Integer.toString(result.code()),
                    result.note()});
            if (!result.note().isEmpty()) notes.add("Analysis " + id + " " + result.state() + ". " + result.note());
        }
        FollowupSupport.table(stage.resolve("jobs.tsv"),
                List.of("analysis_id", "export_status", "operation", "local_status", "exit_code", "action"), table);
        FollowupSupport.table(stage.resolve("events.tsv"), List.of("analysis_id", "local_event"), events);
        if (!ran && code == 0) notes.add("No new analyses. Supply a bound CREATED or STAGED analysis to run locally.");
        return code == 0 && !ran ? -1 : code;
    }
}
