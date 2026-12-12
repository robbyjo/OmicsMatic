/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Entry points for original PyWGCNA module detection and native network matrices. */
final class PyWgcnaCli {
    private static final Set<String> OPTIONS = Set.of("expression", "python", "out", "tpm-cutoff", "powers",
            "r-squared-cut", "mean-cut", "network-type", "tom-type", "min-module-size", "merge-cut-height",
            "sample-cut-height", "tom-denom", "deep-split");
    private static final String HELP = """
            pywgcna modules --expression SAMPLES.tsv[.gz] --out NEW [--python EXE]
              [--tpm-cutoff 1] [--powers 1,2,3,4,5,6,7,8,9,10,11,13,15,17,19]
              [--r-squared-cut 0.9] [--mean-cut 100] [--min-module-size 50]
              [--network-type "signed hybrid"|signed|unsigned] [--tom-type signed|unsigned]
              [--tom-denom min|mean] [--merge-cut-height 0.2] [--deep-split 2]
              [--sample-cut-height DISTANCE]
            Header: sample followed by unique, case-sensitive gene IDs. Each row is one sample.
            Run PyWGCNA 2.2.1 preprocessing and module detection in the supplied Python environment.
            The original default keeps all sample-clustering heights. Output includes module assignments,
            ordered eigengenes, all power fits, and input gene and sample inclusion tables.
            Install the upstream runtime with python -m pip install PyWGCNA==2.2.1.
            """;
    private static final List<String> PRODUCTS = List.of("modules.tsv", "eigengenes.tsv", "soft-threshold.tsv",
            "genes.tsv", "samples.tsv", "runtime.json");

    private PyWgcnaCli() { }

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(v -> !v.equals("--no-config") && !v.equals("--no-log")).toArray(String[]::new);
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.println("pywgcna modules --help   Detect coexpression modules using original PyWGCNA 2.2.1.");
            out.println("pywgcna network --help   Calculate PyWGCNA adjacency and topological overlap in Java.");
            return 0;
        }
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (args[0].equals("network")) return PyWgcnaNetworkCli.run(rest, out, err);
        if (!args[0].equals("modules")) {
            err.println("FAIL2. Unknown operation. Run pywgcna --help.");
            return 2;
        }
        if (rest.length == 0 || (rest.length == 1 && Set.of("--help", "-h", "help").contains(rest[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> options = FollowupSupport.options(rest, OPTIONS);
            FollowupSupport.required(options, "expression");
            FollowupSupport.required(options, "out");
            int[] result = {2};
            FollowupSupport.externalTransaction(options, "pywgcna-modules", (dir, manifest) ->
                    result[0] = execute(dir, manifest, options, err));
            if (result[0] == 0) out.println("PyWGCNA finished. See modules.tsv, eigengenes.tsv and runtime.json.");
            return result[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage());
            return 2;
        }
    }

    private static int execute(Path dir, Map<String,Object> manifest, Map<String,String> options,
                               PrintStream err) throws Exception {
        Path expression = Path.of(options.get("expression")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(expression) || !Files.isReadable(expression))
            return finish(dir, manifest, err, 3, "Supply a readable --expression sample-by-gene TSV and retry with a new --out.");
        Path work = Files.createDirectory(dir.resolve("original-work"));
        try {
            Path script = work.resolve("modules.py");
            try (InputStream in = PyWgcnaCli.class.getResourceAsStream("/org/jlinalg/pywgcna/modules.py")) {
                if (in == null) throw new IOException("Missing PyWGCNA runner in the JAR. Rebuild the package.");
                Files.copy(in, script);
            }
            manifest.put("runner_sha256", FollowupSupport.hash(script));
            manifest.put("expression_sha256", FollowupSupport.hash(expression));
            List<String> cmd = new ArrayList<>(List.of(FollowupSupport.executable(options.getOrDefault("python", "python3")),
                    "-B", script.toString(), "--expression", expression.toString()));
            for (var entry : options.entrySet())
                if (!Set.of("python", "out", "expression").contains(entry.getKey()))
                    cmd.addAll(List.of("--" + entry.getKey(), entry.getValue()));
            ProcessBuilder pb = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(dir.resolve("original.log").toFile());
            pb.environment().put("MPLBACKEND", "Agg");
            pb.environment().put("MPLCONFIGDIR", work.resolve("matplotlib").toString());
            Process child;
            try {
                child = pb.start();
            } catch (IOException e) {
                return finish(dir, manifest, err, 3, "Supply --python from an environment with PyWGCNA==2.2.1. " + e.getMessage());
            }
            int code;
            try {
                code = child.waitFor();
            } catch (InterruptedException interrupted) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                Thread.currentThread().interrupt();
                throw interrupted;
            }
            manifest.put("worker_exit_code", code);
            if (code != 0) {
                Path partial = work.resolve("partial-soft-threshold.tsv");
                if (Files.isRegularFile(partial)) Files.move(partial, dir.resolve(partial.getFileName()));
                Path reason = work.resolve("diagnostic.txt");
                return finish(dir, manifest, err, code == 3 ? 3 : 2, Files.exists(reason)
                        ? Files.readString(reason).strip() : "Check original.log, available memory and model settings. Retry with a new --out.");
            }
            for (String name : PRODUCTS)
                if (!Files.isRegularFile(work.resolve(name)) || Files.size(work.resolve(name)) == 0)
                    return finish(dir, manifest, err, 2, "The worker omitted " + name + ". Inspect original.log and retry with a new --out.");
            for (String name : PRODUCTS) Files.move(work.resolve(name), dir.resolve(name));
            if (Files.exists(work.resolve("WARNINGS.md"))) {
                Files.move(work.resolve("WARNINGS.md"), dir.resolve("WARNINGS.md"));
                err.println(Files.readString(dir.resolve("WARNINGS.md")).strip());
            }
            return finish(dir, manifest, err, 0, "");
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static int finish(Path dir, Map<String,Object> manifest, PrintStream err, int code, String reason) throws IOException {
        String status = code == 0 ? "completed" : code == 3 ? "skipped" : "failed";
        manifest.put("analysis_status", status);
        Files.writeString(dir.resolve("status.tsv"), "operation\tstatus\texit_code\nmodules\t" + status + "\t" + code + "\n");
        if (code != 0) {
            String message = (code == 3 ? "SKIP3. " : "FAIL2. ") + reason;
            Files.writeString(dir.resolve("WARNINGS.md"), "# PyWGCNA analysis " + status + "\n\n" + message + "\n");
            err.println(message);
        }
        return code;
    }
}
