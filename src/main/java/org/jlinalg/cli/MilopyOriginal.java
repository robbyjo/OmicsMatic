/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class MilopyOriginal {
    static final Set<String> OPTIONS = Set.of("edition","h5ad","stage","sample-col","neighbors-key","prop","seed",
            "design","model-contrasts","subset-samples","add-intercept","python","timeout-seconds");

    private MilopyOriginal() {}

    static List<String> arguments(Map<String,String> options) {
        String edition = FollowupSupport.required(options, "edition");
        if (!Set.of("0.0.999", "0.1.1").contains(edition))
            throw new IllegalArgumentException("Choose --edition 0.0.999 or 0.1.1");
        String stage = options.getOrDefault("stage", "neighborhoods");
        if (!Set.of("neighborhoods", "counts", "da").contains(stage))
            throw new IllegalArgumentException("Choose --stage neighborhoods, counts or da");
        var args = new ArrayList<>(List.of("--edition", edition, "--stage", stage));
        if (!stage.equals("neighborhoods")) FollowupSupport.required(options, "sample-col");
        if (stage.equals("da")) {
            String design = FollowupSupport.required(options, "design");
            String name = "[A-Za-z][A-Za-z0-9_.]*";
            if (!design.matches("\\s*~\\s*" + name + "(?:\\s*[+*]\\s*" + name + ")*\\s*"))
                throw new IllegalArgumentException("Use an R design such as '~ group + age' with named covariates and + or *");
            if (options.containsKey("model-contrasts") &&
                    !options.get("model-contrasts").matches("\\s*" + name + "(?:\\s*[+-]\\s*" + name + ")*\\s*"))
                throw new IllegalArgumentException("Use a named model contrast such as groupCase-groupControl");
            if (options.containsKey("add-intercept")) args.addAll(List.of("--add-intercept",
                    Boolean.toString(FollowupSupport.bool(options,"add-intercept",true))));
        } else if (List.of("design","model-contrasts","subset-samples","add-intercept").stream().anyMatch(options::containsKey)) {
            throw new IllegalArgumentException("Design, contrast, sample subset and intercept options require --stage da");
        }
        if (options.containsKey("prop")) {
            double prop = FollowupSupport.number(options, "prop", 0.1);
            if (!(prop > 0 && prop <= 1)) throw new IllegalArgumentException("--prop must be in (0, 1]");
            args.addAll(List.of("--prop", Double.toString(prop)));
        }
        if (options.containsKey("seed")) args.addAll(List.of("--seed", Integer.toString(
                FollowupSupport.integer(options, "seed", 42, Integer.MIN_VALUE, Integer.MAX_VALUE))));
        for (String key : List.of("sample-col","neighbors-key","design","model-contrasts"))
            if (options.containsKey(key)) args.addAll(List.of("--"+key, FollowupSupport.required(options,key)));
        return args;
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        List<String> flags = arguments(options);
        if (!options.containsKey("h5ad"))
            throw new VariantScoreAnalysis.Unavailable("Supply --h5ad with a saved Scanpy graph and its cell coordinates");
        var inputs = new LinkedHashMap<String,Path>();
        inputs.put("h5ad", GgdistData.file(options, "h5ad", manifest));
        if (options.containsKey("subset-samples"))
            inputs.put("subset-samples", GgdistData.file(options, "subset-samples", manifest));
        int timeout = FollowupSupport.integer(options,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        String python = options.getOrDefault("python", System.getenv().getOrDefault("MILOPY_PYTHON",
                System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        if (python.contains("/") || python.contains("\\")) python = Path.of(python).toAbsolutePath().normalize().toString();
        String stage = options.getOrDefault("stage","neighborhoods");
        var products = new ArrayList<>(List.of("cells.tsv","neighborhoods.tsv","membership.mtx","runtime.json"));
        if (!stage.equals("neighborhoods")) products.addAll(List.of("samples.tsv","counts.mtx"));
        if (stage.equals("da")) products.add("da.tsv");
        Path scratch = Files.createTempDirectory(dir,"milopy-");
        Path log = dir.toAbsolutePath().getParent().resolve("milopy.log");
        try {
            Path worker = scratch.resolve("run_milopy.py");
            try (var stream = MilopyOriginal.class.getResourceAsStream("/org/jlinalg/cli/milopy/run_milopy.py")) {
                if (stream == null) throw new IOException("Restore the packaged milopy entry point");
                Files.copy(stream,worker);
            }
            var command = new ArrayList<>(List.of(python,"-B",worker.toAbsolutePath().toString()));
            command.addAll(flags);
            inputs.forEach((key,path) -> command.addAll(List.of("--"+key,path.toString())));
            int status = execute(command,scratch,log,timeout);
            if (status != 0) {
                String detail;
                try (var lines = Files.lines(log,StandardCharsets.UTF_8)) {
                    detail = lines.filter(s -> !s.isBlank()).reduce((a,b) -> b).orElse("Inspect milopy.log");
                }
                if (status == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original milopy exited " + status + ". " + detail);
            }
            for (var entry : inputs.entrySet())
                if (!FollowupSupport.hash(entry.getValue()).equals(manifest.get(entry.getKey()+"_sha256")))
                    throw new IOException("Input changed during milopy analysis: " + entry.getValue());
            JsonObject info = JsonParser.parseString(Files.readString(scratch.resolve("runtime.json"))).getAsJsonObject();
            if (!options.get("edition").equals(info.get("edition").getAsString()) || !stage.equals(info.get("stage").getAsString())
                    || info.get("n_cells").getAsInt() < 1 || info.get("n_neighborhoods").getAsInt() < 1)
                throw new IOException("Invalid original milopy result. Inspect milopy.log");
            info.getAsJsonArray("warnings").forEach(x -> warnings.add(x.getAsString()));
            var hashes = new LinkedHashMap<String,String>();
            for (String name : products) {
                Path result = scratch.resolve(name);
                if (!Files.isRegularFile(result) || Files.size(result) == 0) throw new IOException("Missing original " + name);
                hashes.put(name, FollowupSupport.hash(result));
            }
            for (String name : products) Files.move(scratch.resolve(name),dir.resolve(name));
            manifest.put("runtime",info);
            manifest.put("output_sha256",hashes);
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    private static int execute(List<String> command, Path scratch, Path log, int timeout) throws Exception {
        Process child;
        try {
            ProcessBuilder builder = new ProcessBuilder(command).directory(scratch.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile());
            builder.environment().put("PYTHONIOENCODING", "utf-8");
            child = builder.start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Select the Python executable containing the requested milopy edition with --python");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original milopy exceeded --timeout-seconds. Inspect milopy.log or increase the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }
}
