/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Typed transport for the installed Python AnnData object and its two concatenation APIs. */
final class AnnDataCli {
    static final String HELP = """
            anndata create-original --matrix CELLS_BY_MARKERS.tsv[.gz] --obs METADATA.tsv[.gz] --out NEW
              [--obs-numeric FIELD1,FIELD2] [--spatial-columns X,Y]
              Both first columns are unique cell IDs. Metadata is matched by ID. Marker headers
              become var_names. Empty metadata values are missing, and text labels retain leading
              zeros. Optional coordinates also populate obsm['spatial']. Matrix X is float64.
            anndata roundtrip-original --input FILE.h5ad --out NEW
              Read and write a complete object with the installed anndata library.
            anndata concat-original --inputs MANIFEST.tsv[.gz] --out NEW [--api modern|legacy]
              Manifest columns key,path list at least two H5AD inputs in cell order.
              Relative paths resolve beside the manifest. Match shared variables by exact name.
              Modern calls anndata.concat(axis=0,join='inner') and accepts --label FIELD,
              --index-unique SEP, --merge and --uns-merge none|same|unique|first|only,
              and --pairwise true|false. Its defaults leave observation IDs unchanged.
              Legacy calls first.concatenate(*others,join='inner'); default batch key is
              'batch' and IDs get numbered suffixes. --label, --index-unique and
              --uns-merge can override those defaults. Manifest keys name modern batches.
            All operations: [--python EXECUTABLE] [--expected-version EXACT_RELEASE]
              [--timeout SECONDS]. Create, roundtrip and concat accept --compression none|gzip|lzf.
              Outputs include data.h5ad and summary.json. Concatenation loads objects into memory.
            """ + AnnDataSubset.HELP;
    private static final Set<String> COMMON = Set.of("out","python","timeout","expected-version","compression");
    private static final Set<String> MERGES = Set.of("none","same","unique","first","only");
    private AnnDataCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && (args[0].equals("subset-original") || args[0].equals("align-reference-original"))) return AnnDataSubset.run(args, out, err);
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        var accepted = new HashSet<>(COMMON);
        switch (op) {
            case "create-original" -> accepted.addAll(List.of("matrix","obs","obs-numeric","spatial-columns"));
            case "roundtrip-original" -> accepted.add("input");
            case "concat-original" -> accepted.addAll(List.of("inputs","label","index-unique","api","merge","uns-merge","pairwise"));
            default -> { err.println("FAIL2. Unknown AnnData operation. See anndata --help."); return 2; }
        }
        try {
            var opt = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), accepted);
            return VariantScoreAnalysis.execute("anndata", op, opt, out, err,
                    (work, manifest, warnings) -> execute(op, opt, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See anndata --help.");
            return 2;
        }
    }

    private static void execute(String op, Map<String,String> opt, Path stage, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        var conf = new LinkedHashMap<String,Object>(opt);
        oneOf(opt, "compression", Set.of("none","gzip","lzf"));
        oneOf(opt, "api", Set.of("modern","legacy"));
        oneOf(opt, "merge", MERGES);
        oneOf(opt, "uns-merge", MERGES);
        oneOf(opt, "pairwise", Set.of("true","false"));
        if ("legacy".equals(opt.get("api")) && (opt.containsKey("merge") || opt.containsKey("pairwise")))
            throw new IOException("Legacy AnnData.concatenate does not accept --merge or --pairwise. Select --api modern to use those options.");
        var pins = new LinkedHashMap<Path,AnalysisFileSupport.Pin>();
        var keys = new ArrayList<String>();
        var paths = new ArrayList<String>();
        if (op.equals("create-original")) {
            for (String field : List.of("matrix","obs")) {
                var input = AnalysisFileSupport.input(opt, field);
                pins.put(input.path(), input);
                conf.put(field, input.path().toString());
            }
            keys.add("matrix");
        } else if (op.equals("roundtrip-original")) {
            var input = AnalysisFileSupport.input(opt, "input");
            pins.put(input.path(), input);
            paths.add(input.path().toString());
            keys.add("input");
        } else {
            var selection = AnalysisFileSupport.input(opt, "inputs");
            pins.put(selection.path(), selection);
            var seen = new HashSet<String>();
            try (var table = AnalysisFileSupport.open(selection.path(), "key", "path")) {
                for (var row : table) {
                    String name = AnalysisFileSupport.field(row, "key"), location = AnalysisFileSupport.field(row, "path");
                    if (!seen.add(name)) throw new IOException("Duplicate input manifest key: " + name);
                    Path path = selection.path().getParent().resolve(location).normalize();
                    if (!pins.containsKey(path)) pins.put(path, AnalysisFileSupport.Pin.read(path));
                    keys.add(name);
                    paths.add(path.toString());
                }
            }
            if (keys.size() < 2) throw new IOException("Concatenation requires at least two H5AD inputs in manifest order.");
        }
        conf.put("keys", keys);
        conf.put("paths", paths);
        JsonObject summary = runWorker("/org/jlinalg/anndata/run.py", op, conf, stage, opt, manifest, warnings);
        var inputs = summary.getAsJsonArray("inputs");
        if (inputs.size() != keys.size()) throw new IOException("The returned input count differs from the requested roster.");
        for (int i = 0; i < keys.size(); i++)
            if (!inputs.get(i).getAsJsonObject().get("key").getAsString().equals(keys.get(i)))
                throw new IOException("The returned input order differs from the requested roster.");
        var hashes = new LinkedHashMap<String,String>();
        for (var pin : pins.values()) { pin.check(); hashes.put(pin.path().toString(), pin.sha256()); }
        manifest.put("source_sha256", hashes);
    }

    static JsonObject runWorker(String resource, String operation, Map<String,?> request, Path stage,
                                Map<String,String> opts, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var config = new LinkedHashMap<String,Object>(request);
        config.put("operation", operation);
        if (opts.containsKey("expected-version")) config.put("expected-version", opts.get("expected-version"));
        int seconds = FollowupSupport.integer(opts, "timeout", 3600, 1, Integer.MAX_VALUE);
        Path worker = stage.resolve("run.py"), job = stage.resolve("input.json"), log = stage.resolve("runtime.log");
        try (var source = AnnDataCli.class.getResourceAsStream(resource)) {
            if (source == null) throw new IOException("Restore the complete JAR containing the AnnData worker " + resource);
            Files.copy(source, worker);
        }
        Files.writeString(job, new Gson().toJson(config));
        try {
            launch(opts.getOrDefault("python", "python"), worker, job, stage, log, seconds);
        } finally {
            Files.deleteIfExists(job);
            Files.deleteIfExists(worker);
        }
        JsonObject summary;
        try (var reader = Files.newBufferedReader(stage.resolve("summary.json"))) {
            summary = JsonParser.parseReader(reader).getAsJsonObject();
        }
        String version = summary.get("version").getAsString();
        if (!operation.equals(summary.get("operation").getAsString()) || !summary.get("write_read_verified").getAsBoolean()
                || (opts.containsKey("expected-version") && !opts.get("expected-version").equals(version)))
            throw new IOException("AnnData execution receipt disagrees with the request.");
        Path output = stage.resolve("data.h5ad");
        if (!Files.isRegularFile(output) || Files.size(output) == 0) throw new IOException("AnnData returned no H5AD file.");
        summary.getAsJsonArray("warnings").forEach(w -> warnings.add(w.getAsString()));
        manifest.put("anndata_version", version);
        manifest.put("output", summary.getAsJsonObject("output"));
        manifest.put("data_h5ad_sha256", FollowupSupport.hash(output));
        return summary;
    }

    private static void oneOf(Map<String,String> opt, String key, Set<String> values) throws IOException {
        if (opt.containsKey(key) && !values.contains(opt.get(key)))
            throw new IOException("Unsupported --" + key + ". Choose one of " + new TreeSet<>(values));
    }

    private static void launch(String python, Path worker, Path config, Path stage, Path log, int seconds) throws Exception {
        var builder = new ProcessBuilder(FollowupSupport.executable(python), "-B", worker.toAbsolutePath().toString(),
                config.toAbsolutePath().toString(), stage.toAbsolutePath().toString()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONIOENCODING", "utf-8");
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Cannot start " + python + ". Supply --python from an installed AnnData environment."); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(seconds, TimeUnit.SECONDS)) throw new IOException("AnnData timed out. Check memory, input sizes and --timeout.");
            if (process.exitValue() != 0) {
                try (var tail = new RandomAccessFile(log.toFile(), "r")) {
                    byte[] bytes = new byte[(int)Math.min(8192, tail.length())];
                    tail.seek(tail.length() - bytes.length);
                    tail.readFully(bytes);
                    String detail = new String(bytes, StandardCharsets.UTF_8).strip();
                    if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                    throw new IOException("AnnData worker exited " + process.exitValue() + ". " + detail);
                }
            }
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }
}
