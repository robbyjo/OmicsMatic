/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.RandomAccessFile;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Invokes Allen's original hierarchical classifier and reconciles its results with query cells. */
final class MapMyCellsCli {
    private MapMyCellsCli() { }
    static final String VERSION = "1.5.5";
    static final String REVISION = "d79f2a5a0780170be392da3ba0e7d0eb86a36238";
    private static final Set<String> OPTIONS = Set.of("query","reference","markers","out","python","seed","normalization",
            "drop-level","bootstrap-iterations","bootstrap-factor","processors","runners-up","chunk-size","min-markers",
            "map-to-ensembl","gene-id-column","verbose-csv","timeout-seconds");
    private static final List<String> PRODUCTS = List.of("mapping.json","mapping.csv","query-audit.json","assignments.tsv",
            "level-summary.tsv","cell-id-digest.txt","runners-up.tsv");
    private static final String HELP = """
        mapmycells map --query QUERY.h5ad --reference PRECOMPUTED_STATS.h5 --markers MARKERS.json --out NEW_DIR
            [--python PYTHON] [--normalization raw|log2CPM] [--drop-level TAXONOMY_LEVEL] [--processors 4]
            [--seed 11235813] [--bootstrap-iterations 100] [--bootstrap-factor 0.5] [--chunk-size 10000]
            [--runners-up 5] [--min-markers 10] [--gene-id-column VAR_COLUMN] [--map-to-ensembl false]
            [--verbose-csv false] [--timeout-seconds SECONDS]
        mapmycells summarize --input MAPPING.json --out NEW_DIR
        Map uses a separate Python environment containing Allen cell_type_mapper v1.5.5.
        Supply the reference statistics and marker lookup for the same taxonomy. For Allen's CCN20230722
        Whole Mouse Brain procedure, add --drop-level CCN20230722_SUPT. The caller supplies the query H5AD X
        matrix in raw counts or log2(CPM+1). Gene identifiers default to var.index.
        Output contains the original mapping.json and mapping.csv, validated per-cell assignments,
        runners-up, summaries, a query identity audit and runtime.log. Use a fresh output directory.
        SKIP3 indicates an unavailable input or runtime. FAIL2 identifies invalid input or a failed assignment.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("summarize")) return MapMyCellsAssignments.run(args,out,err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        if (Arrays.equals(args,new String[]{"--version"})) { out.println("MapMyCells adapter for cell_type_mapper " + VERSION); return 0; }
        try {
            if (!args[0].equals("map")) throw new IllegalArgumentException("Choose map or summarize");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            for (String key : List.of("query","reference","markers","out")) FollowupSupport.required(opts,key);
            var config = configuration(opts);
            int timeout = opts.containsKey("timeout-seconds")
                    ? FollowupSupport.integer(opts,"timeout-seconds",0,1,Integer.MAX_VALUE) : 0;
            int[] status = {0};
            FollowupSupport.externalTransaction(opts,"mapmycells-map",(stage,manifest) -> {
                Path work = Files.createTempDirectory(stage,"mapper-");
                manifest.put("upstream_release",VERSION);
                manifest.put("upstream_commit",REVISION);
                try {
                    execute(opts,config,timeout,work,stage,manifest);
                    manifest.put("analysis_status","completed");
                } catch (IOException | IllegalArgumentException problem) {
                    boolean missing = problem instanceof NoSuchFileException || problem instanceof AccessDeniedException
                            || problem instanceof Unavailable;
                    status[0] = missing ? 3 : 2;
                    String action = missing ? "SKIP3. Supply readable inputs and a Python environment with Allen cell_type_mapper v1.5.5." :
                            "FAIL2. Check the query matrix, marker identifiers, reference taxonomy and runtime.log.";
                    String message = action + " " + problem.getMessage() + " Retry with a fresh output directory.";
                    for (String product : PRODUCTS) Files.deleteIfExists(stage.resolve(product));
                    manifest.put("analysis_status", missing ? "skipped" : "failed");
                    Files.writeString(stage.resolve("WARNINGS.md"),message + "\n");
                    err.println(message);
                } finally {
                    PredictDbTraining.remove(work);
                }
            });
            if (status[0] == 0) out.println("Wrote MapMyCells assignments to " + opts.get("out"));
            return status[0];
        } catch (InterruptedException failure) {
            Thread.currentThread().interrupt();
            err.println("FAIL2. MapMyCells was interrupted. Run again with a fresh output directory.");
            return 2;
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See mapmycells --help and choose a fresh output directory.");
            return 2;
        }
    }

    static Map<String,Object> configuration(Map<String,String> opts) {
        var config = new LinkedHashMap<String,Object>();
        var assignment = new LinkedHashMap<String,Object>();
        String norm = opts.getOrDefault("normalization","raw");
        if (!Set.of("raw","log2CPM").contains(norm)) throw new IllegalArgumentException("--normalization must be raw or log2CPM");
        double fraction = FollowupSupport.number(opts,"bootstrap-factor",0.5);
        if (fraction <= 0 || fraction > 1) throw new IllegalArgumentException("--bootstrap-factor must be in (0,1]");
        BigInteger seed = new BigInteger(opts.getOrDefault("seed","11235813"));
        if (seed.signum() < 0) throw new IllegalArgumentException("--seed must be nonnegative");
        assignment.put("normalization",norm);
        assignment.put("bootstrap_factor",fraction);
        assignment.put("rng_seed",seed);
        assignment.put("bootstrap_iteration",FollowupSupport.integer(opts,"bootstrap-iterations",100,1,Integer.MAX_VALUE));
        assignment.put("n_processors",FollowupSupport.integer(opts,"processors",4,1,Integer.MAX_VALUE));
        assignment.put("n_runners_up",FollowupSupport.integer(opts,"runners-up",5,0,Integer.MAX_VALUE));
        assignment.put("chunk_size",FollowupSupport.integer(opts,"chunk-size",10000,1,Integer.MAX_VALUE));
        assignment.put("min_markers",FollowupSupport.integer(opts,"min-markers",10,1,Integer.MAX_VALUE));
        config.put("type_assignment",assignment);
        if (opts.containsKey("drop-level")) config.put("drop_level",FollowupSupport.required(opts,"drop-level"));
        if (opts.containsKey("gene-id-column")) config.put("query_gene_id_col",FollowupSupport.required(opts,"gene-id-column"));
        config.put("map_to_ensembl",FollowupSupport.bool(opts,"map-to-ensembl",false));
        config.put("verbose_csv",FollowupSupport.bool(opts,"verbose-csv",false));
        config.put("cloud_safe",false);
        config.put("extended_result_path","mapping.json");
        config.put("csv_result_path","mapping.csv");
        return config;
    }

    private static void execute(Map<String,String> opts, Map<String,Object> config, int timeout, Path work,
                                Path stage, Map<String,Object> manifest) throws Exception {
        var inputs = new LinkedHashMap<String,Path>();
        var hashes = new LinkedHashMap<String,String>();
        for (String key : List.of("query","reference","markers")) {
            Path path = Path.of(opts.get(key)).toRealPath();
            if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new Unavailable("Cannot read --" + key + " " + path);
            inputs.put(key,path);
            hashes.put(key,FollowupSupport.hash(path));
        }
        manifest.put("input_sha256",hashes);
        config.put("query_path",inputs.get("query").toString());
        config.put("precomputed_stats",Map.of("path",inputs.get("reference").toString()));
        config.put("query_markers",Map.of("serialized_lookup",inputs.get("markers").toString()));
        config.put("tmp_dir",Files.createDirectory(work.resolve("tmp")).toString());
        NextflowFiles.writeJson(work.resolve("request.json"),config);
        Path script = work.resolve("driver.py");
        try (var source = MapMyCellsCli.class.getResourceAsStream("/org/jlinalg/omics/mapmycells/driver.py")) {
            if (source == null) throw new IOException("Missing packaged MapMyCells driver");
            Files.copy(source,script);
        }
        manifest.put("driver_sha256",FollowupSupport.hash(script));
        Path log = stage.resolve("runtime.log");
        String python = FollowupSupport.executable(opts.getOrDefault("python", System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        manifest.put("python_executable",python);
        int code = invoke(python,work,log,timeout);
        manifest.put("runtime_exit_code",code);
        if (code == 3) throw new Unavailable(tail(log));
        if (code != 0) throw new IOException("Allen mapper exited " + code + ". " + upstreamProblem(work,log));
        for (String name : List.of("mapping.json","mapping.csv","query-audit.json")) requireProduct(work,name);
        int n = MapMyCellsAssignments.write(work.resolve("mapping.json"),work);
        Map<?,?> audit = NextflowFiles.object(NextflowFiles.json(work.resolve("query-audit.json"),4*1024*1024));
        Object expected = audit.get("cell_ids_sha256");
        String actual = Files.readString(work.resolve("cell-id-digest.txt")).strip();
        if (!(expected instanceof String digest) || !digest.matches("[a-f0-9]{64}") || !digest.equals(actual)
                || !Integer.toString(n).equals(String.valueOf(audit.get("query_cells")))
                || !Integer.toString(n).equals(String.valueOf(audit.get("csv_cells")))) {
            throw new IOException("Extended JSON, original CSV and query H5AD cell identities differ");
        }
        for (String key : inputs.keySet()) {
            if (!hashes.get(key).equals(FollowupSupport.hash(inputs.get(key)))) throw new IOException("Input changed during mapping: --" + key);
        }
        for (String name : PRODUCTS) requireProduct(work,name);
        for (String name : PRODUCTS) Files.move(work.resolve(name),stage.resolve(name));
        manifest.put("mapped_cells",n);
        manifest.put("packages",audit.get("packages"));
    }

    private static void requireProduct(Path work,String name) throws IOException {
        Path file = work.resolve(name);
        if (!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS) || Files.size(file)==0) throw new IOException("Missing or empty " + name);
    }

    private static int invoke(String python,Path work,Path log,int timeout) throws IOException,InterruptedException {
        var builder = new ProcessBuilder(python,"-B","driver.py","request.json").directory(work.toFile())
                .redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("MPLBACKEND","Agg");
        builder.environment().put("MPLCONFIGDIR",work.resolve("matplotlib").toString());
        Process child;
        try { child = builder.start(); }
        catch (IOException failure) { throw new Unavailable("Cannot start " + python + ": " + failure.getMessage()); }
        var owned = new HashMap<Long,ProcessHandle>();
        long start = System.nanoTime();
        try {
            child.getOutputStream().close();
            while (!child.waitFor(1,TimeUnit.SECONDS)) {
                OwnedProcesses.descendants(child).forEach(p -> owned.put(p.pid(),p));
                if (timeout > 0 && TimeUnit.NANOSECONDS.toSeconds(System.nanoTime()-start) >= timeout)
                    throw new IOException("MapMyCells exceeded --timeout-seconds " + timeout);
            }
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(p -> owned.put(p.pid(),p));
                child.destroyForcibly().onExit().join();
            }
            for (ProcessHandle p : owned.values()) {
                if (p.isAlive()) p.destroyForcibly();
            }
        }
    }

    static String upstreamProblem(Path work, Path log) throws IOException {
        Path error = work.resolve("upstream-error.json");
        if (Files.isRegularFile(error,LinkOption.NOFOLLOW_LINKS)) {
            Map<?,?> detail = NextflowFiles.object(NextflowFiles.json(error,64*1024));
            String kind = NextflowFiles.text(detail.get("type"));
            String message = NextflowFiles.text(detail.get("message"));
            return message.isBlank() ? kind : kind + ": " + message;
        }
        return tail(log);
    }

    private static String tail(Path log) throws IOException {
        try (var f = new RandomAccessFile(log.toFile(),"r")) {
            byte[] buf = new byte[(int)Math.min(f.length(),4096)];
            f.seek(f.length()-buf.length);
            f.readFully(buf);
            return new String(buf,StandardCharsets.UTF_8).lines().filter(s -> !s.isBlank()).reduce((a,b)->b).orElse("See runtime.log.");
        }
    }
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }
}
