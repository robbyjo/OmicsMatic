/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class AshrOriginal {
    private AshrOriginal() {}
    static final Set<String> OPTIONS = Set.of("input","out","rscript","r-library","timeout-seconds","mixcompdist",
            "method","pointmass","prior","optmethod","nullweight","mixsd","gridmult","mode","df","ci-level",
            "ci-lfsr","posterior-weights","prior-file","fix-g");

    static void run(Map<String,String> opts, Path stage, Map<String,Object> details, List<String> warnings) throws Exception {
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path input = regular(FollowupSupport.required(opts,"input"));
        Path prior = opts.containsKey("prior-file") ? regular(opts.get("prior-file")) : null;
        boolean weights = FollowupSupport.bool(opts,"posterior-weights",false);
        if (opts.containsKey("fix-g") && prior == null) throw new IOException("--fix-g requires --prior-file");
        if (prior != null) {
            FollowupSupport.bool(opts,"fix-g",true);
            if (opts.containsKey("mode") || opts.containsKey("mixsd") || opts.containsKey("gridmult"))
                throw new IOException("The supplied prior defines the component grid and mode. Remove --mode, --mixsd and --gridmult when using --prior-file");
            details.put("prior_sha256",FollowupSupport.hash(prior));
        }
        if (opts.containsKey("ci-lfsr") && !opts.containsKey("ci-level")) throw new IOException("--ci-lfsr requires --ci-level");
        if (opts.containsKey("method") && (opts.containsKey("pointmass") || opts.containsKey("prior")))
            throw new IOException("ashr accepts either --method or explicit --pointmass and --prior");
        if (opts.containsKey("pointmass")) FollowupSupport.bool(opts,"pointmass",true);
        String executable = FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
        Path lib = library(opts);
        Path driver = stage.resolve("ashr.R");
        try (var embedded = AshrOriginal.class.getResourceAsStream("/org/jlinalg/ashr/run.R")) {
            if (embedded == null) throw new IOException("Missing embedded ashr R entrypoint. Rebuild the CLI");
            Files.copy(embedded,driver);
        }
        try {
            var cmd = new ArrayList<>(List.of(executable,"--vanilla","ashr.R","input",input.toString()));
            if (prior != null) { cmd.add("prior-file"); cmd.add(prior.toString()); }
            var local = Set.of("rscript","r-library","timeout-seconds","input","prior-file","out");
            opts.forEach((key,value) -> { if (!local.contains(key)) { cmd.add(key); cmd.add(value); } });
            details.put("command",cmd);
            details.put("expected_release","2.2-63");
            details.put("r_entrypoint_sha256",FollowupSupport.hash(driver));
            var builder = new ProcessBuilder(cmd).directory(stage.toFile()).redirectErrorStream(true)
                    .redirectOutput(stage.resolve("runtime.log").toFile());
            if (lib != null) builder.environment().put("R_LIBS_USER",lib.toString());
            int code = execute(builder,timeout);
            details.put("r_exit",code);
            if (Files.isRegularFile(stage.resolve("upstream-warnings.txt")))
                warnings.addAll(Files.readAllLines(stage.resolve("upstream-warnings.txt")));
            if (code != 0) {
                String reason = Files.isRegularFile(stage.resolve("source-error.txt"))
                        ? Files.readString(stage.resolve("source-error.txt")).strip() : "Inspect runtime.log";
                if (code == 3) throw new NoSuchFileException(reason);
                throw new IOException("Original ashr exited " + code + ". " + reason);
            }
            var expected = new ArrayList<>(List.of("original/fit.rds","results.tsv","prior.tsv","fit-summary.tsv","runtime-versions.txt"));
            if (weights) expected.add("posterior-weights.tsv");
            if (opts.containsKey("ci-level")) expected.add("credible-intervals.tsv");
            for (String name : expected) {
                if (!Files.isRegularFile(stage.resolve(name)) || Files.size(stage.resolve(name)) == 0)
                    throw new IOException("Original ashr did not return " + name);
            }
            AshrOriginalResults.check(input,stage,weights,opts.containsKey("ci-level"),details,warnings);
        } finally { Files.deleteIfExists(driver); }
    }

    private static Path regular(String value) throws IOException {
        Path p = Path.of(value).toAbsolutePath().normalize();
        if (!Files.exists(p)) throw new NoSuchFileException(p.toString());
        if (!Files.isRegularFile(p) || Files.size(p) == 0) throw new IOException("Expected a nonempty file at " + p);
        return p;
    }
    private static Path library(Map<String,String> opts) throws IOException {
        if (opts.containsKey("r-library")) {
            Path p = Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(p)) throw new NoSuchFileException("R library " + p);
            return p;
        }
        if (System.getenv("R_LIBS_USER") != null) return null;
        Path base = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic");
        for (Path p : List.of(base.resolve("ashr/2.2-63/Rlib"),base.resolve("cause/1.2.0/library")))
            if (Files.isDirectory(p.resolve("ashr"))) return p;
        return null;
    }
    private static int execute(ProcessBuilder builder,int timeout) throws Exception {
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new NoSuchFileException("Cannot launch Rscript. Install R or specify --rscript (" + e.getMessage() + ")"); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original ashr exceeded --timeout-seconds=" + timeout);
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                var children = OwnedProcesses.descendants(process).toList();
                children.forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
                for (var child : children) if (child.isAlive()) child.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }
}
