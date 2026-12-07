/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class AllelicSeriesOriginal {
    private AllelicSeriesOriginal() {}
    static final Set<String> RELEASES = Set.of("0.1.1.2","0.1.1.5");
    private static final Set<String> COMMON = Set.of("r-library","rscript","seed","timeout-seconds","release","out");
    private static final Set<String> FILES = Set.of("input","ld","annotations","genotypes","phenotypes","covariates");

    static Set<String> options(String operation) throws IOException {
        var fields = new HashSet<>(COMMON);
        switch (operation) {
            case "original-summary" -> fields.addAll(Set.of("input","ld","weights","pval-weights","lambda","eps"));
            case "original-genotype","original-sumstats" -> {
                fields.addAll(Set.of("annotations","genotypes","phenotypes","covariates","binary","add-intercept"));
                if (operation.equals("original-genotype"))
                    fields.addAll(Set.of("weights","pval-weights","apply-int","score-test","min-mac","ptv-anno","include-skato-all","include-skato-ptv","omni-only"));
            }
            default -> throw new IOException("Unknown AllelicSeries operation "+operation);
        }
        return fields;
    }

    static void run(String operation,Map<String,String> opts,Path dir,Map<String,Object> detail,List<String> notes) throws Exception {
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        if (opts.containsKey("release") && !RELEASES.contains(opts.get("release")))
            throw new IOException("Supported original releases are 0.1.1.2 and 0.1.1.5");
        if (opts.containsKey("seed")) FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE);
        for (String key : List.of("binary","add-intercept","apply-int","score-test","include-skato-all","include-skato-ptv","omni-only"))
            if (opts.containsKey(key)) FollowupSupport.bool(opts,key,false);
        for (String key : operation.equals("original-summary") ? List.of("input") : List.of("annotations","genotypes","phenotypes"))
            FollowupSupport.required(opts,key);
        var cmd = new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),"--vanilla","run.R","operation",operation));
        var inputHashes = new LinkedHashMap<String,String>();
        for (var item : opts.entrySet()) {
            String key = item.getKey();
            if (Set.of("out","rscript","r-library","timeout-seconds").contains(key)) continue;
            String value = item.getValue();
            if (FILES.contains(key)) {
                Path path = Path.of(value).toAbsolutePath().normalize();
                if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
                if (!Files.isRegularFile(path) || Files.size(path)==0) throw new IOException("Expected a nonempty file for --"+key);
                inputHashes.put(key,FollowupSupport.hash(path));
                value=path.toString();
            }
            cmd.add(key);
            cmd.add(value);
        }
        detail.put("input_sha256",inputHashes);
        Path library = library(opts);
        Path script = dir.resolve("run.R");
        try (var embedded = AllelicSeriesOriginal.class.getResourceAsStream("/org/jlinalg/allelicseries/run.R")) {
            if (embedded == null) throw new IOException("Missing packaged AllelicSeries R entrypoint");
            Files.copy(embedded,script);
        }
        try {
            detail.put("entrypoint_sha256",FollowupSupport.hash(script));
            detail.put("command",cmd);
            var builder = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true)
                    .redirectOutput(dir.resolve("runtime.log").toFile());
            if (library != null) builder.environment().put("R_LIBS_USER",library.toString());
            int code = execute(builder,timeout);
            detail.put("r_exit",code);
            Path warnings = dir.resolve("upstream-warnings.txt");
            if (Files.isRegularFile(warnings)) notes.addAll(Files.readAllLines(warnings));
            if (code != 0) {
                Path failure = dir.resolve("source-error.txt");
                String reason = Files.isRegularFile(failure) ? Files.readString(failure).strip() : "Inspect runtime.log";
                if (code == 3) throw new NoSuchFileException(reason);
                throw new IOException("Original AllelicSeries exited "+code+". "+reason);
            }
            AllelicSeriesOriginalResults.check(operation,opts,dir,detail,notes);
        } finally { Files.deleteIfExists(script); }
    }

    private static Path library(Map<String,String> opts) throws IOException {
        if (opts.containsKey("r-library")) {
            Path p = Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(p)) throw new NoSuchFileException("R library "+p);
            return p;
        }
        if (System.getenv("R_LIBS_USER") != null) return null;
        Path root = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","allelicseries");
        var releases = opts.containsKey("release") ? List.of(opts.get("release")) : List.of("0.1.1.2","0.1.1.5");
        for (String version : releases) {
            Path lib = root.resolve(version).resolve("library");
            if (Files.isDirectory(lib.resolve("AllelicSeries"))) return lib;
        }
        return null;
    }

    private static int execute(ProcessBuilder builder,int timeout) throws Exception {
        Process p;
        try { p=builder.start(); }
        catch (IOException e) { throw new NoSuchFileException("Cannot launch Rscript. Install R or set --rscript ("+e.getMessage()+")"); }
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("AllelicSeries exceeded --timeout-seconds="+timeout);
            return p.exitValue();
        } finally {
            if (p.isAlive()) {
                var children=OwnedProcesses.descendants(p).toList();
                children.forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
                for (var c : children) if (c.isAlive()) c.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }
}
