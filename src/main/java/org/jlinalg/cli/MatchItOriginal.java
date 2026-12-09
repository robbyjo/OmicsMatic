/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Executes the original MatchIt nearest-neighbour procedure in a configured R library. */
final class MatchItOriginal {
    private MatchItOriginal() {}
    private static final String INSTALL = "Install the selected MatchIt release with tools/literature/matchit/install_original.R, then supply --library DIR or --rscript PATH";
    private static final Set<String> OPTIONS = Set.of("data","id","treatment","covariates","ratio","discard",
            "calipers","std-caliper","order","rscript","library","out","timeout-seconds","release");
    private static final String HELP = """
            matchit original --data FILE.tsv --id ID --treatment COLUMN --covariates GC,length --out NEW
              [--ratio 1] [--discard none|control|treated|both] [--calipers GC=0.01,length=5]
              [--std-caliper true|false] [--order largest|smallest|data] [--rscript Rscript] [--library DIR]
              [--release 4.7.2|4.6.0|4.5.5] [--timeout-seconds 3600]
            Runs original nearest-neighbour ATT matching without replacement, using logit propensity scores.
            Supply complete numeric covariates, stable unit IDs and treatment coded 1 for focal units or 0 for controls.
            units.tsv includes unmatched and discarded units. pairs.tsv gives each selected control and its matching round.
            Check WARNINGS.md for missing prerequisites and upstream matching or model warnings.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("-h","--help","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("MatchIt", "original", options, out, err,
                    (dir, manifest, warnings) -> runR(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See matchit original --help.");
            return 2;
        }
    }

    private static void runR(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        Path input = Path.of(FollowupSupport.required(options,"data")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Missing --data table " + input);
        String id = FollowupSupport.required(options,"id");
        String treatment = FollowupSupport.required(options,"treatment");
        String covariates = FollowupSupport.required(options,"covariates");
        int ratio = FollowupSupport.integer(options,"ratio",1,1,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(options,"timeout-seconds",3600,1,604800);
        String discard = options.getOrDefault("discard","none");
        String order = options.getOrDefault("order","largest");
        String release = options.getOrDefault("release","4.7.2");
        if (!Set.of("4.7.2","4.6.0","4.5.5").contains(release)) throw new IOException("Unsupported --release");
        if (!Set.of("none","control","treated","both").contains(discard)) throw new IOException("Unknown --discard policy");
        if (!Set.of("largest","smallest","data").contains(order)) throw new IOException("Unknown --order policy");
        boolean standard = FollowupSupport.bool(options,"std-caliper",true);
        String rscript = options.getOrDefault("rscript","Rscript");
        if (rscript.contains("/") || rscript.contains("\\")) rscript = Path.of(rscript).toAbsolutePath().normalize().toString();
        String digest = FollowupSupport.hash(input);
        Path driver = dir.resolve("matchit-original.R");
        try (var src = MatchItOriginal.class.getResourceAsStream("/org/jlinalg/cli/matchit-original.R")) {
            if (src == null) throw new IOException("Missing packaged MatchIt R driver. Rebuild the executable");
            Files.copy(src,driver);
        }
        var command = List.of(rscript,"--vanilla",driver.toAbsolutePath().toString(),input.toString(),id,treatment,
                covariates,Integer.toString(ratio),discard,options.getOrDefault("calipers",""),Boolean.toString(standard),
                order,dir.toAbsolutePath().toString(),release);
        Path log = dir.resolve("original.log");
        var builder = new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        if (options.containsKey("library")) {
            Path library = Path.of(FollowupSupport.required(options,"library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(library)) throw new VariantScoreAnalysis.Unavailable("Missing R library. " + INSTALL);
            builder.environment().put("R_LIBS_USER",library.toString());
        }
        Process process;
        try { process = builder.start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not launch Rscript. " + INSTALL); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Timed out. Check the matching ratio and increase --timeout-seconds if needed");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue() != 0) {
            String detail = Files.readString(log).strip();
            if (detail.length()>1600) detail = detail.substring(detail.length()-1600);
            if (process.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + INSTALL);
            throw new IOException("Original MatchIt failed. " + detail);
        }
        if (!digest.equals(FollowupSupport.hash(input))) throw new IOException("The matching table changed during execution");
        for (String name : List.of("units.tsv","pairs.tsv","runtime.tsv")) {
            Path p = dir.resolve(name);
            if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("MatchIt omitted " + name);
        }
        Path notices = dir.resolve("matching-warnings.txt");
        warnings.addAll(Files.readAllLines(notices));
        Files.delete(notices);
        Files.delete(driver);
        manifest.put("input_sha256",digest);
        manifest.put("release",release);
        manifest.put("ratio",ratio);
        manifest.put("discard",discard);
        manifest.put("std_caliper",standard);
        manifest.put("order",order);
    }
}
