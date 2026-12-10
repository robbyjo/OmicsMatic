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

/** Runs the original liftOver GWAS Catalog example, preserving its complete S4 metadata. */
final class RTrackLiftCatalogCli {
    private RTrackLiftCatalogCli() {}
    private static final String SETUP = "Install liftOver 1.26.0, gwascat 2.34.0 and rtracklayer 1.62.0 "
            + "and select that Rscript with --rscript. See docs/literature/rtracklayer-liftover/README.md.";
    private static final String HELP = """
            liftover-r catalog-original --out NEW [--rscript PATH] [--r-library DIR]
                [--catalog-rds FILE] [--timeout-seconds 3600]
            Convert the liftOver 1.26.0 GWAS Catalog data(cur) snapshot from GRCh38 to hg19.
            Alternatively supply a trusted GRCh38 gwaswloc RDS. The package supplies the chain.
            catalog-hg19.rds retains the mapped object and metadata. counts.tsv retains unmapped inputs.
            ranges.tsv lists mapped coordinates and lost-snps.tsv records lost identifiers.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || (args.length==1 && Set.of("-h","help","--help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("catalog-rds","rscript","r-library","timeout-seconds","out"));
            return VariantScoreAnalysis.execute("liftover-r","catalog-original",opts,out,err,
                    (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See liftover-r catalog-original --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String exe=FollowupSupport.executable(opts.getOrDefault("rscript",System.getenv().getOrDefault("LIFTOVER_R_RSCRIPT","Rscript")));
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
        String input="";
        if (opts.containsKey("catalog-rds")) {
            Path file=Path.of(opts.get("catalog-rds")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply the trusted GRCh38 GWAS Catalog RDS at " + file);
            input=file.toString();
            manifest.put("catalog_input_sha256",FollowupSupport.hash(file));
        }
        Path driver=dir.resolve("run-catalog.R"), log=dir.getParent().resolve("original.log");
        try (var stream=RTrackLiftCatalogCli.class.getResourceAsStream("/org/jlinalg/cli/liftover-r/catalog.R")) {
            if (stream==null) throw new IOException("Missing packaged GWAS Catalog driver. Restore the distribution");
            Files.copy(stream,driver);
        }
        var process=new ProcessBuilder(exe,"--vanilla",driver.toString(),input)
                .directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        if (opts.containsKey("r-library")) {
            Path lib=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Missing --r-library. " + SETUP);
            process.environment().put("R_LIBS_USER",lib.toString());
        }
        Process child;
        try { child=process.start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not launch " + exe + ". " + SETUP); }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("GWAS Catalog mapping timed out. Inspect original.log and review --timeout-seconds");
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
            }
        }
        if (child.exitValue()!=0) {
            String reason;
            try (var lines=Files.lines(log)) {
                reason=lines.filter(l -> l.startsWith("GWAS Catalog:")).reduce((a,b)->b)
                        .orElse("Original R process exited " + child.exitValue());
            }
            if (child.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(reason + ". " + SETUP);
            throw new IOException(reason + ". Inspect original.log");
        }
        for (String file : List.of("catalog-hg19.rds","counts.tsv","ranges.tsv","lost-snps.tsv","summary.tsv","versions.tsv")) {
            if (!Files.isRegularFile(dir.resolve(file)) || Files.size(dir.resolve(file))==0)
                throw new IOException("Original workflow did not write " + file);
        }
        Files.delete(driver);
        Path notes=dir.resolve("source-warnings.txt");
        if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
        manifest.put("snapshot",input.isEmpty() ? "liftOver 1.26.0 data(cur)" : "user-supplied GRCh38 gwaswloc");
        manifest.put("chain_sha256","e3a42338508eee1fa55ab8d0f70054079a3e84ed8c41984ffbf87b5b584d0838");
        manifest.put("rscript",exe);
    }
}
