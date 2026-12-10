/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the authenticated MosCoverY v1 R normalization or its cohort notebook expressions. */
final class MoscoverOriginalCli {
    static final String HELP = """
            moscovery normalize-original --regions FILE --groups FILE --id ID --out NEW
            moscovery estimate-original --scores FILE --out NEW
              [--source-dir DIR] [--rscript PATH] [--r-library DIR] [--timeout-seconds 14400]
            Regions are four-column mosdepth median-depth BED; groups are matching five-column BED.
            Normalization returns score.tsv (id,chrY_norm) and the original headerless normYcov.N.txt.
            The cohort input is a TSV with id and chrY_norm. estimates.tsv distinguishes the literal Rmd
            mLOY_CF_script from mLOY_CF_equation; cohort.tsv records the rescaling and threshold.
            See settings.tsv, original.log, WARNINGS.md and docs/literature/moscovery/ORIGINAL.md.
            """;
    private static final String SETUP = "Run tools/literature/moscovery/runtime_install.py, then supply --source-dir "
            + "and --rscript or set MOSCOVERY_SOURCE_DIR and MOSCOVERY_RSCRIPT. Normalization needs R package dplyr.";
    private static final String NORMALIZE = "normalize-original";
    private static final String ESTIMATE = "estimate-original";
    private MoscoverOriginalCli() {}

    static int run(String operation, String[] args, PrintStream out, PrintStream err) {
        if (!Set.of(NORMALIZE,ESTIMATE).contains(operation)) { err.println("Unknown MosCoverY operation: "+operation); return 2; }
        if (args.length==0 || args.length==1 && Set.of("--help","help","-h").contains(args[0])) { out.print(HELP); return 0; }
        var allowed=new java.util.HashSet<>(Set.of("source-dir","rscript","r-library","out","timeout-seconds"));
        allowed.addAll(operation.equals(NORMALIZE) ? List.of("regions","groups","id") : List.of("scores"));
        try {
            var opts=FollowupSupport.options(args,allowed);
            return VariantScoreAnalysis.execute("moscovery",operation,opts,out,err,
                    (work,manifest,warnings)->execute(operation,opts,work,manifest,warnings));
        } catch (RuntimeException ex) { err.println("FAIL2. "+ex.getMessage()+". See moscovery "+operation+" --help."); return 2; }
    }

    private static Path file(Map<String,String> opts, String key, Map<String,Object> manifest) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new IOException("Missing --"+key+" file "+path);
        manifest.put(key+"_sha256",FollowupSupport.hash(path));
        return path;
    }

    private static void execute(String op, Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        boolean normalize=op.equals(NORMALIZE);
        Path input=file(opts,normalize?"regions":"scores",manifest);
        Path groups=normalize?file(opts,"groups",manifest):null;
        String id=normalize?FollowupSupport.required(opts,"id"):"";
        if (id.chars().anyMatch(Character::isISOControl)) throw new IOException("Use a single-line --id without control characters");
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",14400,1,604800);
        String sourceDir=opts.getOrDefault("source-dir",System.getenv("MOSCOVERY_SOURCE_DIR"));
        String name=normalize?"4_NormalizeByGCcontentGroups.R":"6_mLOY_analysis.Rmd";
        String hash=normalize?"b252d2ef8637c6fba601bb10c3e131571134916af2c1cc246900d3c6481c1721"
                :"b4c39f8a33b3c3e8c5fe575c9f168ad1d70ff18c8defce8473a673c997808d91";
        if (sourceDir==null) throw new VariantScoreAnalysis.Unavailable("Missing original MosCoverY source. "+SETUP);
        Path source=Path.of(sourceDir).toAbsolutePath().resolve("scripts").resolve(name);
        if (!Files.isRegularFile(source)) throw new VariantScoreAnalysis.Unavailable("Missing original "+name+". "+SETUP);
        String r=FollowupSupport.executable(opts.getOrDefault("rscript",System.getenv().getOrDefault("MOSCOVERY_RSCRIPT","Rscript")));
        Path stage=Files.createTempDirectory(work,".moscovery-"), log=work.getParent().resolve("original.log");
        try {
            Path localSource=Files.copy(source,stage.resolve(name));
            if (!FollowupSupport.hash(localSource).equals(hash))
                throw new VariantScoreAnalysis.Unavailable("Original v1 checksum mismatch for "+name+". "+SETUP);
            manifest.put("upstream_commit","9244f6760b0a3200ad45389a65798217a05a49dc");
            manifest.put("upstream_source_sha256",hash);
            Path driver=stage.resolve("original.R");
            try (var in=MoscoverOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/moscovery/original.R")) {
                if (in==null) throw new IOException("Missing packaged R driver. Restore the application JAR");
                Files.copy(in,driver);
            }
            String eid="1";
            if (normalize) {
                try {
                    int parsed=Integer.parseInt(id);
                    if (parsed!=Integer.MIN_VALUE) eid=Integer.toString(parsed); // R uses this value for NA_integer_.
                }
                catch (NumberFormatException ignored) { /* The released filename parser accepts only 32-bit integer labels. */ }
                manifest.put("id",id);
                manifest.put("source_eid",eid);
                Path staged=stage.resolve(eid+".regions.bed.gz");
                // gzfile() transparently reads plain and gzip/BGZF data. Preserve the exact input bytes.
                try { Files.createLink(staged,input); }
                catch (IOException | UnsupportedOperationException ex) { Files.copy(input,staged); }
            }
            var cmd=List.of(r,"--vanilla",driver.toString(),op,localSource.toString(),input.toString(),
                    groups==null?"":groups.toString(),id,eid,work.toAbsolutePath().toString());
            var pb=new ProcessBuilder(cmd).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            if (opts.containsKey("r-library")) {
                Path lib=Path.of(opts.get("r-library")).toAbsolutePath();
                if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("R library directory is unavailable. "+SETUP);
                pb.environment().put("R_LIBS_USER",lib.toString());
            }
            Process proc;
            try { proc=pb.start(); }
            catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not start Rscript. "+SETUP); }
            try {
                proc.getOutputStream().close();
                if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("MosCoverY timed out. Inspect original.log or raise --timeout-seconds");
            } finally {
                if (proc.isAlive()) { OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly(); }
            }
            if (proc.exitValue()!=0) {
                String detail;
                try (var lines=Files.lines(log)) {
                    detail=lines.filter(s->s.startsWith("MosCoverY ")).reduce((a,b)->b).orElse("Original R process exited "+proc.exitValue());
                }
                if (proc.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail+". "+SETUP);
                throw new IOException(detail+". Inspect original.log and the supplied coverage or cohort inputs");
            }
            var outputs=new ArrayList<>(List.of("settings.tsv"));
            outputs.addAll(normalize?List.of("score.tsv","normYcov."+eid+".txt"):List.of("estimates.tsv","cohort.tsv"));
            for (String output : outputs) if (!Files.isRegularFile(work.resolve(output)) || Files.size(work.resolve(output))==0)
                throw new IOException("Missing original MosCoverY output "+output);
            if (Files.isRegularFile(work.resolve("source-warnings.txt")))
                warnings.addAll(Files.readAllLines(work.resolve("source-warnings.txt")));
        } finally { FollowupSupport.removeTree(stage); }
    }
}
