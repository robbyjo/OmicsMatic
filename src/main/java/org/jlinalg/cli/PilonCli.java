/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Locale;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Runs a single polishing round with the official Broad Pilon release. */
final class PilonCli {
    static final String SHA256 = "ff738f3bbb964237f6b2cf69243ebf9a21cb7f4edf10bbdcc66fa4ebaad5d13d";
    static final String HELP = """
            pilon polish-original --assembly draft.fa[.gz] --frags current.bam --out NEW
              [--bam auto.bam] [--jumps mate-pair.bam] [--unpaired reads.bam]
              [--libraries FILE.tsv] [--fix all|bases|snps,indels,gaps,local]
              [--changes true|false] [--threads N] [--heap-mb N] [--timeout-seconds N]
              [--aligned-assembly-sha256 HEX] [--jar pilon-1.22.jar]
            Supply coordinate-sorted BAMs indexed with BAI and mapped to this exact assembly.
            A library TSV has type and bam columns. Paths are relative to the TSV.
            --bam lets Pilon infer the library type. Omitting --fix keeps its original default.
            Outputs pilon.fasta and, by default, pilon.changes. Each call runs one round.
            Remap reads to the latest pilon.fasta and build a new index for each following round.
            Install the Broad Pilon 1.22 JAR and set PILON_JAR or --jar.
            See docs/literature/pilon/ORIGINAL.md. Exit 3 skips unavailable inputs or runtime.
            """;
    private static final Set<String> OPTIONS = Set.of("assembly","bam","frags","jumps","unpaired","libraries",
            "fix","changes","threads","heap-mb","timeout-seconds","jar","aligned-assembly-sha256","out");
    private static final Set<String> FIXES = Set.of("all","bases","snps","indels","gaps","local");
    private PilonCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("-h","--help","help").contains(args[0])) {
            out.print(HELP); out.print(PilonChanges.HELP); return 0;
        }
        if (args[0].equals("changes")) return PilonChanges.run(args,out,err);
        if (!args[0].equals("polish-original")) {
            err.println("FAIL2. Choose polish-original or changes. See pilon --help."); return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("pilon","polish-original",opts,out,err,
                    (work,manifest,warnings) -> polish(opts,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pilon --help."); return 2;
        }
    }

    static void checkFix(String fix) throws IOException {
        if (fix == null) return;
        Set<String> selected = new HashSet<>();
        for (String token : fix.split(",",-1)) {
            if (!FIXES.contains(token) || !selected.add(token))
                throw new IOException("Choose --fix all, bases, or comma-separated snps,indels,gaps,local");
        }
    }

    private static Path runtime(Map<String,String> opts) throws IOException {
        String defaultPath = Path.of(System.getProperty("user.home"),".local","share","omicsmatic","pilon","1.22","pilon-1.22.jar").toString();
        Path jar = PilonInputs.file(opts.getOrDefault("jar",System.getenv().getOrDefault("PILON_JAR",defaultPath)),
                "official Broad Pilon 1.22 JAR; set --jar or PILON_JAR");
        if (!FollowupSupport.hash(jar).equals(SHA256))
            throw new VariantScoreAnalysis.Unavailable("The JAR differs from the official Pilon 1.22 release. Restore pilon-1.22.jar and supply --jar");
        return jar;
    }

    private static int execute(List<String> cmd, Path dir, Path log, int timeout) throws Exception {
        Process proc = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            proc.getOutputStream().close();
            if (!proc.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("Pilon exceeded --timeout-seconds. Inspect upstream.log and allocate time or memory for this assembly");
            return proc.exitValue();
        } finally {
            if (proc.isAlive()) {
                proc.descendants().forEach(ProcessHandle::destroyForcibly);
                proc.destroyForcibly();
                proc.waitFor();
            }
        }
    }

    private static void polish(Map<String,String> opts, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        checkFix(opts.get("fix"));
        int threads = FollowupSupport.integer(opts,"threads",1,1,256);
        int heap = FollowupSupport.integer(opts,"heap-mb",4096,128,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        boolean changes = FollowupSupport.bool(opts,"changes",true);
        Path source = PilonInputs.file(FollowupSupport.required(opts,"assembly"),"input assembly FASTA");
        List<PilonInputs.Library> libraries = PilonInputs.libraries(opts);
        Path jar = runtime(opts);
        String previous = opts.get("aligned-assembly-sha256");
        String assemblyHash = FollowupSupport.hash(source);
        if (previous != null && !assemblyHash.equalsIgnoreCase(previous))
            throw new IOException("The supplied aligned-assembly SHA-256 differs. Remap reads to this exact assembly");
        var contigs = PilonInputs.fasta(source);
        var audits = new ArrayList<Map<String,Object>>();
        for (var lib : libraries) audits.add(PilonInputs.audit(lib,contigs,warnings));
        manifest.put("assembly_sha256",assemblyHash);
        manifest.put("alignment_libraries",audits);
        manifest.put("original_jar_sha256",SHA256);
        manifest.put("original_version","1.22");
        String java = Path.of(System.getProperty("java.home"),"bin",System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java").toString();
        Path transcript = work.getParent().resolve("runtime.log");
        int probe = execute(List.of(java,"-jar",jar.toString(),"--version"),work,transcript,Math.min(timeout,60));
        if (probe != 0 || !Files.readString(transcript).contains("Pilon version 1.22 "))
            throw new VariantScoreAnalysis.Unavailable("Cannot run the original Pilon 1.22 JAR. Inspect runtime.log and check the JVM");
        Path input = source;
        if (source.toString().endsWith(".gz")) {
            input = work.resolve("input-assembly.tmp.fasta");
            try (var stream = new GZIPInputStream(Files.newInputStream(source))) { Files.copy(stream,input); }
        }
        var cmd = new ArrayList<>(List.of(java,"-Xmx"+heap+"m","-jar",jar.toString(),"--genome",input.toString(),
                "--output","pilon","--outdir",work.toString()));
        for (var lib : libraries) cmd.addAll(List.of("--"+lib.type(),lib.bam().toString()));
        if (opts.containsKey("threads")) cmd.addAll(List.of("--threads",Integer.toString(threads)));
        if (opts.containsKey("fix")) cmd.addAll(List.of("--fix",opts.get("fix")));
        if (changes) cmd.add("--changes");
        manifest.put("upstream_arguments",cmd);
        Path log = work.getParent().resolve("upstream.log");
        int status;
        try { status = execute(cmd,work,log,timeout); }
        finally { if (!source.equals(input)) Files.deleteIfExists(input); }
        try (var lines = Files.lines(log)) {
            lines.filter(l -> l.toUpperCase(Locale.ROOT).contains("WARNING")).limit(30).forEach(warnings::add);
        }
        if (status != 0) throw new IOException("Pilon exited " + status + ". Inspect upstream.log for alignment or JVM memory errors and retry with matching inputs");
        Path polished = work.resolve("pilon.fasta");
        if (!Files.isRegularFile(polished) || Files.size(polished) == 0) throw new IOException("Pilon returned without writing the requested polished FASTA");
        var reportContigs = MetaBatOriginalFiles.fasta(polished);
        var expected = new HashSet<String>();
        for (String id : contigs.keySet()) expected.add(PilonFastaCheck.pilonName(id));
        if (!reportContigs.keySet().containsAll(expected)) throw new IOException("The original output omitted or renamed an expected polished scaffold");
        for (String id : reportContigs.keySet()) {
            if (!expected.contains(id) && !id.matches("pilon_novel_\\d+")) throw new IOException("Unexpected original output scaffold " + id);
        }
        manifest.put("input_contigs",contigs.size());
        manifest.put("polished_contigs",reportContigs.size());
        manifest.put("polished_sha256",FollowupSupport.hash(polished));
        if (changes) {
            Path ledger=work.resolve("pilon.changes");
            if (!Files.isRegularFile(ledger)) throw new IOException("Pilon returned without writing the requested changes ledger");
            checkLedger(ledger,source,polished,work,manifest,warnings);
        }
    }

    static void checkLedger(Path ledger, Path source, Path polished, Path work, Map<String,Object> manifest,
                            List<String> warnings) throws IOException {
        Path differences = work.resolve("unreported-differences.tsv");
        var audit = PilonChanges.auditOriginal(ledger, source, polished, differences);
        int events = audit.verifiedEvents();
        manifest.put("changes_verified", events);
        manifest.put("unreported_base_differences", audit.unreportedBases());
        if (audit.unreportedBases() > 0) {
            warnings.add("The original Pilon 1.22 FASTA differs from its changes ledger at "
                    + audit.unreportedBases() + " additional bases in otherwise unchanged spans. "
                    + "Inspect unreported-differences.tsv for draft and polished coordinates and bases. "
                    + "Use the stock pilon.fasta for the next remapping round. pilon.changes contains only upstream-reported edits.");
        }
        manifest.put("changes_sha256",FollowupSupport.hash(ledger));
        if (events==0) warnings.add("Pilon reported zero edits. The verified output FASTA is retained for this round.");
    }
}
