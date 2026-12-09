/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Adapter to the source-pinned original mitochondrial ancient-DNA mixture estimator. */
final class ContamMixOriginal {
    private ContamMixOriginal() {}
    static final String HELP = """
            contammix original (--bam MITO.sam|MITO.bam --alignment ALIGNED.fa | --mn counts.mn) --out NEW
              [--revision 1.0-11|1.0-10] [--runtime DIR] [--consensus FASTA_ID] [--contig MITO_NAME]
              [--min-mapq 30] [--min-baseq 30] [--trim-bases 0] [--transversions-only false]
              [--iterations 50000] [--chains 3] [--alpha 0.1] [--seed 1] [--threads 1]
              [--figure false] [--timeout-seconds 0]
            Supply reads aligned to the same mitochondrial consensus represented in the aligned
            FASTA panel. A whole-genome header is accepted. Use --contig to select the mitochondrial
            reads if the file contains several mapped contigs. A coordinate system must match even
            when --consensus names the same sequence under another identifier.
            Restore with sh tools/literature/contammix/install_runtime.sh REVISION NEW_DIRECTORY
            and pass --runtime NEW_DIRECTORY or set OMICSMATIC_CONTAMMIX_RUNTIME. The installer
            uses the active Linux R/Rscript, R headers, C++ compiler, coda, getopt, and Perl.
            summary.tsv includes authentic and contamination fractions; trace.tsv records all
            chains. Inspect WARNINGS.md and the chain traces before interpreting the estimates.
            """;
    private static final String RESTORE = "Install with sh tools/literature/contammix/install_runtime.sh REVISION NEW_DIRECTORY and pass --runtime NEW_DIRECTORY";
    private static final Map<String,String> COMMITS = Map.of(
            "1.0-10", "1aaa48d26d3b8382b72c856091f7da4292e04c0f",
            "1.0-11", "46c2b9c9fa82c2507f2b084f0b37d862a0825f4b");
    private static final Set<String> COUNT_OPTIONS = Set.of("alignment", "consensus", "contig", "min-mapq",
            "min-baseq", "trim-bases", "transversions-only");
    private static final Set<String> OPTIONS = Set.of("alignment", "consensus", "contig", "min-mapq",
            "min-baseq", "trim-bases", "transversions-only", "out", "revision", "runtime", "bam", "mn",
            "iterations", "chains", "alpha", "seed", "threads", "figure", "timeout-seconds");
    private static final String PACKAGE = "library/contamMix/";
    private static final Set<String> CHECK_FILES = Set.of("DESCRIPTION", "libs/contamMix.so", "R/contamMix.rdb",
            "R/contamMix.rdx", "exec/sam2mn.pl", "exec/estimate.R");
    private static final String PERL_DIGEST = "2c784c4d15dc195793638d5e8988b1b1b6e5788257de03d3809e8dcd2bc1eb13";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("contamMix", "original", o, out, err,
                    (dir, manifest, warnings) -> execute(o, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See contammix original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        boolean fromBam = o.containsKey("bam");
        if (fromBam == o.containsKey("mn") || fromBam != o.containsKey("alignment"))
            throw new IOException("Supply either --bam with --alignment or one --mn file");
        if (!fromBam && !Collections.disjoint(COUNT_OPTIONS, o.keySet()))
            throw new IOException("Alignment, consensus and read filtering options apply only to --bam");
        String revision = o.getOrDefault("revision", "1.0-11");
        if (!COMMITS.containsKey(revision)) throw new IOException("Use --revision 1.0-10 or 1.0-11");
        int iterations = FollowupSupport.integer(o, "iterations", 50000, 4, Integer.MAX_VALUE);
        int chains = FollowupSupport.integer(o, "chains", 3, 1, Integer.MAX_VALUE);
        int threads = FollowupSupport.integer(o, "threads", 1, 1, Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(o, "seed", 1, 0, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(o, "timeout-seconds", 0, 0, Integer.MAX_VALUE);
        double alpha = FollowupSupport.number(o, "alpha", 0.1);
        if (!(alpha > 0) || !Double.isFinite(alpha)) throw new IOException("Use a finite positive --alpha");
        boolean figure = FollowupSupport.bool(o, "figure", false);
        Path root = runtime(o, revision, manifest);
        var inputs = new LinkedHashMap<String,Path>();
        for (String key : fromBam ? List.of("bam", "alignment") : List.of("mn")) {
            Path input = ContamMixCli.input(o, key);
            if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " " + input);
            inputs.put(key, input);
            manifest.put(key + "_sha256", FollowupSupport.hash(input));
        }
        manifest.put("revision", revision);
        manifest.put("source_commit", COMMITS.get(revision));
        manifest.put("seed", seed);
        manifest.put("iterations", iterations);
        manifest.put("chains", chains);
        manifest.put("alpha", alpha);
        manifest.put("threads", threads);
        Path counts = fromBam ? dir.resolve("counts.mn") : inputs.get("mn");
        if (fromBam) buildCounts(o, dir, root, inputs, counts, timeout, manifest, warnings);
        Path driver = dir.resolve("driver.R");
        try (var stream = ContamMixOriginal.class.getResourceAsStream("/org/jlinalg/cli/contammix-original.R")) {
            if (stream == null) throw new IOException("Missing packaged R driver. Rebuild the CLI JAR");
            Files.copy(stream, driver);
        }
        String rscript = Files.readString(root.resolve("rscript")).trim();
        if (!Files.isExecutable(Path.of(rscript)))
            throw new VariantScoreAnalysis.Unavailable("The installed Rscript path is unavailable. " + RESTORE);
        var command = List.of(rscript, "--vanilla", driver.toString(), root.resolve("library").toString(),
                counts.toString(), String.valueOf(iterations), String.valueOf(chains), String.valueOf(alpha),
                String.valueOf(seed), String.valueOf(threads), String.valueOf(figure));
        invoke(command, dir, dir.getParent().resolve("estimator.log"), null, timeout);
        Files.delete(driver);
        var sourceWarnings = dir.resolve("upstream-warnings.txt");
        warnings.addAll(Files.readAllLines(sourceWarnings));
        Files.delete(sourceWarnings);
        for (String file : List.of("summary.tsv", "trace.tsv", "original-summary.tsv")) {
            if (Files.size(dir.resolve(file)) == 0) throw new IOException("Original estimator omitted " + file + ". Inspect estimator.log");
        }
        for (var entry : inputs.entrySet())
            if (!manifest.get(entry.getKey() + "_sha256").equals(FollowupSupport.hash(entry.getValue())))
                throw new IOException("Input changed during execution: --" + entry.getKey());
    }

    private static Path runtime(Map<String,String> o, String revision, Map<String,Object> manifest) throws IOException {
        String selected = o.getOrDefault("runtime", System.getenv("OMICSMATIC_CONTAMMIX_RUNTIME"));
        if (selected == null || selected.isBlank()) throw new VariantScoreAnalysis.Unavailable(RESTORE);
        Path root = Path.of(selected).toAbsolutePath().normalize();
        for (String f : List.of("rscript", "r-library-paths", "source-commit", "release", "installed-files.sha256"))
            if (!Files.isRegularFile(root.resolve(f))) throw new VariantScoreAnalysis.Unavailable("Missing runtime " + f + ". " + RESTORE);
        if (!Files.readString(root.resolve("source-commit")).trim().equals(COMMITS.get(revision)) ||
                !Files.readString(root.resolve("release")).trim().equals(revision))
            throw new VariantScoreAnalysis.Unavailable("The selected runtime has a different source revision. " + RESTORE);
        var checked = new HashSet<String>();
        for (String line : Files.readAllLines(root.resolve("installed-files.sha256"))) {
            var fields = line.split("  ", 2);
            if (fields.length != 2 || !fields[1].startsWith(PACKAGE))
                throw new VariantScoreAnalysis.Unavailable("Invalid runtime receipt. " + RESTORE);
            String file = fields[1].substring(PACKAGE.length());
            if (!CHECK_FILES.contains(file) || !checked.add(file)) throw new VariantScoreAnalysis.Unavailable("Unexpected runtime receipt entry. " + RESTORE);
            Path path = root.resolve(fields[1]);
            if (!Files.isRegularFile(path) || !FollowupSupport.hash(path).equals(fields[0]) ||
                    (file.equals("exec/sam2mn.pl") && !fields[0].equals(PERL_DIGEST)))
                throw new VariantScoreAnalysis.Unavailable("Checksum mismatch for " + file + ". " + RESTORE);
        }
        if (!checked.equals(CHECK_FILES)) throw new VariantScoreAnalysis.Unavailable("Incomplete runtime receipt. " + RESTORE);
        manifest.put("runtime_files_sha256", FollowupSupport.hash(root.resolve("installed-files.sha256")));
        return root;
    }

    private static void buildCounts(Map<String,String> o, Path dir, Path root, Map<String,Path> inputs, Path counts,
                                    int timeout, Map<String,Object> manifest, List<String> warnings) throws Exception {
        int mapq = FollowupSupport.integer(o, "min-mapq", 30, 0, 255);
        int baseq = FollowupSupport.integer(o, "min-baseq", 30, 0, 93);
        int trim = FollowupSupport.integer(o, "trim-bases", 0, 0, Integer.MAX_VALUE);
        Path sam = dir.resolve("reads.sam"), fasta = dir.resolve("panel.fa");
        String selected = o.get("contig"), observed = null;
        long records = 0;
        try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(inputs.get("bam"));
             var writer = Files.newBufferedWriter(sam)) {
            if (reader.type() != SamReader.Type.SAM_TYPE && reader.type() != SamReader.Type.BAM_TYPE)
                throw new IOException("Supply mitochondrial SAM or BAM");
            for (SAMRecord read : reader) {
                if (read.getReadUnmappedFlag() || read.getMappingQuality() < mapq ||
                        (selected != null && !selected.equals(read.getReferenceName()))) continue;
                if (observed == null) observed = read.getReferenceName();
                if (!observed.equals(read.getReferenceName()))
                    throw new IOException("Multiple mapped contigs. Select mitochondrial reads with --contig or realign them to the mitochondrial consensus");
                for (var element : read.getCigar().getCigarElements())
                    if (!"SMIDHP".contains(element.getOperator().toString()))
                        throw new IOException("Original Perl counting supports CIGAR S,M,I,D and coordinate-neutral H,P. Realign mitochondrial reads or convert equivalent =/X operators to M");
                writer.write(read.getSAMString().stripTrailing());
                writer.newLine();
                records++;
            }
        }
        if (records == 0) throw new IOException("No eligible mitochondrial alignments. Check --contig, mapping quality and consensus coordinate system");
        if (o.containsKey("consensus") && !Objects.equals(observed, o.get("consensus")))
            warnings.add("Explicit --consensus differs from the mitochondrial SAM reference name. Verify both identifiers use the same sequence and coordinates.");
        manifest.put("mapped_reference", observed);
        manifest.put("selected_records", records);
        manifest.put("min_mapq", mapq);
        manifest.put("min_baseq", baseq);
        manifest.put("trim_bases", trim);
        boolean transversionsOnly = FollowupSupport.bool(o, "transversions-only", false);
        manifest.put("transversions_only", transversionsOnly);
        Files.copy(inputs.get("alignment"), fasta);
        var command = new ArrayList<>(List.of("perl", root.resolve(PACKAGE + "exec/sam2mn.pl").toString(),
                "-bam", "reads.sam", "-fa", "panel.fa", "-mapq", String.valueOf(mapq), "-baseq", String.valueOf(baseq),
                "-trimBases", String.valueOf(trim)));
        if (o.containsKey("consensus")) command.addAll(List.of("-ref", o.get("consensus")));
        if (transversionsOnly) command.add("-transverOnly");
        Path log = dir.getParent().resolve("counter.log");
        invoke(command, dir, log, counts, timeout);
        if (Files.size(log) > 0)
            warnings.add("The original Perl counter emitted diagnostics. Inspect counter.log for reference-name differences, missing qualities or read mismatches before interpretation.");
        Files.delete(sam);
        Files.delete(fasta);
    }

    private static void invoke(List<String> command, Path dir, Path log, Path output, int timeout) throws Exception {
        var builder = new ProcessBuilder(command).directory(dir.toFile());
        if (output == null) builder.redirectErrorStream(true).redirectOutput(log.toFile());
        else builder.redirectError(log.toFile()).redirectOutput(output.toFile());
        Process process;
        try {
            process = builder.start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Could not start " + command.get(0) + ". Install the stated prerequisite and verify executable permissions");
        }
        try {
            if (timeout > 0 && !process.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original contamMix timed out. Increase --timeout-seconds and inspect " + log.getFileName());
            int status = process.waitFor();
            if (status != 0) {
                String reason;
                try (var lines = Files.lines(log)) {
                    reason = lines.filter(line -> line.startsWith("Error") || line.startsWith("SKIP3"))
                            .findFirst().orElse("Original contamMix exited " + status);
                }
                String diagnostic = reason + ". Inspect " + log.getFileName() + " for the source diagnostic";
                if (status == 3 && reason.startsWith("SKIP3")) throw new VariantScoreAnalysis.Unavailable(diagnostic);
                throw new IOException(diagnostic);
            }
        } finally {
            if (process.isAlive()) {
                process.descendants().forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
            }
        }
    }
}
