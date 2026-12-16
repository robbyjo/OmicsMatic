/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.vcf.VCFFileReader;
import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Calls the original PHG plugin through the historical TASSEL pipeline. */
final class TasselCli {
    static final String HELP = """
            tassel maf-to-gvcf-original --maf alignment.maf[.gz] --reference genome.fa[.gz] --sample NAME --out NEW
              [--runtime-dir DIR] [--output-type gvcf|vcf] [--fill-gaps false] [--two-gvcfs false]
              [--gt-only false] [--bgzip-and-index true] [--heap-mb 1536] [--timeout-seconds 86400]
              [--anchorwave-version X.Y.Z] [--allow-legacy-reverse false]
            Requires the complete TASSEL 5.2.93 standalone distribution with PHG 1.9.
            P171 used --fill-gaps false --bgzip-and-index false. Indexing needs bgzip and tabix on PATH.
            For AnchorWave versions after 1.2.2, PHG reverse query coordinates can be wrong.
            See docs/literature/tassel/ORIGINAL.md for coordinate conventions and actual output behavior.
            """;
    private static final Set<String> OPTIONS = Set.of("out", "maf", "reference", "sample", "runtime-dir",
            "output-type", "fill-gaps", "two-gvcfs", "gt-only", "bgzip-and-index", "heap-mb",
            "timeout-seconds", "anchorwave-version", "allow-legacy-reverse");
    static final String TASSEL_SHA = "9878e64e4591497704b378f2afceb83c02ed0e70b65489828df1c25257f67212";
    static final String PHG_SHA = "87127a97bc4b9ebef5a8f847824f08187f71cb011502766cb41d14173497e961";
    private TasselCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "--help", "-h").contains(args[0])) {
            out.print(HELP); out.print(TasselMafSnps.HELP); return 0;
        }
        if (args[0].equals("maf-snps")) return TasselMafSnps.run(args, out, err);
        if (!args[0].equals("maf-to-gvcf-original")) {
            err.println("FAIL2. Choose tassel maf-snps or maf-to-gvcf-original."); return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        try {
            var o = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("tassel", args[0], o, out, err,
                    (work, manifest, warnings) -> convert(o, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See tassel --help."); return 2;
        }
    }

    record Settings(String sample, String type, boolean fill, boolean two, boolean gtOnly,
                    boolean index, String anchorwave, boolean allowReverse, int heap, int timeout) {
        static Settings parse(Map<String,String> o) {
            String sample = FollowupSupport.required(o, "sample");
            if (sample.isBlank() || sample.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
                throw new IllegalArgumentException("Use a nonempty VCF sample ID without whitespace");
            String type = o.getOrDefault("output-type", "gvcf");
            if (!Set.of("vcf", "gvcf").contains(type)) throw new IllegalArgumentException("Choose vcf or gvcf for --output-type");
            String aw = o.get("anchorwave-version");
            if (aw != null && !aw.matches("[0-9]{1,6}\\.[0-9]{1,6}\\.[0-9]{1,6}"))
                throw new IllegalArgumentException("Use a numeric --anchorwave-version X.Y.Z");
            return new Settings(sample, type, FollowupSupport.bool(o, "fill-gaps", false),
                    FollowupSupport.bool(o, "two-gvcfs", false), FollowupSupport.bool(o, "gt-only", false),
                    FollowupSupport.bool(o, "bgzip-and-index", true), aw, FollowupSupport.bool(o, "allow-legacy-reverse", false),
                    FollowupSupport.integer(o, "heap-mb", 1536, 64, 1048576),
                    FollowupSupport.integer(o, "timeout-seconds", 86400, 1, 604800));
        }
    }

    static void checkStrand(Settings o, long reverse, List<String> warnings) throws IOException {
        if (reverse == 0) return;
        String problem = "PHG 1.9 uses the pre-1.2.3 AnchorWave reverse coordinate convention for "
                + reverse + " reverse query block(s). Validate ASM_Start and ASM_End against the query assembly";
        if (o.anchorwave() == null) { warnings.add(problem + ". Supply --anchorwave-version when known."); return; }
        int[] v = Arrays.stream(o.anchorwave().split("\\.")).mapToInt(Integer::parseInt).toArray();
        if (v[0] > 1 || v[0] == 1 && (v[1] > 2 || v[1] == 2 && v[2] > 2)) {
            if (!o.allowReverse()) throw new VariantScoreAnalysis.Unavailable(problem
                    + ". Use a compatible MAF, or request the unchanged historical output with --allow-legacy-reverse true");
            warnings.add(problem + ". The supplied AnchorWave version " + o.anchorwave()
                    + " falls outside the supported reverse convention. The stock coordinates were retained.");
        }
    }

    private static Path input(Map<String,String> o, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(o, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || Files.size(p) == 0)
            throw new VariantScoreAnalysis.Unavailable("Supply a readable, nonempty --" + key + " file");
        return p;
    }

    private static Path runtime(Map<String,String> o) throws IOException {
        String fallback = Path.of(System.getProperty("user.home"), ".local", "share", "omicsmatic", "tassel", "5.2.93-phg1.9").toString();
        Path rt = Path.of(o.getOrDefault("runtime-dir", System.getenv().getOrDefault("TASSEL_HOME", fallback))).toAbsolutePath().normalize();
        Path tassel = rt.resolve("sTASSEL.jar"), phg = rt.resolve("lib/phg.jar");
        if (!Files.isRegularFile(tassel) || !Files.isRegularFile(phg)
                || !TASSEL_SHA.equals(FollowupSupport.hash(tassel)) || !PHG_SHA.equals(FollowupSupport.hash(phg)))
            throw new VariantScoreAnalysis.Unavailable("Restore official standalone V5.2.93 including lib/phg.jar (PHG 1.9) and set --runtime-dir or TASSEL_HOME");
        return rt;
    }

    private static boolean onPath(String command) {
        String suffix = File.separatorChar == '\\' ? ".exe" : "";
        return Arrays.stream(System.getenv().getOrDefault("PATH", "").split(java.util.regex.Pattern.quote(File.pathSeparator)))
                .filter(s -> !s.isBlank()).map(s -> Path.of(s).resolve(command + suffix))
                .anyMatch(p -> Files.isRegularFile(p) && Files.isExecutable(p));
    }

    static long validateCalls(Path p, String sample, boolean indexed) throws IOException {
        if (!Files.isRegularFile(p) || Files.size(p) == 0) throw new IOException("Missing stock variant output " + p.getFileName());
        if (indexed && !Files.isRegularFile(Path.of(p + ".tbi"))) throw new IOException("Missing stock .tbi index for " + p.getFileName());
        try (var reader = indexed ? new VCFFileReader(p, Path.of(p + ".tbi"), true) : new VCFFileReader(p, false)) {
            if (!reader.getFileHeader().getGenotypeSamples().equals(List.of(sample)))
                throw new IOException("Unexpected VCF sample header in " + p.getFileName());
            var ends = new LinkedHashMap<String,Integer>(); long n = 0;
            try (var it = reader.iterator()) {
                while (it.hasNext()) {
                    var vc = it.next();
                    if (!vc.hasGenotype(sample) || vc.getStart() < 1) throw new IOException("Invalid VCF record or genotype in " + p.getFileName());
                    ends.put(vc.getContig(), vc.getStart()); n++;
                }
            }
            if (indexed) {
                for (var e : ends.entrySet()) try (var it = reader.query(e.getKey(), e.getValue(), e.getValue())) {
                    if (!it.hasNext()) throw new IOException("Tabix cannot retrieve the final locus on " + e.getKey());
                }
            }
            return n;
        } catch (RuntimeException ex) { throw new IOException("Cannot read stock VCF or index " + p.getFileName() + ": " + ex.getMessage(), ex); }
    }

    private static void convert(Map<String,String> o, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Settings cfg = Settings.parse(o);
        Path maf = input(o, "maf"), reference = input(o, "reference"), rt = runtime(o);
        if (cfg.index() && (!onPath("bgzip") || !onPath("tabix")))
            throw new VariantScoreAnalysis.Unavailable("Install bgzip and tabix on PATH or select --bgzip-and-index false for plain stock output");
        Path local = reference;
        if (reference.getFileName().toString().endsWith(".gz")) {
            local = work.resolve("upstream-reference.fa");
            try (var in = new GZIPInputStream(Files.newInputStream(reference))) { Files.copy(in, local); }
        }
        TasselReference.Counts counts;
        try (var fasta = new TasselReference(local)) { counts = fasta.verify(maf); }
        manifest.put("input_blocks", counts.blocks()); manifest.put("reverse_query_blocks", counts.reverseQueryBlocks());
        if (cfg.anchorwave() != null) manifest.put("anchorwave_version", cfg.anchorwave());
        checkStrand(cfg, counts.reverseQueryBlocks(), warnings);
        if (cfg.type().equals("vcf") && !cfg.fill())
            warnings.add("PHG 1.9 retains reference blocks with --output-type vcf --fill-gaps false. Inspect ALT and END when counting variants.");
        String suffix = cfg.index() ? ".gz" : "";
        String java = Path.of(System.getProperty("java.home"), "bin", File.separatorChar == '\\' ? "java.exe" : "java").toString();
        var command = List.of(java, "-Djava.awt.headless=true", "-Xmx" + cfg.heap() + "m", "-cp",
                rt.resolve("sTASSEL.jar") + File.pathSeparator + rt.resolve("lib") + File.separator + "*", "net.maizegenetics.pipeline.TasselPipeline",
                "-MAFToGVCFPlugin", "-referenceFasta", local.toString(), "-mafFile", maf.toString(), "-sampleName", cfg.sample(),
                "-gvcfOutput", "calls.gvcf", "-fillGaps", Boolean.toString(cfg.fill()), "-twoGvcfs", Boolean.toString(cfg.two()),
                "-outputJustGT", Boolean.toString(cfg.gtOnly()), "-outputType", cfg.type(), "-bgzipAndIndex", Boolean.toString(cfg.index()), "-endPlugin");
        manifest.put("tassel_version", "5.2.93"); manifest.put("phg_version", "1.9"); manifest.put("upstream_arguments", command);
        manifest.put("reference_sha256", FollowupSupport.hash(reference)); manifest.put("maf_sha256", FollowupSupport.hash(maf));
        manifest.put("tassel_jar_sha256", TASSEL_SHA); manifest.put("phg_jar_sha256", PHG_SHA);
        Path log = work.getParent().resolve("upstream.log");
        Process child = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        int status;
        try {
            child.getOutputStream().close();
            if (!child.waitFor(cfg.timeout(), TimeUnit.SECONDS)) throw new IOException("TASSEL exceeded --timeout-seconds. Inspect upstream.log");
            status = child.exitValue();
        } finally {
            if (child.isAlive()) { child.descendants().forEach(ProcessHandle::destroyForcibly); child.destroyForcibly(); child.waitFor(); }
        }
        manifest.put("upstream_status", status);
        if (status != 0) {
            try (var lines = Files.lines(log)) {
                if (lines.anyMatch(l -> l.contains("ClassNotFoundException") || l.contains("NoClassDefFoundError")))
                    throw new VariantScoreAnalysis.Unavailable("Restore the complete original lib directory; upstream.log reports a missing Java class");
            }
            throw new IOException("TASSEL exited " + status + ". Inspect upstream.log for the original diagnostic and verify MAF/reference and heap size");
        }
        var sizes = new LinkedHashMap<String,Long>();
        if (Files.exists(work.resolve("calls.gvcf" + suffix))) {
            if (Files.exists(work.resolve("calls_1.gvcf" + suffix)) || Files.exists(work.resolve("calls_2.gvcf" + suffix)))
                throw new IOException("Conflicting split and unsplit original outputs");
            sizes.put(cfg.sample(), validateCalls(work.resolve("calls.gvcf" + suffix), cfg.sample(), cfg.index()));
        } else {
            if (!cfg.two()) throw new IOException("Upstream returned without producing calls.gvcf" + suffix + ". Inspect upstream.log");
            for (int i = 1; i <= 2; i++)
                sizes.put(cfg.sample() + "_" + i, validateCalls(work.resolve("calls_" + i + ".gvcf" + suffix), cfg.sample() + "_" + i, cfg.index()));
        }
        if (sizes.containsValue(0L)) warnings.add("Stock emitted a valid sample header and zero records. Check alignment coverage and the selected output type.");
        manifest.put("output_records_by_sample", sizes);
        if (!local.equals(reference)) Files.delete(local);
    }
}
