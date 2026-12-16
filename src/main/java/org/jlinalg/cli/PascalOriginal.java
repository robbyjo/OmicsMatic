/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Properties;
import java.util.Set;

final class PascalOriginal {
    private PascalOriginal() {}

    static final String HELP = """
        pascal gene-original --gwas SNP_P.tsv --genes ANNOTATION --reference-prefix DIR/EUR --out NEW
        pascal pathway-original --gwas SNP_P.tsv --genes ANNOTATION --reference-prefix DIR/EUR --sets SETS.gmt --out NEW
          [--runtime-dir PASCAL] [--annotation-format ucsc|bed] [--reference-format ser.gz|tped.gz|txt.gz]
          [--chromosome all|1..22] [--pvalue-column 2] [--window-upstream BP] [--window-downstream BP]
          [--maf FRACTION] [--max-snps N] [--fusion-mb MEGABASES] [--exclude-genes FILE]
          [--timeout-seconds 86400] [--heap-mb 4096]
          Run the authors' Java sum-of-chi-squares gene scoring. The pathway route calculates
          gene and fusion scores from GWAS and reference genotypes, then ranks the pathways.
          Supply headerless tab-separated rsID and p-value input and the matching genome build.
          UCSC annotation uses the eight columns of the original PASCAL distribution. BED6 is
          available for gene-original. The reference prefix precedes .chrN.*. Defaults use the
          distributed gene windows (50 kb each), MAF (0.05), max SNPs (3,000), and fusion
          (1 Mb). Supply --exclude-genes to apply the original HLA exclusions. Unscored genes
          and empty pathways require review. See WARNINGS.md and upstream.log when available.
          Recover the official runtime with tools/literature/pascal_original_install.py or set PASCAL_HOME.
          Missing inputs/runtime return SKIP3. Invalid options and upstream failures return FAIL2.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Set.of("--help", "help", "-h").contains(args[1])) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of(
                    "gwas", "genes", "sets", "reference-prefix", "out", "runtime-dir",
                    "annotation-format", "reference-format", "chromosome", "pvalue-column",
                    "window-upstream", "window-downstream", "maf", "max-snps", "fusion-mb",
                    "exclude-genes", "timeout-seconds", "heap-mb"));
            return VariantScoreAnalysis.execute("pascal", args[0], o, out, err,
                    (work, manifest, warnings) -> analyze(args[0].equals("pathway-original"), o, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage());
            return 2;
        }
    }

    private static Path input(Map<String,String> o, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(o, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p))
            throw new VariantScoreAnalysis.Unavailable("Supply a readable --" + key + " file: " + p);
        return p;
    }

    private static String upstreamPath(Path path) {
        return path.toString().replace(java.io.File.separatorChar, '/');
    }

    private static List<String> chromosomes(String s) {
        if (s.equals("all")) {
            var result = new ArrayList<String>();
            for (int i = 1; i <= 22; i++) result.add("chr" + i);
            return result;
        }
        if (!s.matches("[1-9]|1[0-9]|2[0-2]"))
            throw new IllegalArgumentException("--chromosome must be all or an autosome 1 through 22");
        return List.of("chr" + s);
    }

    private static void analyze(boolean pathway, Map<String,String> o, Path work,
            Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path gwas = input(o, "gwas"), genes = input(o, "genes");
        Path prefix = Path.of(FollowupSupport.required(o, "reference-prefix")).toAbsolutePath().normalize();
        String annotation = o.getOrDefault("annotation-format", "ucsc");
        String format = o.getOrDefault("reference-format", "ser.gz");
        String chr = o.getOrDefault("chromosome", "all");
        List<String> chrs = chromosomes(chr);
        if (!Set.of("ucsc", "bed").contains(annotation) || (pathway && annotation.equals("bed")))
            throw new IllegalArgumentException("Use original eight-column UCSC annotation for pathway-original, or UCSC/BED6 for gene-original");
        if (!Set.of("ser.gz", "tped.gz", "txt.gz").contains(format))
            throw new IllegalArgumentException("--reference-format must be ser.gz, tped.gz or txt.gz");
        if (!pathway && (o.containsKey("sets") || o.containsKey("fusion-mb") || o.containsKey("exclude-genes")))
            throw new IllegalArgumentException("Use pathway-original for pathway gene sets, exclusion lists and fusion options");
        Path sets = pathway ? input(o, "sets") : null;
        Path excluded = o.containsKey("exclude-genes") ? input(o, "exclude-genes") : null;
        int col = FollowupSupport.integer(o, "pvalue-column", 2, 2, Integer.MAX_VALUE);
        int heap = FollowupSupport.integer(o, "heap-mb", 4096, 64, 1048576);
        int timeout = FollowupSupport.integer(o, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        String install = o.getOrDefault("runtime-dir", System.getenv().getOrDefault("PASCAL_HOME", ""));
        if (install.isBlank()) throw new VariantScoreAnalysis.Unavailable("Set --runtime-dir to the extracted original PASCAL folder or set PASCAL_HOME");
        Path runtime = Path.of(install).toAbsolutePath().normalize();
        verifyRuntime(runtime, manifest);
        Properties settings = new Properties();
        try (var in = Files.newInputStream(runtime.resolve("settings.txt"))) { settings.load(in); }
        Path output = Files.createDirectory(work.resolve("upstream-output"));
        Path effective = work.resolve("settings.properties");
        Path staging = Files.createDirectory(work.resolve("reference-work"));
        Path refDir = stageReference(prefix, format, chrs, staging, manifest);
        settings.setProperty("refPopDirectory", upstreamPath(refDir));
        settings.setProperty("refPopFilePrefix", prefix.getFileName().toString());
        settings.setProperty("refPopFileExtension", format);
        settings.setProperty("chromosome", chr.equals("all") ? "" : "chr" + chr);
        settings.setProperty("snpPvalFile", upstreamPath(gwas));
        settings.setProperty("pvalCol", Integer.toString(col));
        settings.setProperty("genomeAnnotation", annotation);
        settings.setProperty(annotation.equals("ucsc") ? "ucscAnnotationFile" : "bedAnnotationFile", upstreamPath(genes));
        settings.setProperty("outputDirectory", upstreamPath(output));
        settings.setProperty("outputSuffix", "");
        settings.setProperty("compressFiles", "0");
        settings.setProperty("writeUsedSettings", "");
        settings.setProperty("withZScore", "0");
        settings.setProperty("geneIdMappingFile", "");
        settings.setProperty("useAnalyticVegas", "1");
        settings.setProperty("useMaxVegas", "0");
        settings.setProperty("useMaxEffVegas", "0");
        settings.setProperty("runPathwayAnalysis", pathway ? "1" : "0");
        settings.setProperty("writeGeneScores", "1");
        settings.setProperty("writeSignificanceThreshold", "1");
        settings.setProperty("writeDetailedOutput", "1");
        settings.setProperty("loadScoresFromFiles", "0");
        settings.setProperty("useChi2", "1");
        for (String key : List.of("useSimultationVegas", "useSimulation", "useSimulationWeightedSampling",
                "useRankSum", "useHypGeom", "useGamma", "useExpHyp", "useFakePhenotype", "useFakeSignal",
                "runPrioritizationAnalysis", "runEqtlAnalysis", "runConcatenateChromosomeResults")) settings.setProperty(key, "0");
        settings.setProperty("excludedGenesFile", excluded == null ? "" : upstreamPath(excluded));
        if (sets != null) settings.setProperty("geneSetFile", upstreamPath(sets));
        for (String key : List.of("window-upstream", "window-downstream", "max-snps")) {
            if (!o.containsKey(key)) continue;
            int value = FollowupSupport.integer(o, key, 0, key.equals("max-snps") ? 1 : 0, Integer.MAX_VALUE);
            String property = switch (key) {
                case "max-snps" -> "maxSnpsPerGene";
                case "window-upstream" -> "geneWindowUpstream";
                default -> "geneWindowDownstream";
            };
            settings.setProperty(property, Integer.toString(value));
        }
        if (o.containsKey("maf")) {
            double maf = FollowupSupport.finite(o.get("maf"), "maf");
            if (maf < 0 || maf > .5) throw new IllegalArgumentException("Use --maf in [0, 0.5]");
            settings.setProperty("useMafCutoff", o.get("maf"));
        }
        if (o.containsKey("fusion-mb")) {
            double mb = FollowupSupport.finite(o.get("fusion-mb"), "fusion-mb");
            if (mb < 0 && mb != -1) throw new IllegalArgumentException("Use nonnegative fusion distance in Mb, or -1 to disable fusion");
            settings.setProperty("mergeGenesDistance", o.get("fusion-mb"));
        }
        try (var out = Files.newOutputStream(effective)) { settings.store(out, "PASCAL original analysis settings"); }
        String java = Path.of(System.getProperty("java.home"), "bin",
                System.getProperty("os.name").toLowerCase(Locale.ROOT).contains("win") ? "java.exe" : "java").toString();
        List<String> cmd = List.of(java, "-ea", "-Xmx" + heap + "m", "-jar", runtime.resolve("jars/pascalDeployed.jar").toString(),
                "--set", effective.toString());
        Path log = work.resolve("upstream.log");
        int status = Biobambam2Original.invoke(cmd, null, null, log, work, timeout, "Restore an original PASCAL runtime with its declared Java libraries.");
        if (status != 0) throw new IOException("Original PASCAL exited " + status + ". " + diagnostic(log));
        collect(output, work, pathway, warnings);
        FollowupSupport.removeTree(staging);
        manifest.put("original_command", cmd);
        manifest.put("gwas_sha256", FollowupSupport.hash(gwas));
        manifest.put("annotation_sha256", FollowupSupport.hash(genes));
        if (sets != null) manifest.put("gene_sets_sha256", FollowupSupport.hash(sets));
        if (excluded != null) manifest.put("excluded_genes_sha256", FollowupSupport.hash(excluded));
    }

    private static Path stageReference(Path prefix, String format, List<String> chromosomes, Path staging,
            Map<String,Object> manifest) throws IOException {
        Map<String,String> digests = new LinkedHashMap<>();
        boolean serialized = format.equals("ser.gz");
        for (String chr : chromosomes) {
            for (String ext : serialized ? List.of("pos.ser.gz", "gnt.ser.gz") : List.of(format)) {
                Path file = Path.of(prefix + "." + chr + "." + ext);
                if (!Files.isRegularFile(file))
                    throw new VariantScoreAnalysis.Unavailable("Restore the original matched reference component " + file);
                digests.put(file.getFileName().toString(), FollowupSupport.hash(file));
                if (!serialized) {
                    Path local = staging.resolve(file.getFileName());
                    try { Files.createLink(local, file); }
                    catch (IOException | UnsupportedOperationException e) { Files.copy(file, local); }
                }
            }
        }
        manifest.put("reference_sha256", digests);
        return serialized ? prefix.getParent() : staging;
    }

    private static String diagnostic(Path log) throws IOException {
        try (var lines = Files.lines(log)) {
            return lines.filter(s -> s.contains("Exception") || s.contains("Error") || s.contains("ERROR"))
                    .limit(3).reduce((a, b) -> a + " / " + b).orElse("Check GWAS p-values, reference version, annotation and settings.");
        }
    }

    private static void verifyRuntime(Path root, Map<String,Object> manifest) throws IOException {
        var resource = PascalOriginal.class.getResourceAsStream("pascal/runtime.tsv");
        if (resource == null) throw new IOException("Missing packaged PASCAL runtime checksum table");
        var files = new LinkedHashMap<String,String>();
        try (var in = new BufferedReader(new java.io.InputStreamReader(resource, java.nio.charset.StandardCharsets.UTF_8))) {
            for (String line; (line = in.readLine()) != null;) {
                String[] f = line.split("\\t", -1);
                Path p = root.resolve(f[1]);
                if (!Files.isRegularFile(p) || !FollowupSupport.hash(p).equals(f[0]))
                    throw new VariantScoreAnalysis.Unavailable("Missing or changed original PASCAL runtime member " + f[1]
                            + ". Restore the unchanged public distribution using tools/literature/pascal_original_install.py");
                files.put(f[1], f[0]);
            }
        }
        manifest.put("runtime_sha256", files);
    }

    static void collect(Path source, Path work, boolean pathway, List<String> warnings) throws IOException {
        boolean gene = false, set = false;
        try (var files = Files.list(source)) {
            for (Path file : files.sorted().toList()) {
                if (!Files.isRegularFile(file)) continue;
                String name = file.getFileName().toString();
                String product;
                if (name.contains(".fusion.genescores")) product = "fusion-scores.tsv";
                else if (name.contains(".genescores")) { product = "gene-scores.tsv"; gene = true; }
                else if (name.contains(".PathwaySet--")) { product = "pathway-scores.tsv"; set = true; }
                else {
                    if (Files.size(file) > 0) warnings.add("PASCAL wrote an additional diagnostic product: upstream-output/" + name + ". Review its rows before using these scores.");
                    continue;
                }
                Path dest = Files.move(file, work.resolve(product));
                try (var in = Files.newBufferedReader(dest)) {
                    String header = in.readLine();
                    if (header == null) {
                        warnings.add(product + " is empty. PASCAL found no scored rows. Check shared rsIDs, genome build, gene windows and the original numSnpError table.");
                        continue;
                    }
                    if (!(product.equals("pathway-scores.tsv") ? header.startsWith("Name\tchi2Pvalue")
                            : header.contains("\tpvalue"))) throw new IOException("Unexpected original PASCAL header in " + name);
                    long rows = 0, suspect = 0;
                    for (String row; (row = in.readLine()) != null;) {
                        rows++;
                        if (row.contains("\tNaN") || row.contains("\tInfinity") || row.endsWith("FAIL") || row.endsWith("UNCERTAIN")) suspect++;
                    }
                    if (rows == 0) warnings.add(product + " has no scored rows. Check shared SNP IDs, genome build, MAF, gene windows and gene-set identifiers.");
                    if (suspect != 0) warnings.add(product + " contains " + suspect + " rows with nonfinite or uncertain results. Review these rows and original diagnostics.");
                }
            }
        }
        if (!gene || (pathway && !set)) throw new IOException("PASCAL did not emit all requested study tables. " + diagnostic(work.resolve("upstream.log")));
    }
}
