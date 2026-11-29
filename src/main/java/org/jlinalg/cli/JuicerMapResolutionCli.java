/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import org.jlinalg.omics.contact.JuicerMapResolution;
import org.jlinalg.omics.contact.JuicerMapResolution.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Standalone native QC component. Juicer's full processing workflow stays pending. */
public final class JuicerMapResolutionCli {
    private JuicerMapResolutionCli() { }
    static final String HELP = """
        java -cp omicsmatic.jar org.jlinalg.cli.JuicerMapResolutionCli \
          --input-type coverage|merged-nodups --input FILE --chrom-sizes FILE \
          --profile original-hg19|declared-reference --out NEW_DIRECTORY
        java -cp omicsmatic.jar org.jlinalg.cli.JuicerMapResolutionCli \
          --verify SAVED_RESULT --out NEW_DIRECTORY

        Native Juicer1.6 map-resolution QC component; plain UTF-8 inputs only.
        original-hg19 preserves the script's fixed3137161264 genome size.
        declared-reference uses the entire chromosome-size sum: a native extension.
        Empty AWK counts, zero thresholds and capacity errors withhold the estimate.
        This does not execute Juicer, create .hic maps, or implement downstream callers.
        Optional positive limits: --max-rows (20000000), --max-groups (2000000),
          --max-characters (16000000000), --max-line (1048576), --max-evaluations (10000).
        """;
    static final String ACTION = "Read WARNINGS.md, FAILURE.json and any search-trace.json. Keep the original inputs, failed attempt and exact producing JAR. Correct the recorded cause and use a new output directory. Raise capacity only for the whole unchanged input. Never replace an empty AWK count with zero, subset contigs/rows, or treat this component as a complete Juicer pipeline or a paper's QC certification.";
    static final String WARNING = "Native map-resolution QC component only. Full Juicer FASTQ processing, .hic construction, Arrowhead, HiCCUPS, Pearson matrices and author analyses remain pending. Source >=1000 and floor(4*floor(genome_size/bin_size)/5) are preserved. Occupied coverage is grouped separately by literal chromosome; the denominator is the source's aggregate genome-size floor, not a sum of chromosome bins. The search follows the source's 1000bp jumps and 50bp-rounded binary decisions; no global minimum or monotone support curve is certified. Cached duplicate rows are counted separately at50bp and aggregated at coarser sizes. Merged contact positions are divided by50 without subtracting1; both MAPQs must be positive and fragment IDs must differ even across chromosomes. Duplicate contact rows remain repeated contributions.\n";
    private static final String RESOURCE = "/org/jlinalg/omics/juicer16/";
    private static final List<String> CORE = List.of("PARAMETERS.json", "SOURCE.json", "coverage-50bp.tsv", "search-trace.json", "RESULT.json", "WARNINGS.md");
    private static final Set<String> FILES = Set.of("inputs/input.txt", "inputs/chromosomes.tsv", "ORIGINAL-INPUTS.json", "PRODUCER.json", "PARAMETERS.json", "SOURCE.json", "coverage-50bp.tsv", "search-trace.json", "RESULT.json", "WARNINGS.md", "MANIFEST.json", "COMPLETED.json");
    public static void main(String[] args) { int code = run(args, System.out, System.err); if (code != 0) System.exit(code); }
    public static int run(String[] args, PrintStream out, PrintStream err) {
        Path owned = null; boolean created = false;
        try {
            if (args.length == 1 && args[0].equals("--help")) { out.print(HELP); return 0; }
            Map<String,String> options = options(args); owned = absolute(options.get("--out"));
            directory(owned.getParent());
            if (options.containsKey("--verify")) {
                Path saved = absolute(options.get("--verify")); disjoint(owned, saved); Files.createDirectory(owned); created = true;
                verify(saved, owned);
            } else {
                Path input = absolute(options.get("--input")), references = absolute(options.get("--chrom-sizes"));
                disjoint(owned, input); disjoint(owned, references);
                if (input.equals(references)) throw new IOException("Input and chromosome-size file must be distinct");
                Files.createDirectory(owned); created = true;
                Map<String,Object> parameters = parameters(options);
                analyse(input, references, parameters, owned);
            }
            out.println("Completed scoped native Juicer map-resolution " + (options.containsKey("--verify") ? "verification" : "QC") + ": " + owned);
            err.println("WARNINGS / REQUIRED ACTIONS: " + owned.resolve("WARNINGS.md")); return 0;
        } catch (IOException | RuntimeException | LinkageError | OutOfMemoryError failure) {
            int code = failure instanceof NextflowProcess.Unavailable ? 3 : 2;
            String status = code == 3 ? "SKIP3_DEPENDENT_JUICER_QC_SKIPPED" : "FAIL2_NO_JUICER_MAP_RESOLUTION_ADMITTED";
            err.println(status + ": " + failure + "\nREQUIRED ACTION: " + ACTION + (created ? "\nWARNINGS: " + owned.resolve("WARNINGS.md") : ""));
            if (created) try {
                for (String name : List.of("WARNINGS.md", "COMPLETED.json", "RESULT.json")) if (Files.exists(owned.resolve(name), LinkOption.NOFOLLOW_LINKS)) Files.move(owned.resolve(name), owned.resolve("WITHHELD-" + name));
                if (failure instanceof SearchFailure search && !Files.exists(owned.resolve("search-trace.json"))) writeJson(owned.resolve("search-trace.json"), evaluations(search.evaluations()));
                writeJson(owned.resolve("FAILURE.json"), Map.of("status", status, "cause", failure.toString(), "estimate_admitted", false, "required_action", ACTION, "new_family_credit", 0));
                Files.writeString(owned.resolve("WARNINGS.md"), "# " + status + "\n\n" + failure + "\n\nREQUIRED ACTION: " + ACTION + "\n", StandardOpenOption.CREATE_NEW);
                try (var trace = new PrintWriter(Files.newBufferedWriter(owned.resolve("failure-stack.txt"), StandardOpenOption.CREATE_NEW))) { failure.printStackTrace(trace); }
            } catch (IOException diagnostic) { err.println("Diagnostics incomplete; preserve " + owned + ": " + diagnostic); }
            return code;
        }
    }
    private static void analyse(Path original, Path references, Map<String,Object> parameters, Path owned) throws IOException {
        Limits limits = limits(parameters); Pin producer = producer();
        Files.createDirectory(owned.resolve("inputs"));
        var originalPins = new TreeMap<String,Object>();
        capture(original, owned.resolve("inputs/input.txt"), Math.multiplyExact(limits.maximumCharacters(), 4), originalPins);
        capture(references, owned.resolve("inputs/chromosomes.tsv"), Math.multiplyExact(limits.maximumCharacters(), 4), originalPins);
        writeJson(owned.resolve("ORIGINAL-INPUTS.json"), originalPins); writeJson(owned.resolve("PRODUCER.json"), producer);
        writeJson(owned.resolve("PARAMETERS.json"), parameters); writeJson(owned.resolve("SOURCE.json"), source());
        Map<String,Long> chromosomes;
        try (var reader = reader(owned.resolve("inputs/chromosomes.tsv"))) { chromosomes = JuicerMapResolution.readChromosomeSizes(reader, limits); }
        long referenceSize = JuicerMapResolution.genomeSize(chromosomes);
        boolean originalProfile = parameters.get("profile").equals("original-hg19");
        long genomeSize = originalProfile ? JuicerMapResolution.ORIGINAL_HG19_GENOME_SIZE : referenceSize;
        Coverage coverage;
        try (var reader = reader(owned.resolve("inputs/input.txt"))) {
            coverage = parameters.get("input_type").equals("coverage") ? JuicerMapResolution.readCoverage(reader, chromosomes, limits) : JuicerMapResolution.fromMergedNodups(reader, chromosomes, limits);
        }
        try (var writer = Files.newBufferedWriter(owned.resolve("coverage-50bp.tsv"), StandardOpenOption.CREATE_NEW)) {
            for (Bin bin : coverage.bins()) { check(); writer.write(bin.chromosome() + "\t" + bin.start() + "\t" + bin.contacts() + "\n"); }
        }
        Search search = JuicerMapResolution.search(coverage, genomeSize, limits);
        writeJson(owned.resolve("search-trace.json"), evaluations(search.evaluations()));
        var result = new TreeMap<String,Object>();
        result.put("status", "PASS_SCOPED_NATIVE_JUICER16_MAP_RESOLUTION_COMPONENT"); result.put("resolution_bp", search.resolution()); result.put("genome_size_used", genomeSize); result.put("declared_reference_size", referenceSize); result.put("literal_chromosomes", chromosomes.size());
        result.put("original_hg19_size_differs_from_declared_reference", originalProfile && genomeSize != referenceSize);
        result.put("declared_reference_profile_is_native_extension", !originalProfile); result.put("input_rows", coverage.inputRows()); result.put("coverage_rows", coverage.bins().size());
        result.put("retained_pairs", coverage.retainedPairs()); result.put("filtered_mapq_or_equal_fragment_pairs", coverage.filteredPairs()); result.put("excluded_numeric_zero_chromosome_pairs", coverage.zeroChromosomePairs()); result.put("cached_duplicate_rows_retained", coverage.duplicateRowsRetained());
        result.put("complete_juicer_workflow_implemented", false); result.put("new_family_credit", 0); result.put("author_qc_threshold_applied", false); result.put("global_minimum_certified", false); writeJson(owned.resolve("RESULT.json"), result);
        String warning = "# SCOPED NATIVE QC COMPONENT\n\n" + WARNING + "\n" + (originalProfile && genomeSize != referenceSize ? "WARNING: fixed original hg19 genome size differs from the declared complete reference; this estimate uses the original constant. It does not certify a different assembly's coverage resolution.\n\n" : "") + (!originalProfile ? "The declared-reference genome size is an explicitly selected native extension; the unmodified original shell script uses a fixed hg19 constant.\n\n" : "") + "REQUIRED ACTION: " + ACTION + "\n";
        Files.writeString(owned.resolve("WARNINGS.md"), warning, StandardOpenOption.CREATE_NEW);
        for (var item : originalPins.entrySet()) {
            Pin saved = (Pin)item.getValue(); Path path = Path.of(item.getKey());
            if (!pin(path, Math.multiplyExact(limits.maximumCharacters(), 4), JuicerMapResolutionCli::check).equals(saved)) throw new IOException("Original input changed during complete native analysis");
            Path captured = owned.resolve(path.equals(original) ? "inputs/input.txt" : "inputs/chromosomes.tsv");
            if (!pin(captured, Math.multiplyExact(limits.maximumCharacters(), 4), JuicerMapResolutionCli::check).equals(saved)) throw new IOException("Captured input changed during complete native analysis");
        }
        var inventory = inventory(owned); writeJson(owned.resolve("MANIFEST.json"), inventory);
        writeJson(owned.resolve("COMPLETED.json"), Map.of("status", "COMPLETE_NATIVE_JUICER_MAP_RESOLUTION_COMPONENT_ONLY", "manifest", pin(owned.resolve("MANIFEST.json"), 1_000_000, JuicerMapResolutionCli::check), "producer", producer, "new_family_credit", 0, "whole_goal_complete", false));
    }
    private static void verify(Path saved, Path owned) throws IOException {
        directory(saved); var before = validate(saved); var parameters = new TreeMap<String,Object>();
        object(json(saved.resolve("PARAMETERS.json"), 1_000_000)).forEach((key,value) -> parameters.put((String)key, value));
        Path replay = Files.createDirectory(owned.resolve("recalculation")); analyse(saved.resolve("inputs/input.txt"), saved.resolve("inputs/chromosomes.tsv"), parameters, replay);
        for (String name : CORE) if (!pin(saved.resolve(name), Long.MAX_VALUE, JuicerMapResolutionCli::check).equals(pin(replay.resolve(name), Long.MAX_VALUE, JuicerMapResolutionCli::check))) throw new IOException("Complete native recalculation differs: " + name);
        if (!before.equals(validate(saved))) throw new IOException("Saved analysis changed during native verification");
        Files.writeString(owned.resolve("WARNINGS.md"), "# IMMUTABLE NATIVE VERIFICATION ONLY\n\n" + WARNING + "\nREQUIRED ACTION: " + ACTION + "\n", StandardOpenOption.CREATE_NEW);
        writeJson(owned.resolve("COMPLETED.json"), Map.of("status", "PASS_COMPLETE_NATIVE_JUICER_QC_RECALCULATION_ONLY", "saved_original_unchanged", true, "full_juicer_executed", false, "new_family_credit", 0));
    }
    private static Map<String,Pin> validate(Path root) throws IOException {
        Map<String,Pin> all = inventory(root);
        if (!all.keySet().equals(FILES)) throw new IOException("Exact native QC file population differs");
        Map<?,?> complete = object(json(root.resolve("COMPLETED.json"), 1_000_000));
        if (!"COMPLETE_NATIVE_JUICER_MAP_RESOLUTION_COMPONENT_ONLY".equals(complete.get("status")) || !producer().equals(readPin(object(complete.get("producer")))) || !all.get("MANIFEST.json").equals(readPin(object(complete.get("manifest"))))) throw new IOException("Saved completion or exact producing JAR differs");
        Map<?,?> expected = object(json(root.resolve("MANIFEST.json"), 1_000_000));
        var actual = new TreeMap<>(all); actual.remove("COMPLETED.json"); actual.remove("MANIFEST.json");
        if (!expected.keySet().equals(actual.keySet())) throw new IOException("Saved manifest population differs");
        for (var item : actual.entrySet()) if (!item.getValue().equals(readPin(object(expected.get(item.getKey()))))) throw new IOException("Saved input/result bytes differ: " + item.getKey());
        return all;
    }
    private static Map<String,Pin> inventory(Path root) throws IOException {
        var result = new TreeMap<String,Pin>(); int[] count = {0};
        Files.walkFileTree(root, new SimpleFileVisitor<>() {
            @Override public FileVisitResult preVisitDirectory(Path path, BasicFileAttributes attrs) throws IOException {
                check(); if (++count[0] > 32 || !path.toRealPath().equals(path) || (!path.equals(root) && !path.equals(root.resolve("inputs")))) throw new IOException("Unexpected or linked native QC directory"); return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult visitFile(Path path, BasicFileAttributes attrs) throws IOException {
                check(); String name = root.relativize(path).toString().replace('\\','/');
                if (++count[0] > 32 || !FILES.contains(name) || !attrs.isRegularFile()) throw new IOException("Unexpected native QC member");
                result.put(name, pin(path, Long.MAX_VALUE, JuicerMapResolutionCli::check)); return FileVisitResult.CONTINUE;
            }
        }); return result;
    }
    private static Map<String,Object> parameters(Map<String,String> options) throws IOException {
        String type = options.get("--input-type"), profile = options.get("--profile");
        if (!Set.of("coverage", "merged-nodups").contains(type) || !Set.of("original-hg19", "declared-reference").contains(profile)) throw new NextflowProcess.Unavailable("Unqualified input type/profile; native component accepts only the explicitly listed modes");
        var result = new TreeMap<String,Object>(); result.put("input_type", type); result.put("profile", profile);
        result.put("maximum_rows", positive(options.getOrDefault("--max-rows", "20000000"), Long.MAX_VALUE)); result.put("maximum_groups", positive(options.getOrDefault("--max-groups", "2000000"), Integer.MAX_VALUE));
        result.put("maximum_characters", positive(options.getOrDefault("--max-characters", "16000000000"), Long.MAX_VALUE / 4)); result.put("maximum_line_characters", positive(options.getOrDefault("--max-line", "1048576"), Integer.MAX_VALUE)); result.put("maximum_evaluations", positive(options.getOrDefault("--max-evaluations", "10000"), Integer.MAX_VALUE)); return result;
    }
    private static Limits limits(Map<String,Object> p) throws IOException {
        if (!p.keySet().equals(Set.of("input_type", "profile", "maximum_rows", "maximum_groups", "maximum_characters", "maximum_line_characters", "maximum_evaluations")) || !Set.of("coverage", "merged-nodups").contains(p.get("input_type")) || !Set.of("original-hg19", "declared-reference").contains(p.get("profile"))) throw new IOException("Exact native parameter schema differs");
        return new Limits(integer(p.get("maximum_rows"), 1, Long.MAX_VALUE), (int)integer(p.get("maximum_groups"), 1, Integer.MAX_VALUE), integer(p.get("maximum_characters"), 1, Long.MAX_VALUE / 4), (int)integer(p.get("maximum_line_characters"), 1, Integer.MAX_VALUE), (int)integer(p.get("maximum_evaluations"), 1, Integer.MAX_VALUE));
    }
    private static List<Map<String,Object>> evaluations(List<Evaluation> values) {
        var result = new ArrayList<Map<String,Object>>();
        for (Evaluation value : values) result.add(Map.of("bin_size", value.binSize(), "nominal_genome_bins", value.nominalGenomeBins(), "threshold", value.threshold(), "qualifying_bins", value.qualifyingBins(), "source_awk_count_would_be_empty", value.sourceAwkCountWouldBeEmpty())); return result;
    }
    private static void capture(Path input, Path target, long maximum, Map<String,Object> originals) throws IOException {
        Identity before = identity(input, maximum, JuicerMapResolutionCli::check); Files.copy(input, target);
        if (!before.equals(identity(input, maximum, JuicerMapResolutionCli::check)) || !before.pin().equals(pin(target, maximum, JuicerMapResolutionCli::check))) throw new IOException("Input changed during exact capture");
        originals.put(input.toString(), before.pin());
    }
    private static Pin producer() throws IOException {
        try {
            Path path = Path.of(JuicerMapResolutionCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();
            if (!path.getFileName().toString().endsWith(".jar")) throw new IOException("Use the packaged OmicsMatic JAR for a sealed CLI result; the native library API can be called directly");
            return pin(path, 2_147_483_648L, JuicerMapResolutionCli::check);
        } catch (java.net.URISyntaxException invalid) { throw new IOException("Cannot locate exact producing JAR", invalid); }
    }
    private static Object source() throws IOException {
        try (var input = JuicerMapResolutionCli.class.getResourceAsStream(RESOURCE + "SOURCE.json")) {
            if (input == null) throw new IOException("Packaged original-source profile missing"); return SimpleJson.parse(utf8(input.readNBytes(1_000_000)));
        }
    }
    private static Reader reader(Path path) throws IOException { return new BufferedReader(new InputStreamReader(Files.newInputStream(path, LinkOption.NOFOLLOW_LINKS), StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT))); }
    private static Pin readPin(Map<?,?> value) throws IOException { if (!value.keySet().equals(Set.of("bytes", "sha256"))) throw new IOException("Exact file-pin schema differs"); return new Pin(integer(value.get("bytes"), 0, Long.MAX_VALUE), text(value.get("sha256"))); }
    private static long positive(String text, long max) throws IOException { if (!text.matches("[0-9]+")) throw new IOException("Positive integer capacity required"); try { long value = Long.parseLong(text); if (value < 1 || value > max) throw new IOException("Capacity outside supported integer domain"); return value; } catch (NumberFormatException failure) { throw new IOException("Capacity integer overflow", failure); } }
    private static Path absolute(String text) throws IOException { if (text == null || text.isBlank()) throw new IOException(HELP); return Path.of(text).toAbsolutePath().normalize(); }
    private static void disjoint(Path out, Path input) throws IOException { if (out.startsWith(input) || input.startsWith(out)) throw new IOException("New output must be disjoint from original input"); }
    private static void check() { if (Thread.currentThread().isInterrupted()) throw new java.util.concurrent.CancellationException("Native Juicer QC interrupted; no complete result"); }
    private static Map<String,String> options(String[] args) throws IOException {
        if (args.length == 0 || args.length % 2 != 0) throw new IOException(HELP); var result = new LinkedHashMap<String,String>();
        for (int i = 0; i < args.length; i += 2) if (result.putIfAbsent(args[i], args[i + 1]) != null) throw new IOException("Repeated option\n" + HELP);
        if (result.containsKey("--verify")) { if (!result.keySet().equals(Set.of("--verify", "--out"))) throw new IOException(HELP); }
        else {
            var allowed = Set.of("--input-type", "--input", "--chrom-sizes", "--profile", "--out", "--max-rows", "--max-groups", "--max-characters", "--max-line", "--max-evaluations");
            if (!allowed.containsAll(result.keySet()) || !result.keySet().containsAll(Set.of("--input-type", "--input", "--chrom-sizes", "--profile", "--out"))) throw new IOException(HELP);
        } return result;
    }
}
