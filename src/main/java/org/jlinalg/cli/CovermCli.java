/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** Native implementation of the CoverM v0.6.1 genome mean operation on prepared alignments. */
public final class CovermCli {
    private CovermCli() {}

    private static final String HELP = """
            coverm genome (--bam FILE [--sample NAME] | --samples TSV) -m mean --out NEW
              Select one grouping option
                --single-genome         Pool the entire sequence dictionary as genome1
                --genome-definition TSV Two columns, genome and contig, no header
                --separator CHAR        Group consecutive references by prefix
              Optional  --contig-end-exclusion 75  --min-covered-fraction 10  --proper-pairs-only
              Fractions below 1 are proportions. Values of 1 to 100 are percentages (1 means 1%).
              Supply coordinate-sorted BAM with NM tags. Sample TSV header is sample then bam,
              tab separated. Resolve relative BAM paths from that file's directory.
              SKIP3. Supply missing readable inputs. FAIL2. Check BAM integrity, options and output path.
              See docs/literature/coverm.md for the v0.6.1 mean calculation and limitations.
            """;
    private static final Set<String> OPTIONS = Set.of("bam","sample","samples","method","out",
            "single-genome","separator","genome-definition","contig-end-exclusion",
            "min-covered-fraction","proper-pairs-only");

    private static Map<String,String> parse(String[] args) {
        if (!args[0].equals("genome")) throw new IllegalArgumentException("Expected coverm genome");
        var expanded = new ArrayList<String>();
        for (int i = 1; i < args.length; i++) {
            String arg = args[i];
            expanded.add(arg.equals("-m") ? "--method" : arg);
            if (arg.equals("--single-genome") || arg.equals("--proper-pairs-only")) expanded.add("true");
        }
        var o = options(expanded.toArray(String[]::new), OPTIONS);
        if (!o.getOrDefault("method","mean").equals("mean")) throw new IllegalArgumentException("Only -m mean is supported");
        if (o.containsKey("bam") == o.containsKey("samples") || o.containsKey("samples") && o.containsKey("sample"))
            throw new IllegalArgumentException("Choose --bam [--sample NAME] or --samples TSV");
        if (Set.of("single-genome", "genome-definition", "separator").stream().filter(o::containsKey).count() != 1)
            throw new IllegalArgumentException("Choose one of --single-genome, --genome-definition or --separator");
        String sep = o.get("separator");
        if (sep != null && (sep.length() != 1 || sep.charAt(0) < 33 || sep.charAt(0) > 126))
            throw new IllegalArgumentException("Use one printable ASCII separator");
        required(o,"out");
        return o;
    }

    private static Path input(Path file, Map<String,String> hashes) throws IOException {
        Path path = file.toAbsolutePath().normalize();
        if (Files.isDirectory(path)) throw new IOException("Expected a file at " + path);
        hashes.put(path.toString(), hash(path));
        return path;
    }

    private static void add(Map<String,Path> samples, String name, Path path) throws IOException {
        if (name.isBlank() || !name.equals(name.strip()) || name.chars().anyMatch(Character::isISOControl))
            throw new IOException("Provide a nonempty sample name without surrounding whitespace or control characters");
        if (samples.putIfAbsent(name, path) != null) throw new IOException("Duplicate sample " + name);
    }

    private static Map<String,Path> samples(Map<String,String> o, Map<String,String> hashes) throws IOException {
        var result = new LinkedHashMap<String,Path>();
        if (o.containsKey("bam")) {
            var bam = Path.of(required(o,"bam"));
            String name = bam.getFileName().toString().replaceFirst("(?i)\\.bam$", "");
            add(result, o.getOrDefault("sample",name), bam);
        } else {
            var file = input(Path.of(required(o,"samples")), hashes);
            try (var reader = Files.newBufferedReader(file)) {
                if (!"sample\tbam".equals(reader.readLine())) throw new IOException("Expected sample and bam TSV header");
                for (String row; (row = reader.readLine()) != null;) {
                    String[] fields = row.split("\t", -1);
                    if (fields.length != 2 || fields[1].isBlank()) throw new IOException("Expected a sample and BAM path");
                    add(result, fields[0], file.resolveSibling(fields[1]));
                }
            }
        }
        if (result.isEmpty()) throw new IOException("Empty sample list");
        return result;
    }

    private static float minimum(Map<String,String> o) {
        String arg = o.getOrDefault("min-covered-fraction","10");
        float f = Float.parseFloat(arg);
        if (!Float.isFinite(f) || f < 0 || f > 100)
            throw new IllegalArgumentException("--min-covered-fraction must be between 0 and 100");
        return f >= 1 ? f / 100f : f;
    }

    private static String number(float value) { return value == 0 ? "0" : Float.toString(value); }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        var definition = o.containsKey("genome-definition") ? CovermMean.definitions(
                input(Path.of(required(o,"genome-definition")), hashes)) : null;
        var settings = new CovermMean.Options(definition, o.get("separator"),
                integer(o,"contig-end-exclusion",75,0,Integer.MAX_VALUE), minimum(o), o.containsKey("proper-pairs-only"));
        var samples = samples(o, hashes);
        var matrix = new LinkedHashMap<String,StringBuilder>();
        try (var metrics = Files.newBufferedWriter(dir.resolve("metrics.tsv"))) {
            metrics.write("sample\tgenome\treferences\tobserved\treads\tdenominator\tcovered\tdepth_sum\tcovered_fraction\tmean\tstatus\n");
            for (var sample : samples.entrySet()) {
                String name = sample.getKey();
                var notes = new ArrayList<String>();
                var groups = CovermMean.calculate(input(sample.getValue(), hashes), settings, notes);
                for (String note : notes) warnings.add(name + " — " + note);
                if (!matrix.isEmpty() && !groups.keySet().equals(matrix.keySet()))
                    throw new IOException("Inconsistent genome sets for " + name + ". Check the grouping and BAM dictionaries.");
                for (var entry : groups.entrySet()) {
                    var g = entry.getValue();
                    String mean = number(g.mean(settings.minimum()));
                    matrix.computeIfAbsent(entry.getKey(), StringBuilder::new).append('\t').append(mean);
                    metrics.write(name + "\t" + entry.getKey() + "\t" + g.references + "\t" + g.observed + "\t"
                            + g.reads + "\t" + g.denominator + "\t" + g.covered + "\t" + g.depthSum + "\t"
                            + number(g.fraction()) + "\t" + mean + "\t" + g.status(settings.minimum()) + "\n");
                }
            }
        }
        for (var file : hashes.entrySet())
            if (!hash(Path.of(file.getKey())).equals(file.getValue())) throw new IOException("Input changed during analysis. Retry with stable files.");
        try (var report = Files.newBufferedWriter(dir.resolve("coverage.tsv"))) {
            report.write("Genome");
            for (String name : samples.keySet()) report.write("\t" + name + " Mean");
            report.write("\n");
            for (var line : matrix.values()) report.write(line + "\n");
        }
        manifest.put("input_sha256", hashes);
        manifest.put("coverm_version", "0.6.1");
        manifest.put("min_covered_fraction", settings.minimum());
        manifest.put("contig_end_exclusion", settings.exclude());
        manifest.put("proper_pairs_only", settings.properOnly());
        manifest.put("analysis_status", "completed");
        Files.writeString(dir.resolve("WARNINGS.md"), warnings.isEmpty() ? "# No warnings\n"
                : "# WARNING\n\n- " + String.join("\n- ", warnings) + "\n");
        Files.writeString(dir.resolve("analysis-status.json"), "{\"status\":\"completed\",\"warnings\":" + warnings.size() + "}\n");
    }

    public static int run(String[] args) { return run(args, System.out, System.err); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = parse(args);
            var warnings = new ArrayList<String>();
            transaction(o, "coverm-genome-mean", (dir,manifest) -> analyze(o,dir,manifest,warnings));
            for (String warning : warnings) err.println("WARNING. " + warning);
            out.println("CoverM genome mean completed in " + o.get("out"));
            return 0;
        } catch (NoSuchFileException | AccessDeniedException e) {
            err.println("WARNING. ANALYSIS SKIPPED (SKIP3). " + e + ". Supply readable input files and a writable output parent.");
            return 3;
        } catch (Exception e) {
            err.println("ERROR. ANALYSIS FAILED (FAIL2). " + e.getMessage()
                    + ". Check BAM order, integrity, NM tags, group names and options. Choose a new output directory. See coverm --help.");
            return 2;
        }
    }
}
