/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HexFormat;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPInputStream;
import org.jlinalg.genetics.InterveneIntersections;
import org.jlinalg.genetics.InterveneIntersections.BedRow;
import org.jlinalg.plot.IntervenePlots;

/** Intervene 0.6.5 genomic Venn and UpSet operations. */
final class InterveneCli {
    private InterveneCli() { }
    private static final String HELP = """
        Usage: intervene {venn|upset} -i A.bed B.bed [...] [-o NEW_DIR]
          --names A,B,... | --filenames       Label ordered, tab-delimited BED inputs (plain or gzip).
          --type genomic                     Default, BEDTools unstranded one-base overlap.
          --save-overlaps [--overlap-thresh N]  Write qualifying original rows under sets/ (default N=1).
          --project NAME --figtype pdf|svg|png  Default Intervene; default PDF.
          --figsize WIDTH HEIGHT --dpi N      Figure size in inches; raster resolution defaults to 300.
          venn: 2..6 sets; --colors #RRGGBB,... --fontsize N --title TEXT
          upset: 2..20 sets; --order freq|degree --ninter N --showzero (default freq, 30, positive only)

        The ordered first included set supplies complete records, including duplicate peaks.
        A record must overlap every included set and none of the excluded sets. Each intersection
        may involve different regions within that record. The complete mask table is intersections.tsv.
        The output directory must be new. The default is Intervene_results.
        SKIP3: supply the missing or unreadable BED input. FAIL2: correct the reported options,
        malformed BED or output problem, then rerun in a new directory.
        """;
    private record Options(String mode, List<Path> files, List<String> labels, Path out, String project,
            boolean save, int threshold, String format, String order, int ninter, boolean showZero,
            int width, int height, int dpi, int font, List<Color> colors, String title) { }

    private static final class MissingBed extends IOException {
        private static final long serialVersionUID = 1L;
        MissingBed(Path path, IOException cause) { super("BED input " + path + ": " + cause.getMessage(), cause); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        if (Arrays.equals(args, new String[]{"--version"})) { out.println("Intervene 0.6.5 genomic operations (native Java)"); return 0; }
        try {
            Options options = parse(args);
            int[] status = {0};
            FollowupSupport.transaction(Map.of("out", options.out().toString()), "intervene-" + options.mode(), (stage, manifest) -> {
                manifest.put("source_version", "0.6.5");
                manifest.put("arguments", List.of(args));
                try {
                    generate(options, stage, manifest);
                    manifest.put("analysis_status", "completed");
                } catch (IOException | IllegalArgumentException problem) {
                    status[0] = problem instanceof MissingBed ? 3 : 2;
                    try (var partials = Files.list(stage)) {
                        for (Path partial : partials.toList()) PredictDbTraining.remove(partial);
                    }
                    String action = status[0] == 3 ? "SKIP3. Supply each listed BED input in readable form" :
                            "FAIL2. Correct the reported BED, plot options or output path";
                    String warning = action + ", then retry with a fresh output directory. " + problem.getMessage();
                    Files.writeString(stage.resolve("WARNINGS.md"), warning + "\n");
                    manifest.put("analysis_status", status[0] == 3 ? "skipped" : "failed");
                    err.println(warning);
                }
            });
            if (status[0] == 0) out.println("Wrote Intervene results to " + options.out());
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See intervene --help and choose a new output directory.");
            return 2;
        }
    }

    private static Options parse(String[] args) {
        String mode = args[0];
        boolean venn = mode.equals("venn");
        if (!venn && !mode.equals("upset")) throw new IllegalArgumentException("Choose venn or upset");
        var tokens = new ArrayList<String>();
        for (int i = 1; i < args.length; i++) {
            int eq = args[i].indexOf('=');
            if (args[i].startsWith("--") && eq > 2) {
                tokens.add(args[i].substring(0, eq)); tokens.add(args[i].substring(eq + 1));
            } else tokens.add(args[i]);
        }
        var values = new HashMap<String, List<String>>();
        Set<String> flags = Set.of("--filenames", "--save-overlaps", "--showzero");
        Set<String> common = Set.of("--input", "--output", "--names", "--filenames", "--type", "--project", "--save-overlaps",
                "--overlap-thresh", "--figtype", "--figsize", "--dpi");
        Set<String> specific = venn ? Set.of("--fontsize", "--colors", "--title") : Set.of("--ninter", "--showzero", "--order");
        for (int i = 0; i < tokens.size();) {
            String key = tokens.get(i++);
            if (key.equals("-i")) key = "--input";
            if (key.equals("-o") || key.equals("--out")) key = "--output";
            if (!common.contains(key) && !specific.contains(key)) throw new IllegalArgumentException("Unsupported " + mode + " option " + key);
            var arguments = new ArrayList<String>();
            if (values.putIfAbsent(key, arguments) != null) throw new IllegalArgumentException("Repeated option " + key);
            if (flags.contains(key)) continue;
            if (key.equals("--input")) {
                while (i < tokens.size() && !tokens.get(i).startsWith("-")) arguments.add(tokens.get(i++));
            } else {
                int count = key.equals("--figsize") ? 2 : 1;
                for (int j = 0; j < count; j++) {
                    if (i == tokens.size() || tokens.get(i).startsWith("--")) throw new IllegalArgumentException("Missing value for " + key);
                    arguments.add(tokens.get(i++));
                }
            }
        }
        var files = values.getOrDefault("--input", List.of()).stream().map(Path::of).toList();
        int max = venn ? 6 : InterveneIntersections.MAX_SETS;
        if (files.size() < 2 || files.size() > max) throw new IllegalArgumentException("Require 2.." + max + " ordered BED files");
        if (!value(values, "--type", "genomic").equals("genomic")) throw new IllegalArgumentException("Only genomic BED input is supported");
        var labels = values.containsKey("--names") && !values.containsKey("--filenames")
                ? Arrays.asList(value(values, "--names", "").split(",", -1))
                : files.stream().map(path -> {
                    String name = path.getFileName().toString();
                    int end = name.lastIndexOf('.');
                    return end > 0 ? name.substring(0, end) : name;
                }).toList();
        if (labels.size() != files.size() || labels.stream().distinct().count() != labels.size())
            throw new IllegalArgumentException("Provide a distinct label for each input BED in order");
        labels.forEach(InterveneCli::checkName);
        String project = value(values, "--project", "Intervene");
        checkName(project);
        String format = value(values, "--figtype", "pdf"), order = value(values, "--order", "freq");
        if (!Set.of("pdf", "svg", "png").contains(format) || !Set.of("freq", "degree").contains(order))
            throw new IllegalArgumentException("Select a supported figtype (pdf/svg/png) and order (freq/degree)");
        var size = values.getOrDefault("--figsize", venn ? List.of("12", "12") : List.of("14", "8"));
        var colors = new ArrayList<Color>();
        if (values.containsKey("--colors")) {
            for (String color : value(values, "--colors", "").split(",", -1)) {
                if (!color.matches("#[0-9A-Fa-f]{6}")) throw new IllegalArgumentException("Supply Venn colors as comma-separated #RRGGBB values");
                colors.add(Color.decode(color));
            }
            if (colors.size() != files.size()) throw new IllegalArgumentException("Specify one color for each BED set");
        }
        return new Options(mode, files, List.copyOf(labels), Path.of(value(values, "--output", "Intervene_results")), project,
                values.containsKey("--save-overlaps"), number(value(values, "--overlap-thresh", "1"), 0, "overlap threshold"),
                format, order, number(value(values, "--ninter", "30"), 1, "displayed intersection count"), values.containsKey("--showzero"),
                number(size.get(0), 1, "width"), number(size.get(1), 1, "height"), number(value(values, "--dpi", "300"), 1, "dpi"),
                number(value(values, "--fontsize", "14"), 1, "font size"), List.copyOf(colors), value(values, "--title", ""));
    }

    private static String value(Map<String, List<String>> values, String key, String fallback) {
        return values.containsKey(key) ? values.get(key).get(0) : fallback;
    }
    private static int number(String raw, int minimum, String label) {
        try {
            int value = Integer.parseInt(raw);
            if (value >= minimum) return value;
        } catch (NumberFormatException invalid) { /* diagnostic below names the option */ }
        throw new IllegalArgumentException("Invalid " + label + " (minimum " + minimum + "): " + raw);
    }
    private static void checkName(String name) {
        if (name.isBlank() || name.equals(".") || name.equals("..") || name.chars().anyMatch(c -> Character.isISOControl(c) ||
                "/\\&=,:*?\"<>|".indexOf(c) >= 0)) throw new IllegalArgumentException("Unsafe or ambiguous file/set name: " + name);
    }

    private static List<BedRow> read(Path path, String label, List<Map<String,Object>> provenance) throws Exception {
        var digest = MessageDigest.getInstance("SHA-256");
        var rows = new ArrayList<BedRow>();
        int columns = -1;
        var chromosomes = new HashMap<String, String>();
        try (var source = new BufferedInputStream(new DigestInputStream(Files.newInputStream(path), digest))) {
            source.mark(2);
            boolean gzip = source.read() == 0x1f && source.read() == 0x8b;
            source.reset();
            try (InputStream input = gzip ? new GZIPInputStream(source) : source;
                    var reader = new BufferedReader(new InputStreamReader(input, StandardCharsets.UTF_8.newDecoder()))) {
                String line; int ordinal = 0;
                while ((line = reader.readLine()) != null) {
                    ordinal++;
                    if (line.isBlank() || line.startsWith("#") || line.equals("track") || line.startsWith("track ")
                            || line.startsWith("browser ")) continue;
                    String[] fields = line.split("\t", -1);
                    if (fields.length < 3 || (columns >= 0 && fields.length != columns))
                        throw new IOException(path + ":" + ordinal + " requires a consistent tab-delimited BED field count >=3");
                    try {
                        long start = Long.parseLong(fields[1]), end = Long.parseLong(fields[2]);
                        String chrom = chromosomes.computeIfAbsent(fields[0], key -> key);
                        String encoded = line;
                        if (!Long.toString(start).equals(fields[1]) || !Long.toString(end).equals(fields[2])) {
                            fields[1] = Long.toString(start); fields[2] = Long.toString(end);
                            encoded = String.join("\t", fields);
                        }
                        rows.add(BedRow.of(chrom, start, end, encoded));
                        columns = fields.length;
                    } catch (IllegalArgumentException malformed) {
                        throw new IOException(path + ":" + ordinal + " invalid genomic BED record: " + malformed.getMessage(), malformed);
                    }
                }
            }
        } catch (AccessDeniedException | NoSuchFileException unavailable) {
            throw new MissingBed(path, unavailable);
        }
        provenance.add(Map.of("path", path.toAbsolutePath().normalize().toString(), "set", label, "records", rows.size(),
                "sha256", HexFormat.of().formatHex(digest.digest())));
        return rows;
    }

    private static void generate(Options o, Path stage, Map<String,Object> manifest) throws Exception {
        var inputs = new ArrayList<List<BedRow>>(); var provenance = new ArrayList<Map<String,Object>>();
        for (int i = 0; i < o.files.size(); i++) inputs.add(read(o.files.get(i), o.labels.get(i), provenance));
        manifest.put("ordered_inputs", provenance);
        var result = InterveneIntersections.compute(inputs);
        long[] counts = result.counts();
        String stem = o.project + "_" + o.mode;
        try (var table = Files.newBufferedWriter(stage.resolve("intersections.tsv"));
             var expression = o.mode.equals("upset") ? Files.newBufferedWriter(stage.resolve(stem + "_combinations.txt")) : null) {
            table.write("mask\tsets\tcount\n");
            if (expression != null) expression.write("You can go to Intervene Shiny App https://asntech.shinyapps.io/intervene/ and copy/paste the following intersection data to get more interactive figures.\n\n");
            for (int mask = 1; mask < counts.length; mask++) {
                String binary = Integer.toBinaryString(mask);
                binary = "0".repeat(inputs.size() - binary.length()) + binary;
                var names = new ArrayList<String>();
                for (int i = 0; i < inputs.size(); i++) if (binary.charAt(i) == '1') names.add(o.labels.get(i));
                String sets = String.join("&", names);
                table.write(binary + "\t" + sets + "\t" + counts[mask] + "\n");
                if (expression != null) expression.write((mask == 1 ? "" : ",") + sets + "=" + counts[mask]);
                if (o.save && counts[mask] >= o.threshold) {
                    Path directory = Files.createDirectories(stage.resolve("sets"));
                    try (var bed = Files.newBufferedWriter(directory.resolve(binary + "_" + String.join("_", names) + ".bed"))) {
                        result.writeBed(mask, bed);
                    }
                }
            }
        }
        IntervenePlots.save(stage.resolve(stem + "." + o.format), o.mode, o.labels, counts, o.order, o.ninter,
                o.showZero, o.width, o.height, o.dpi, o.font, o.colors, o.title);
    }
}
