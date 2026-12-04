/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.function.UnaryOperator;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Native gsMap v1.73.8 annotated spot aggregation. */
final class GsMapCauchyCli {
    private record Section(Path ldsc, Path obs) {}
    private record Spot(String id, double p) {}
    private enum SectionType { EMPTY, EMPTY_OBJECT, INTEGER, FLOAT }
    private static final Set<String> MISSING = Set.of("", "#N/A", "#N/A N/A", "#NA", "-1.#IND",
        "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN",
        "None", "n/a", "nan", "null");
    private static final Pattern INTEGER = Pattern.compile("[+-]?[0-9]+");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");
    private static final String HELP = """
        gsmap-cauchy --annotation NAME --section LDSC.csv.gz OBS.h5ad [--section LDSC.csv.gz OBS.tsv ...] --out RESULT.csv.gz
        Each gsMap gzip CSV requires spot and p. Sections are pooled in argument order.
        For H5AD, NAME selects an obs annotation. An exported UTF-8 TSV can instead contain
        spot (or obs_id) and NAME. TSV identifiers and labels are literal text; an empty label is missing.
        Writes gzip CSV with annotation,p_cauchy,p_median. The median uses all original p-values.
        Warnings go to stderr. On failure, check the reported input or annotation before rerunning.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String annotation = null;
            Path output = null;
            List<Section> sections = new ArrayList<>();
            for (int i = 0; i < args.length; i++) {
                switch (args[i]) {
                    case "--annotation" -> annotation = value(args, ++i);
                    case "--out" -> output = Path.of(value(args, ++i));
                    case "--section" -> sections.add(new Section(Path.of(value(args, ++i)), Path.of(value(args, ++i))));
                    default -> throw new IllegalArgumentException("Unknown gsmap-cauchy option: " + args[i]);
                }
            }
            if (annotation == null || annotation.isBlank() || output == null || sections.isEmpty())
                throw new IllegalArgumentException("Supply --annotation, at least one --section, and --out (see --help).");
            Map<String, List<Double>> groups = new LinkedHashMap<>();
            var types = java.util.EnumSet.noneOf(SectionType.class);
            for (Section section : sections) {
                if (sameFile(output, section.ldsc()) || sameFile(output, section.obs()))
                    throw new IllegalArgumentException("Choose an output path distinct from both section inputs.");
                types.add(aggregateSection(section, annotation, groups));
            }
            // pandas 2.2.3 concat keeps integer values as Python objects in this combination.
            if (types.contains(SectionType.EMPTY_OBJECT) && types.contains(SectionType.INTEGER)
                    && !types.contains(SectionType.FLOAT))
                throw new IllegalArgumentException("Cannot compute log10 on the pooled object-dtype p column.");
            List<GsMapCauchy.Result> results = new ArrayList<>();
            for (var group : groups.entrySet()) results.add(GsMapCauchy.combine(group.getKey(), group.getValue(), err));
            results.sort(Comparator.comparingDouble(GsMapCauchy.Result::cauchy));
            write(output.toAbsolutePath(), results);
            out.println("Wrote " + results.size() + " annotations to " + output);
            return 0;
        } catch (Exception e) {
            err.println("ERROR: gsmap-cauchy: " + e.getMessage());
            return 2;
        }
    }

    private static boolean sameFile(Path output, Path input) throws IOException {
        return output.toAbsolutePath().normalize().equals(input.toAbsolutePath().normalize())
                || Files.exists(output) && Files.isSameFile(output, input);
    }

    private static String value(String[] args, int i) {
        if (i >= args.length || args[i].startsWith("--")) throw new IllegalArgumentException("Missing option value.");
        return args[i];
    }

    private static CSVFormat table(char delimiter) {
        return CSVFormat.DEFAULT.builder().setDelimiter(delimiter).setHeader().setSkipHeaderRecord(true)
                .setAllowMissingColumnNames(true).get();
    }

    private static int required(CSVParser parser, String name) {
        int index = parser.getHeaderNames().indexOf(name);
        if (index < 0) throw new IllegalArgumentException("Missing required column: " + name);
        return index;
    }

    private static String cell(CSVRecord row, int index) {
        return index < row.size() ? row.get(index) : "";
    }

    private static Map<String, String> readObs(Path path, String name) throws IOException {
        if (path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".h5ad")) return GsMapObs.read(path, name);
        try (BufferedReader input = Files.newBufferedReader(path, StandardCharsets.UTF_8);
             CSVParser parser = table('\t').parse(input)) {
            int id = parser.getHeaderNames().contains("spot") ? required(parser, "spot") : required(parser, "obs_id");
            int label = required(parser, name);
            Map<String, String> result = new HashMap<>();
            for (CSVRecord row : parser) {
                String text = cell(row, label);
                GsMapObs.put(result, cell(row, id), text.isEmpty() ? null : text);
            }
            return result;
        }
    }

    private static SectionType aggregateSection(Section section, String annotation, Map<String, List<Double>> groups) throws IOException {
        List<Spot> spots = new ArrayList<>();
        boolean numericP = true, integerP = true;
        try (var compressed = new GZIPInputStream(Files.newInputStream(section.ldsc()));
             var input = new BufferedReader(new InputStreamReader(compressed, StandardCharsets.UTF_8));
             CSVParser csv = table(',').parse(input)) {
            int id = required(csv, "spot");
            int p = required(csv, "p");
            for (CSVRecord row : csv) {
                String rawP = cell(row, p);
                integerP &= INTEGER.matcher(rawP.trim()).matches();
                double value;
                try { value = pvalue(rawP); }
                catch (NumberFormatException e) {
                    // pandas retains the whole column as strings, including numeric-looking cells.
                    numericP = false;
                    value = Double.NaN;
                }
                spots.add(new Spot(cell(row, id), value));
            }
        }
        Map<String, String> obs = readObs(section.obs(), annotation);
        var normalized = spotType(spots);
        Map<String, List<Double>> common = new TreeMap<>(GsMapCauchyCli::compareCodepoints);
        for (Spot spot : spots) {
            String id = normalized.apply(spot.id());
            if (obs.containsKey(id)) common.computeIfAbsent(id, unused -> new ArrayList<>()).add(spot.p());
        }
        if (common.isEmpty()) return !numericP || spots.isEmpty() ? SectionType.EMPTY_OBJECT : SectionType.EMPTY;
        if (!numericP)
            throw new IllegalArgumentException("Cannot compute log10 on the nonnumeric p column in " + section.ldsc());
        for (var entry : common.entrySet())
            groups.computeIfAbsent(obs.get(entry.getKey()), unused -> new ArrayList<>()).addAll(entry.getValue());
        return integerP ? SectionType.INTEGER : SectionType.FLOAT;
    }

    // pandas infers the whole CSV spot column before the source calls astype(str).
    private static UnaryOperator<String> spotType(List<Spot> spots) {
        boolean missing = false, integer = true, numeric = true, bool = true;
        BigInteger min = BigInteger.ZERO, max = BigInteger.ZERO;
        for (Spot spot : spots) {
            String id = spot.id();
            if (MISSING.contains(id)) { missing = true; continue; }
            String s = id.trim();
            if (integer && INTEGER.matcher(s).matches()) {
                BigInteger n = new BigInteger(s);
                min = min.min(n); max = max.max(n);
            } else integer = false;
            numeric &= NUMBER.matcher(s).matches();
            bool &= "true".equalsIgnoreCase(id) || "false".equalsIgnoreCase(id);
        }
        if (integer && (min.bitLength() > 63 || max.bitLength() > (min.signum() < 0 ? 63 : 64))) numeric = false;
        if (integer && numeric && !missing) return s -> new BigInteger(s.trim()).toString();
        if (numeric) return s -> MISSING.contains(s) ? "nan" : pythonFloat(Double.parseDouble(s.trim()));
        if (bool) return s -> MISSING.contains(s) ? "nan" : Boolean.parseBoolean(s) ? "True" : "False";
        return s -> MISSING.contains(s) ? "nan" : s;
    }

    private static String pythonFloat(double x) {
        if (Double.isInfinite(x)) return x > 0 ? "inf" : "-inf";
        if (x == 0) return Double.doubleToRawLongBits(x) < 0 ? "-0.0" : "0.0";
        BigDecimal d = BigDecimal.valueOf(x).stripTrailingZeros();
        int exponent = d.precision() - d.scale() - 1;
        if (exponent >= -4 && exponent < 16) {
            String text = d.toPlainString();
            return d.scale() <= 0 ? text + ".0" : text;
        }
        return d.movePointLeft(exponent).toPlainString() + String.format(Locale.ROOT, "e%+03d", exponent);
    }

    private static double pvalue(String value) {
        if (MISSING.contains(value)) return Double.NaN;
        return switch (value.trim().toLowerCase(Locale.ROOT)) {
            case "+inf", "inf", "+infinity", "infinity" -> Double.POSITIVE_INFINITY;
            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(value);
        };
    }

    private static int compareCodepoints(String a, String b) {
        int i = 0, j = 0;
        while (i < a.length() && j < b.length()) {
            int x = a.codePointAt(i), y = b.codePointAt(j);
            if (x != y) return Integer.compare(x, y);
            i += Character.charCount(x); j += Character.charCount(y);
        }
        return Integer.compare(a.length() - i, b.length() - j);
    }

    private static void write(Path output, List<GsMapCauchy.Result> results) throws IOException {
        Files.createDirectories(output.getParent());
        Path temp = Files.createTempFile(output.getParent(), ".gsmap-cauchy-", ".tmp");
        try {
            try (var gzip = new GZIPOutputStream(Files.newOutputStream(temp));
                 var writer = new BufferedWriter(new OutputStreamWriter(gzip, StandardCharsets.UTF_8))) {
                writer.write("annotation,p_cauchy,p_median\n");
                for (var row : results) {
                    writer.write(CSVFormat.DEFAULT.format(row.annotation(), row.cauchy(),
                            Double.isNaN(row.median()) ? "" : row.median()));
                    writer.write('\n');
                }
            }
            try { Files.move(temp, output, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE); }
            catch (AtomicMoveNotSupportedException e) { Files.move(temp, output, StandardCopyOption.REPLACE_EXISTING); }
        } finally {
            Files.deleteIfExists(temp);
        }
    }

    private GsMapCauchyCli() {}
}
