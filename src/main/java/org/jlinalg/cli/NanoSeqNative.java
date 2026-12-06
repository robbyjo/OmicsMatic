/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.ChiSquare;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Numerical SNV burden and substitution tables from the NanoSeq 3.5.5 result schema. */
final class NanoSeqNative {
    private static final String BASES = "ACGT";
    private static final List<String> CONTEXTS = contexts();
    private static final Map<String, Integer> CHANNELS = channels();
    // Absolute human genomic opportunities specified by nanoseq_results_plotter.R, ordered by CONTEXTS.
    private static final long[] HUMAN = {
        115415924, 66550070, 14381094, 92058521, 117976329, 76401029, 105094288, 142651503,
        105547494, 75238490, 15801067, 101628641, 73791042, 96335416, 115950255, 114180747,
        82414099, 68090507, 13621251, 80004082, 64915540, 54055728, 86012414, 83421918,
        112085858, 88336615, 12630597, 126566213, 119020255, 112827451, 108406418, 219915599
    };
    private static final CSVFormat CSV = CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get();

    private NanoSeqNative() {}

    static Map<String, Object> efficiency(Map<String, String> options, Path products) throws IOException {
        return NanoSeqEfficiency.write(options, products);
    }

    private static List<String> contexts() {
        List<String> result = new ArrayList<>();
        for (char left : BASES.toCharArray()) {
            for (char center : "CT".toCharArray()) {
                for (char right : BASES.toCharArray()) result.add("" + left + center + right);
            }
        }
        return List.copyOf(result);
    }

    private static Map<String, Integer> channels() {
        Map<String, Integer> result = new LinkedHashMap<>();
        for (String substitution : List.of("CA", "CG", "CT", "TA", "TC", "TG")) {
            for (String context : CONTEXTS) {
                if (context.charAt(1) == substitution.charAt(0)) {
                    result.put(context + ">" + substitution.charAt(1), result.size());
                }
            }
        }
        return result;
    }

    /** Products is the private stage provided by the CLI transaction. */
    static Map<String, Object> burden(Map<String, String> options, Path products) throws IOException {
        Counts burden = counts(input(options, "burdens"));
        if (!burden.hasUnmaskedReference) {
            throw new IOException("No unmasked reference category in --burdens. Check the caller's reference coverage and mask.");
        }
        Map<String, Long> opportunities = opportunities(input(options, "contexts"));
        Spectrum spectrum = variants(input(options, "variants"));
        long[] genome = options.containsKey("genome-contexts") ? genome(input(options, "genome-contexts")) : HUMAN;
        long total = 0;
        for (long count : opportunities.values()) total = Math.addExact(total, count);
        long genomeTotal = Arrays.stream(genome).reduce(0, Math::addExact);
        Map<String, Double> ratios = new LinkedHashMap<>();
        int index = 0;
        for (var entry : opportunities.entrySet()) {
            // R divides these vectors by position and then assigns the opportunity-vector names.
            double ratio = (entry.getValue() / (double) total) / (genome[index++] / (double) genomeTotal);
            ratios.put(entry.getKey(), ratio);
        }
        List<String> warnings = new ArrayList<>();
        if (!new ArrayList<>(opportunities.keySet()).equals(CONTEXTS)) {
            warnings.add("Unmasked contexts first appeared outside the genomic reference order. NanoSeq 3.5.5 pairs these vectors by position. Inspect trint_counts_and_ratio2genome.tsv when interpreting genomic corrections.");
        }
        if (ratios.values().stream().anyMatch(ratio -> !Double.isFinite(ratio) || ratio == 0.0)) {
            warnings.add("Some trinucleotide opportunities give zero or nonfinite genome ratios. Corrected values retain undefined or infinite results. Check the input coverage and the genomic background before interpreting them.");
        }
        if (burden.unmaskedVariants() != spectrum.unmasked || total != burden.unmaskedTotal()) {
            warnings.add("The unmasked totals in the three source tables differ. Check that all tables came from the same ordered caller files. Each output uses the denominator of its original calculation.");
        }
        if (spectrum.unmasked == 0) {
            warnings.add("Zero unmasked variant observations. The correction factor for the Poisson interval is undefined. A positive unmasked variant total in burdens.csv is required for the two profile tables.");
        }
        if (burden.unmaskedVariants() > 0) writeProfiles(products, opportunities, ratios, spectrum);
        double corrected = 0;
        for (var entry : CHANNELS.entrySet()) {
            corrected += spectrum.all[entry.getValue()] / ratios.get(entry.getKey().substring(0, 3));
        }
        double observedRate = spectrum.unmasked / (double) total;
        double correctionFactor = (corrected / total) / observedRate;
        try (BufferedWriter output = Files.newBufferedWriter(products.resolve("mut_burden.tsv"))) {
            row(output, "muts", "total", "burden", "burden_lci", "burden_uci");
            row(output, "observed", spectrum.unmasked, total, observedRate,
                    lower(spectrum.unmasked) / total, upper(spectrum.unmasked) / total);
            row(output, "corrected", corrected, total, corrected / total,
                    lower(spectrum.unmasked) * correctionFactor / total, upper(spectrum.unmasked) * correctionFactor / total);
        }
        try (BufferedWriter output = Files.newBufferedWriter(products.resolve("obs_burdens.pre_vs_post_masking.tsv"))) {
            row(output, "subs", "total", "burden", "burden_lci", "burden_uci");
            writeMaskRow(output, "masked", burden.unmaskedVariants(), burden.unmaskedTotal());
            writeMaskRow(output, "unmasked", Math.addExact(burden.unmaskedVariants(), burden.values[1][1]),
                    Math.addExact(burden.unmaskedTotal(), Math.addExact(burden.values[1][0], burden.values[1][1])));
        }
        return Map.of("variant_rows", spectrum.rows, "unmasked_variant_observations", spectrum.unmasked,
                "unique_unmasked_substitutions", Arrays.stream(spectrum.unique).sum(), "unmasked_opportunities", total,
                "profile_tables_written", burden.unmaskedVariants() > 0, "warnings", warnings);
    }

    private static Path input(Map<String, String> options, String name) {
        return Path.of(FollowupSupport.required(options, name));
    }

    private static void writeProfiles(Path out, Map<String, Long> opportunities, Map<String, Double> ratios,
                                      Spectrum spectrum) throws IOException {
        try (BufferedWriter counts = Files.newBufferedWriter(out.resolve("trint_counts_and_ratio2genome.tsv"))) {
            row(counts, "tri_bg", "ratio2genome");
            for (var entry : opportunities.entrySet()) row(counts, entry.getKey(), entry.getValue(), ratios.get(entry.getKey()));
        }
        try (BufferedWriter profile = Files.newBufferedWriter(out.resolve("trint_subs_obs_corrected.tsv"))) {
            row(profile, "trint_subst_obs", "trint_onto_genome");
            for (var entry : CHANNELS.entrySet()) {
                long unique = spectrum.unique[entry.getValue()];
                row(profile, entry.getKey(), unique, unique / ratios.get(entry.getKey().substring(0, 3)));
            }
        }
    }

    private static double lower(long events) {
        return events == 0 ? 0.0 : ChiSquare.quantile(0.025, 2.0 * events, true, false) * 0.5;
    }

    private static double upper(long events) {
        return ChiSquare.quantile(0.975, 2.0 * (events + 1.0), true, false) * 0.5;
    }

    private static void writeMaskRow(BufferedWriter output, String label, long count, long total) throws IOException {
        row(output, label, count, total, count / (double) total, lower(count) / total, upper(count) / total);
    }

    private static void row(BufferedWriter output, Object... values) throws IOException {
        // R write.table uses row.names=TRUE, col.names=TRUE, i.e. one fewer field in the header.
        for (int i = 0; i < values.length; i++) {
            if (i != 0) output.write('\t');
            Object value = values[i];
            if (value instanceof Double d && !Double.isFinite(d)) {
                output.write(Double.isNaN(d) ? "NA" : d > 0 ? "Inf" : "-Inf");
            } else output.write(value.toString());
        }
        output.write('\n');
    }

    private static final class Counts {
        final long[][] values = new long[2][2];
        boolean hasUnmaskedReference;
        long unmaskedVariants() { return values[0][1]; }
        long unmaskedTotal() { return Math.addExact(values[0][0], values[0][1]); }
    }

    private static Counts counts(Path file) throws IOException {
        Counts result = new Counts();
        try (BufferedReader in = FollowupSupport.textReader(file); CSVParser csv = CSV.parse(in)) {
            require(csv, file, "ismasked", "isvariant", "count");
            for (CSVRecord record : csv) {
                int mask = flag(record, "ismasked"), variant = flag(record, "isvariant");
                result.values[mask][variant] = Math.addExact(result.values[mask][variant], number(record, "count"));
                if (mask == 0 && variant == 0) result.hasUnmaskedReference = true;
            }
        }
        return result;
    }

    private static Map<String, Long> opportunities(Path file) throws IOException {
        Map<String, Long> result = new LinkedHashMap<>();
        try (BufferedReader in = FollowupSupport.textReader(file); CSVParser csv = CSV.parse(in)) {
            require(csv, file, "pyrcontext", "ismasked", "count");
            for (CSVRecord record : csv) {
                String context = record.get("pyrcontext");
                if (!CONTEXTS.contains(context)) throw new IOException("Invalid pyrcontext in " + file + ": " + context);
                long count = number(record, "count");
                if (flag(record, "ismasked") == 0) result.merge(context, count, Math::addExact);
            }
        }
        for (String context : CONTEXTS) result.putIfAbsent(context, 0L);
        return result;
    }

    private record Site(String chromosome, long start, int channel) {}
    private static final class Spectrum {
        final long[] all = new long[96], unique = new long[96];
        long rows, unmasked;
    }

    private static Spectrum variants(Path file) throws IOException {
        Spectrum result = new Spectrum();
        Set<Site> seen = new HashSet<>();
        try (BufferedReader in = FollowupSupport.textReader(file); CSVParser csv = CSV.parse(in)) {
            require(csv, file, "chrom", "chromStart", "pyrsub", "ismasked");
            for (CSVRecord record : csv) {
                String chromosome = record.get("chrom"), substitution = record.get("pyrsub");
                Integer channel = CHANNELS.get(substitution);
                if (chromosome.isBlank() || channel == null) {
                    throw new IOException("Invalid chromosome or SBS96 pyrsub in " + file + " at record " + record.getRecordNumber());
                }
                // setkey(pyrkey) is stable for equal keys. The first row supplies the mask for unique-site profiles.
                boolean first = seen.add(new Site(chromosome, number(record, "chromStart"), channel));
                result.rows++;
                if (flag(record, "ismasked") == 0) {
                    result.unmasked++;
                    result.all[channel]++;
                    if (first) result.unique[channel]++;
                }
            }
        }
        return result;
    }

    private static long[] genome(Path file) throws IOException {
        Map<String, Long> values = new HashMap<>();
        try (BufferedReader input = FollowupSupport.textReader(file)) {
            String line;
            while ((line = input.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || !CONTEXTS.contains(fields[0]) || values.containsKey(fields[0])) {
                    throw new IOException("Provide one tab-separated trinucleotide and absolute count per line in --genome-contexts: " + line);
                }
                values.put(fields[0], nonnegative(fields[1], "genomic context " + fields[0]));
            }
        }
        long[] ordered = new long[CONTEXTS.size()];
        if (values.size() != ordered.length) throw new IOException("--genome-contexts needs all 32 pyrimidine trinucleotides.");
        for (int i = 0; i < ordered.length; i++) ordered[i] = values.get(CONTEXTS.get(i));
        if (Arrays.stream(ordered).reduce(0, Math::addExact) < 1_000_000) {
            throw new IOException("--genome-contexts requires absolute counts summing to at least 1,000,000 in NanoSeq 3.5.5.");
        }
        return ordered;
    }

    private static void require(CSVParser csv, Path file, String... fields) throws IOException {
        for (String field : fields) {
            if (!csv.getHeaderMap().containsKey(field)) throw new IOException(file + " is missing column " + field);
        }
    }

    private static int flag(CSVRecord record, String field) throws IOException {
        String value = record.get(field);
        if (value.equals("0")) return 0;
        if (value.equals("1")) return 1;
        throw new IOException(field + " must be 0 or 1 at record " + record.getRecordNumber());
    }

    private static long number(CSVRecord record, String field) throws IOException {
        return nonnegative(record.get(field), field + " at record " + record.getRecordNumber());
    }

    private static long nonnegative(String value, String label) throws IOException {
        try {
            long result = Long.parseLong(value);
            if (result >= 0) return result;
        } catch (NumberFormatException ignored) {
            // The message below includes the source field and record.
        }
        throw new IOException("Expected a nonnegative integer for " + label + ", got " + value);
    }
}
