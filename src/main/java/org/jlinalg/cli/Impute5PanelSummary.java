/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Summarize the imputation annotations released with population-level association results. */
final class Impute5PanelSummary {
    private Impute5PanelSummary() { }

    static final String HELP = """
            impute5 panel-summary --input FILE.tsv[.gz] --out NEW [--info-cutoff 0.8]
              Required literal headers: Panel, Phenotype, CHROM, GENPOS, ALLELE0, ALLELE1, A1FREQ, INFO.
              GENPOS is a positive one-based integer. A variant is the exact chromosome, position and
              ordered allele pair. Supply one genome build. A1FREQ refers to the published ALLELE1.
              sites.tsv retains source observations. summary.tsv counts observations and distinct variants
              overall, by panel, by trait and by panel/trait. Medians weight each observed row equally.
              Blank, NA and . numeric values are missing. INFO below, equal and above cutoff are separate.
            """;

    private static final List<String> FIELDS = List.of("Panel", "Phenotype", "CHROM", "GENPOS",
            "ALLELE0", "ALLELE1", "A1FREQ", "INFO");
    private static final Group ALL = new Group("ALL", "", "");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("input", "out", "info-cutoff"));
            return VariantScoreAnalysis.execute("IMPUTE5", "panel-summary", options, out, err,
                    (dir, manifest, warnings) -> summarize(options, dir, manifest));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See impute5 panel-summary --help.");
            return 2;
        }
    }

    private record Group(String scope, String panel, String trait) { }
    private record Site(String chr, long pos, String allele0, String allele1) { }
    private enum Status { BELOW, EQUAL, ABOVE, MISSING }

    private static final class Counts {
        final Set<Site> sites = new HashSet<>();
        final List<BigDecimal> infos = new ArrayList<>();
        final List<BigDecimal> frequencies = new ArrayList<>();
        final long[] status = new long[Status.values().length];
        long rows;

        void add(Site site, BigDecimal info, BigDecimal frequency, Status disposition) {
            rows++;
            sites.add(site);
            if (info != null) infos.add(info);
            if (frequency != null) frequencies.add(frequency);
            status[disposition.ordinal()]++;
        }
    }

    private static void summarize(Map<String,String> options, Path dir, Map<String,Object> manifest) throws IOException {
        Path input = Path.of(FollowupSupport.required(options, "input"));
        BigDecimal cutoff = probability(options.getOrDefault("info-cutoff", "0.8"), "--info-cutoff");
        if (cutoff == null) throw new IOException("Specify a nonmissing --info-cutoff between 0 and 1");
        Map<Group,Counts> groups = new LinkedHashMap<>();
        groups.put(ALL, new Counts());
        try (var reader = FollowupSupport.textReader(input);
             var sites = VariantScoreAnalysis.output(dir, "sites.tsv", "input_row", "Panel", "Phenotype", "CHROM",
                     "GENPOS", "ALLELE0", "ALLELE1", "A1FREQ", "INFO", "info_cutoff_status")) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Missing tab-separated header");
            var header = first.split("\t", -1);
            Map<String,Integer> byName = new HashMap<>();
            for (int i = 0; i < header.length; i++) {
                if (header[i].isBlank() || byName.put(header[i], i) != null)
                    throw new IOException("Blank or duplicate header at column " + (i + 1));
            }
            int[] index = new int[FIELDS.size()];
            for (int i = 0; i < FIELDS.size(); i++) {
                Integer column = byName.get(FIELDS.get(i));
                if (column == null) throw new IOException("Missing required column " + FIELDS.get(i));
                index[i] = column;
            }
            long row = 0;
            String line;
            while ((line = reader.readLine()) != null) {
                row++;
                String[] cells = line.split("\t", -1);
                if (cells.length != header.length) throw new IOException("Wrong number of columns at input row " + row);
                String[] fields = new String[index.length];
                for (int i = 0; i < index.length; i++) fields[i] = cells[index[i]];
                for (int i = 0; i < 6; i++) {
                    if (fields[i].isBlank() || fields[i].equals(".") || !fields[i].equals(fields[i].strip()))
                        throw new IOException("Missing or whitespace-padded " + FIELDS.get(i) + " at input row " + row);
                }
                long pos;
                try {
                    pos = Long.parseLong(fields[3]);
                    if (pos < 1 || !Long.toString(pos).equals(fields[3])) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw new IOException("GENPOS must be a positive integer in canonical decimal form at input row " + row);
                }
                if (fields[4].equals(fields[5])) throw new IOException("Identical alleles at input row " + row);
                Site site = new Site(fields[2], pos, fields[4], fields[5]);
                BigDecimal frequency = probability(fields[6], "A1FREQ at input row " + row);
                BigDecimal info = probability(fields[7], "INFO at input row " + row);
                Status status = classify(info, cutoff);
                sites.printRecord(row, fields[0], fields[1], fields[2], fields[3], fields[4], fields[5],
                        fields[6], fields[7], status);
                for (Group group : List.of(ALL, new Group("PANEL", fields[0], ""), new Group("TRAIT", "", fields[1]),
                        new Group("PANEL_TRAIT", fields[0], fields[1]))) {
                    groups.computeIfAbsent(group, k -> new Counts()).add(site, info, frequency, status);
                }
            }
        }
        try (var report = VariantScoreAnalysis.output(dir, "summary.tsv", "scope", "panel", "trait", "observations",
                "distinct_variants", "info_below", "info_equal", "info_above", "info_missing", "median_info",
                "a1freq_observed", "median_a1freq")) {
            for (var entry : groups.entrySet()) {
                var group = entry.getKey();
                var counts = entry.getValue();
                report.printRecord(group.scope(), group.panel(), group.trait(), counts.rows, counts.sites.size(),
                        counts.status[Status.BELOW.ordinal()], counts.status[Status.EQUAL.ordinal()],
                        counts.status[Status.ABOVE.ordinal()], counts.status[Status.MISSING.ordinal()],
                        median(counts.infos), counts.frequencies.size(), median(counts.frequencies));
            }
        }
        manifest.put("info_cutoff", cutoff.toString());
        manifest.put("input_observations", groups.get(ALL).rows);
        manifest.put("variant_key", List.of("CHROM","GENPOS","ALLELE0","ALLELE1"));
    }

    private static BigDecimal probability(String text, String field) throws IOException {
        if (text.isEmpty() || text.equals("NA") || text.equals(".")) return null;
        try {
            BigDecimal number = new BigDecimal(text);
            if (number.signum() >= 0 && number.compareTo(BigDecimal.ONE) <= 0) return number;
        } catch (NumberFormatException ex) {
            // Include the source field and row in the diagnostic.
        }
        throw new IOException("Expected a finite decimal in [0,1] for " + field);
    }

    private static Status classify(BigDecimal info, BigDecimal cutoff) {
        if (info == null) return Status.MISSING;
        int cmp = info.compareTo(cutoff);
        if (cmp == 0) return Status.EQUAL;
        return cmp < 0 ? Status.BELOW : Status.ABOVE;
    }

    private static String median(List<BigDecimal> values) {
        if (values.isEmpty()) return "NA";
        values.sort(null);
        int mid = values.size() / 2;
        BigDecimal value = values.get(mid);
        if (values.size() % 2 == 0) value = value.add(values.get(mid - 1)).divide(BigDecimal.valueOf(2));
        return value.stripTrailingZeros().toString();
    }
}
