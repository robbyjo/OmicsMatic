/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.NlmeModel.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Explicit numeric designs or one of the three published P155 data layouts. */
record NlmeTable(String name, List<String> terms, List<Row> rows, RandomEffect random) {
    private static final List<String> TWO = List.of("Cas-9 control", "HNF4g KO");
    private static final List<String> THREE = List.of("Cas-9 Vehicle", "Cas-9 GSK", "HNF4G-KO-Vehicle", "HNF4G-KO-GSK");
    private static final List<String> FOUR = List.of("Cas-9", "Cas-9-FOXA1", "HNF4G-EV", "HNF4G+FOXA1");

    static NlmeTable read(Path path, Map<String,String> opts) throws IOException {
        String profile = opts.getOrDefault("profile", "design").toLowerCase(Locale.ROOT);
        boolean study = !profile.equals("design");
        if (study && (opts.containsKey("random") || opts.containsKey("reduced")))
            throw new IOException("Study profiles fix the random effects and comparison. Use --profile design for alternatives");
        List<String> levels = switch (profile) {
            case "fig2f" -> TWO;
            case "fig3g" -> THREE;
            case "fig4a" -> FOUR;
            case "design" -> List.of();
            default -> throw new IOException("Choose --profile design, fig2f, fig3g or fig4a");
        };
        RandomEffect random = switch (profile) {
            case "fig2f" -> RandomEffect.INTERCEPT;
            case "fig3g" -> RandomEffect.BOTH;
            case "fig4a" -> RandomEffect.SLOPE;
            default -> switch (opts.getOrDefault("random", "intercept")) {
                case "intercept" -> RandomEffect.INTERCEPT;
                case "slope" -> RandomEffect.SLOPE;
                case "both" -> RandomEffect.BOTH;
                default -> throw new IOException("Choose --random intercept, slope or both");
            };
        };
        var rows = new ArrayList<Row>();
        var groups = new HashMap<String,String>();
        List<String> terms;
        try (var in = open(path, "subject", "time")) {
            var header = in.getHeaderNames();
            if (header.size() < 4 || !header.subList(0, 2).equals(List.of("subject", "time"))
                    || header.stream().anyMatch(NlmeTable::invalid))
                throw new IOException("Use subject time response followed by numeric fixed terms. Check nlme --help");
            if (study) {
                var expected = new ArrayList<>(List.of("subject", "time", "volume", "group"));
                if (profile.equals("fig3g")) expected.addAll(List.of("x1", "x2", "x3", "x4", "x5"));
                if (!expected.equals(header)) throw new IOException("Expected study columns " + expected);
            } else if (!header.get(2).equals("response")) throw new IOException("Third column must be response");
            terms = switch (profile) {
                case "fig2f" -> List.of("intercept", "ko", "day", "ko_day");
                case "fig4a" -> List.of("x1", "x2", "x3", "x4");
                default -> List.copyOf(header.subList(study ? 4 : 3, header.size()));
            };
            for (var record : in) {
                String id = field(record, "subject");
                if (invalid(id)) throw new IOException("Invalid subject at record " + record.getRecordNumber());
                double time = value(record, "time");
                double response = value(record, study ? "volume" : "response");
                double[] x = new double[terms.size()];
                if (study) {
                    if (response < 0) throw new IOException("Use nonnegative volume at record " + record.getRecordNumber());
                    String group = field(record, "group");
                    int k = levels.indexOf(group);
                    if (k < 0 || !groups.computeIfAbsent(id, key -> group).equals(group))
                        throw new IOException("Check group spelling and membership for subject " + id + ". Expected " + levels);
                    response = profile.equals("fig4a") ? Math.log1p(response) : Math.pow(response, 1.0 / 3);
                    if (profile.equals("fig2f")) x = new double[]{1, k, time, k * time};
                    if (profile.equals("fig4a")) x[k] = time;
                }
                if (!study || profile.equals("fig3g"))
                    for (int i = 0; i < terms.size(); i++) x[i] = value(record, terms.get(i));
                rows.add(new Row(id, time, response, x));
            }
        }
        if (rows.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Supply nonempty repeated measurements");
        if (study && !groups.values().containsAll(levels)) throw new IOException("Supply all groups " + levels);
        return new NlmeTable(study ? "F" + profile.substring(1) : "design", terms, rows, random);
    }

    private static double value(CSVRecord row, String name) throws IOException {
        return number(field(row, name), name + " at record " + row.getRecordNumber());
    }

    private static boolean invalid(String value) {
        return value.isBlank() || !value.equals(value.strip()) || value.equals("NA") || value.equals(".")
                || value.chars().anyMatch(Character::isISOControl);
    }

    NlmeTable reduced(String subset) throws IOException {
        var names = List.of(subset.split(",", -1));
        if (new HashSet<>(names).size() != names.size() || names.size() >= terms.size() || !terms.containsAll(names))
            throw new IOException("Use --reduced with a proper nonempty subset of fixed term names, separated by commas");
        int[] indices = names.stream().mapToInt(terms::indexOf).toArray();
        var sub = new ArrayList<Row>();
        for (Row row : rows) {
            double[] x = new double[indices.length];
            for (int i = 0; i < x.length; i++) x[i] = row.x()[indices[i]];
            sub.add(new Row(row.subject(), row.time(), row.response(), x));
        }
        return new NlmeTable(name + "_null", names, sub, random);
    }

    void contrasts(Path dir) throws IOException {
        // The Fig3g code selects the first five columns of the deposited six-column K.
        int[][] weights = switch (name) {
            case "Fig3g" -> new int[][] {{0,0,1,0,0}, {0,0,1,0,1}, {0,-1,1,0,1}, {0,0,0,-1,1}};
            case "Fig4a" -> new int[][] {{-1,1,0,0}, {-1,0,1,0}, {-1,0,0,1}};
            default -> new int[0][];
        };
        if (weights.length == 0) return;
        try (var file = output(dir, "contrasts.tsv", "contrast", "term", "weight")) {
            for (int i = 0; i < weights.length; i++)
                for (int j = 0; j < terms.size(); j++)
                    file.printRecord("K" + (i + 1), terms.get(j), weights[i][j]);
        }
    }
}
