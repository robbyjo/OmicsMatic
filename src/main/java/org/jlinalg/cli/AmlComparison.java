/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two-cohort frequency contrasts and a separate tally of reported R006 clonal hematopoiesis. */
final class AmlComparison {
    private AmlComparison() {}

    private record Group(int size, int carriers, boolean selected) {}

    static void run(AnalysisFileSupport.Pin file, Path dir, Map<String,String> opts, Map<String,Object> meta,
                    List<String> warnings) throws IOException {
        var discovery = new LinkedHashMap<String,Group>();
        var comparison = new HashMap<String,Group>();
        AmlRecurrence.Counts collect = (gene, first, n, count, keep) ->
                (first ? discovery : comparison).put(gene, new Group(n, count, keep));
        switch (opts.getOrDefault("source", "")) {
            case "cohorts" -> {
                AmlRecurrence.count(file, dir, opts, meta, warnings, collect);
                if (comparison.isEmpty())
                    throw new VariantScoreAnalysis.Unavailable("Supply the comparison cohort in --subjects");
                meta.put("source", "reviewed cohorts");
            }
            case "r006" -> {
                if (opts.containsKey("subjects") || opts.containsKey("genes"))
                    throw new IOException("Remove --subjects and --genes for --source r006");
                AmlRecurrence.published(file, dir, meta, warnings, collect);
                tally(CnaBurdenWorkbook.read(file.path(), 5), CnaBurdenWorkbook.read(file.path(), 7), dir, warnings);
                AmlRecurrence.verify(file);
                meta.put("source", "R006 Supplementary Tables 1, 3, 5 and 7");
                warnings.add("DISCREPANCY. Table 1 uses 323 comparators. Figure 1c labels 762. "
                        + "These are workbook calculations only. Obtain the authors' figure counts before comparing labels.");
            }
            default -> throw new IOException("Choose --source cohorts or --source r006");
        }

        int tested = 0, incompatible = 0;
        try (var out = output(dir, "contrasts.tsv", "gene", "discovery_n", "discovery_carriers",
                "comparison_n", "comparison_carriers", "discovery_minus_comparison_pp", "fisher_two_sided_p", "status")) {
            for (var entry : discovery.entrySet()) {
                String gene = entry.getKey();
                Group d = entry.getValue(), c = comparison.get(gene);
                int a = d.carriers, n = d.size, b = c.carriers, m = c.size;
                String status;
                Object delta = "NA", p = "NA";
                if (!d.selected) status = "NOT_RECURRENT";
                else if (100L * a < 4L * n) status = "BELOW_4_PERCENT";
                else if (b < 0) {
                    status = "INCOMPATIBLE";
                    incompatible++;
                } else {
                    double probability = StudyStatsTests.exact(a, n - a, b, m - b);
                    if (!(probability > 0 && probability <= 1))
                        throw new IOException("Fisher probability outside numeric range. Use a higher precision method");
                    delta = 100.0 * ((long) a * m - (long) b * n) / ((long) n * m);
                    p = probability;
                    status = "TESTED";
                    tested++;
                }
                out.printRecord(gene, n, a, m, b < 0 ? "NA" : b, delta, p, status);
            }
        }
        meta.put("tested", tested);
        meta.put("selected_incompatible", incompatible);
        meta.put("method", "two-sided Fisher exact, unadjusted");
        if (tested == 0) warnings.add("NO_RESULT. Check discovery recurrence and the 4% frequency requirement.");
        warnings.add("Exploratory comparisons only. Selection uses the discovery cohort. P values are unadjusted. "
                + "Check cohort independence, ascertainment and coverage before interpreting differences.");
    }

    private record Event(String sample, String gene, String hgvs) {}

    static void tally(List<List<String>> roster, List<List<String>> observations, Path dir,
                      List<String> warnings) throws IOException {
        var byPatient = new HashMap<String,Integer>();
        for (var row : roster) byPatient.put(row.get(0), 0);
        var events = new HashMap<Event,BigDecimal>();
        var byGene = new TreeMap<String,Set<String>>();
        for (var row : observations) {
            Event event = new Event(row.get(0), row.get(2), row.get(3));
            if (!byPatient.containsKey(event.sample)) throw new IOException("Table 7 sample absent from Table 5");
            BigDecimal fraction = AmlRecurrence.fraction(row.get(1));
            BigDecimal previous = events.putIfAbsent(event, fraction);
            if (previous != null) {
                if (fraction.compareTo(previous) != 0) throw new IOException("Conflicting Table 7 percentages for one event");
                continue;
            }
            byPatient.merge(event.sample, 1, Integer::sum);
            byGene.computeIfAbsent(event.gene, k -> new HashSet<>()).add(event.sample);
        }
        var distribution = new TreeMap<Integer,Integer>();
        for (int count : byPatient.values()) distribution.merge(count, 1, Integer::sum);
        int total = byPatient.size(), affected = total - distribution.getOrDefault(0, 0);
        int duplicates = observations.size() - events.size();
        try (var summary = output(dir, "ch-summary.tsv", "rows", "events", "duplicate_rows", "genes", "patients",
                     "patients_listed", "fraction_listed");
             var counts = output(dir, "ch-counts.tsv", "events_per_patient", "patients");
             var genes = output(dir, "ch-genes.tsv", "gene", "patients")) {
            summary.printRecord(observations.size(), events.size(), duplicates, byGene.size(), total,
                    affected, (double) affected / total);
            for (var e : distribution.entrySet()) counts.printRecord(e.getKey(), e.getValue());
            for (var e : byGene.entrySet()) genes.printRecord(e.getKey(), e.getValue().size());
        }
        if (duplicates > 0) warnings.add("Review Table 7. Duplicate event rows counted once. Extra rows = " + duplicates + ".");
        warnings.add("CH tallies describe Table 7 entries relative to the Table 5 roster. "
                + "No entry means unlisted. Cell-specific evidence is required to reassess classification.");
    }
}
