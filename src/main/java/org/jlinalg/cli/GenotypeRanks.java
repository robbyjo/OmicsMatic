/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.GenotypeComparison.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P042 Figure 2i. Rank in the signature file's order on ties and retain the partial final bin. */
final class GenotypeRanks {
    private GenotypeRanks() {}

    private record Score(int genotype, double value) {}

    private static double percent(String text) throws IOException {
        if (text.length() <= 128 && text.matches("[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?")) {
            double value = Double.parseDouble(text);
            if (value <= 100 && (value > 0 || new java.math.BigDecimal(text).signum() == 0)) return value;
        }
        throw new IOException("Supply finite, nonnegative v3_2 and v3_13 percentages from 0 to 100");
    }

    private static String id(String text) throws IOException {
        if (text.isBlank() || text.equals("NA") || text.equals("-") || !text.equals(text.strip())
                || text.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonmissing identifiers without padding or control characters");
        return text;
    }

    static void read(Path path, Map<String,Counts> groups, Path dir, Map<String,String> opts,
                     Map<String,Object> meta, List<String> warnings) throws IOException {
        var cases = new Tally();
        var controls = new Tally();
        var byTumor = new HashMap<String,Integer>();
        var subjects = new HashSet<String>();
        try (var table = open(path, "tumor_id", "gdel")) {
            boolean classified = table.getHeaderNames().contains("normal_control");
            boolean patients = table.getHeaderNames().contains("patient_id");
            for (var row : table) {
                int call = genotype(field(row, "gdel"));
                if (patients && !subjects.add(id(field(row, "patient_id"))))
                    throw new IOException("Duplicate patient_id in the supplied cohorts");
                String control = classified ? field(row, "normal_control") : "FALSE";
                switch (control) {
                    case "TRUE" -> {
                        if (!patients) throw new IOException("Supply patient_id for cohorts containing controls");
                        controls.add(call);
                    }
                    case "FALSE" -> {
                        if (byTumor.put(id(field(row, "tumor_id")), call) != null)
                            throw new IOException("Duplicate tumor_id among cases");
                        cases.add(call);
                    }
                    default -> throw new IOException("Use TRUE or FALSE for normal_control");
                }
            }
            if (!patients) warnings.add("Verify one tumour per participant. No patient_id column was supplied.");
        }
        if (byTumor.isEmpty()) throw new IOException("Supply at least one case");
        groups.put("cases", cases.counts());
        if (controls.counts().total() > 0) groups.put("controls", controls.counts());
        if (!opts.containsKey("scores")) {
            if (opts.containsKey("bin-size")) throw new IOException("Supply --scores with --bin-size");
            warnings.add("RANKING SKIPPED. Supply --scores with one matched row per case for the ranked analysis.");
            return;
        }

        int size = count(opts.getOrDefault("bin-size", "30"), "--bin-size");
        if (size == 0) throw new IOException("Choose a positive --bin-size");
        var pin = input(opts, "scores");
        var scores = new ArrayList<Score>();
        try (var table = open(pin.path(), "tumor_id", "v3_2", "v3_13")) {
            for (var row : table) {
                Integer call = byTumor.remove(id(field(row, "tumor_id")));
                if (call == null)
                    throw new IOException("Unmatched or duplicate score ID at record " + row.getRecordNumber()
                            + ". Supply exactly one score per case, without controls");
                double sum = percent(field(row, "v3_2")) + percent(field(row, "v3_13"));
                if (sum > 100) throw new IOException("The combined percentage exceeds 100. Check units and rounding");
                scores.add(new Score(call, sum));
            }
        }
        if (!byTumor.isEmpty()) throw new IOException("Missing signature scores for " + byTumor.size() + " cases");
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Signature file changed");
        meta.put("scores_sha256", pin.sha256());
        meta.put("bin_size", size);
        meta.put("order", "Descending v3_2 plus v3_13, ties kept in score file order");
        scores.sort(Comparator.comparingDouble(Score::value).reversed());
        Counts top = bins(dir, scores, size, warnings);
        if (top.total() < scores.size())
            enrichment(dir, cases.counts(), top.wt(), top.carriers(), "MATCHED_SCORES", warnings);
        else warnings.add("NO_REMAINDER. One bin covers all cases. Supply a smaller bin size to compare groups.");
    }

    private static Counts bins(Path dir, List<Score> scores, int size, List<String> warnings) throws IOException {
        Counts top = null;
        var plot = new LinkedHashMap<String,Counts>();
        int ties = 0;
        try (var table = output(dir, "bins.tsv", "bin", "rank_start", "rank_end", "n", "maximum_pct",
                "minimum_pct", "wt", "hetero", "homo", "wt_fraction", "hetero_fraction", "homo_fraction",
                "tie_at_end")) {
            for (int first = 0; first < scores.size();) {
                int end = first + Math.min(size, scores.size() - first);
                var tally = new Tally();
                for (int i = first; i < end; i++) tally.add(scores.get(i).genotype);
                Counts c = tally.counts();
                if (first == 0) top = c;
                plot.put("Ranks " + (first+1) + "-" + end, c);
                double min = scores.get(end-1).value;
                boolean tied = end < scores.size() && min == scores.get(end).value;
                if (tied) ties++;
                table.printRecord(first / size + 1, first + 1, end, c.total(), scores.get(first).value, min,
                        c.wt(), c.hetero(), c.homo(), (double)c.wt()/c.total(), (double)c.hetero()/c.total(),
                        (double)c.homo()/c.total(), tied);
                first = end;
            }
        }
        GenotypePlot.write(dir, "bins.svg", "Genotypes by descending SBS2 + SBS13 contribution", plot);
        if (ties > 0) warnings.add("BOUNDARY TIES (" + ties + "). Inspect tie_at_end. Reordering tied score rows can change membership and enrichment.");
        if (scores.size() < size) warnings.add("PARTIAL BIN. Fewer cases than the bin size. The Java reader retains them in a single bin.");
        return top;
    }

    static void enrichment(Path dir, Counts total, int wt, int carriers, String source, List<String> warnings)
            throws IOException {
        if (wt > total.wt() || carriers > total.carriers() || wt + carriers == 0 || wt + carriers == total.total())
            throw new IOException("Supply top counts within the index totals, leaving at least one subject in each group");
        int other = total.wt() - wt, remaining = total.carriers() - carriers;
        Object p = "NA";
        String status = "TESTED";
        if (total.wt() == 0 || total.carriers() == 0) {
            status = "ZERO_MARGIN";
            warnings.add("ZERO_MARGIN. The carrier comparison needs both wild type and carriers.");
        } else {
            double probability = StudyStatsTests.exact(wt, carriers, other, remaining);
            if (probability > 0 && probability <= 1) p = probability;
            else {
                status = "NUMERIC_RANGE";
                warnings.add("FISHER NUMERIC RANGE. Recalculate the two-sided test with higher precision.");
            }
        }
        try (var table = output(dir, "enrichment.tsv", "source", "top_wt", "top_carriers", "other_wt",
                "other_carriers", "top_wt_fraction", "other_wt_fraction", "fisher_two_sided_p", "status")) {
            table.printRecord(source, wt, carriers, other, remaining, (double)wt/(wt+carriers),
                    (double)other/(other+remaining), p, status);
        }
    }
}
