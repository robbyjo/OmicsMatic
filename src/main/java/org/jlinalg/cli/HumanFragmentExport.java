/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/**
 * Audit deposited MSFragger TSVs containing unshifted b/y assignments.
 * Direct score follows Kong et al. (2017), doi:10.1038/nmeth.4256, Methods (5), with natural logs.
 * A second, explicitly empirical calculation floors each intensity sum at one. Compare the
 * log-intensity rule in Nesvilab PTM-Shepherd, Spectrum.getHyper (069b040e), lines 297-303.
 * Rounding intervals and localization comparisons are diagnostics, not engine internals.
 */
final class HumanFragmentExport {
    private HumanFragmentExport() {}

    private static final String[] COLUMNS = {
            "scannum", "precursor_neutral_mass", "retention_time", "charge", "ion_mobility",
            "compensation_voltage", "hit_rank", "peptide", "peptide_prev_aa", "peptide_next_aa",
            "proteins", "num_matched_ions", "tot_num_ions", "calc_neutral_pep_mass", "massdiff",
            "num_tol_term", "num_missed_cleavages", "modification_info", "hyperscore", "nextscore",
            "expectscore", "best_locs", "score_without_delta_mass", "best_score_with_delta_mass",
            "second_best_score_with_delta_mass", "delta_score", "localization_scores",
            "fragments", "fragment_intensities"};
    private static final String HEADER = "scannum\tcharge\thit_rank\tpeptide\tnum_matched_ions\texported_ions"
            + "\tcount_agrees\tb_count\ty_count\tb_intensity\ty_intensity\tdirect_status\tdirect_score"
            + "\tempirical_score\tempirical_low\tempirical_high\treference_field\treference_score"
            + "\twithin_bounds\thyperscore\tscore_without_delta_mass\tbest_score_with_delta_mass"
            + "\tlocalization_max\tlocalization_agrees\n";
    private static final Pattern PEPTIDE = Pattern.compile("[ACDEFGHIKLMNPQRSTUVWY]+");
    private static final Pattern ION = Pattern.compile("(nterm|cterm)([1-9][0-9]*)\\^([1-9][0-9]*)");
    private static final Pattern SIGNAL = Pattern.compile("[0-9]+\\.[0-9]{2}");
    private static final Pattern SITE = Pattern.compile("([A-Z])\\([0-9]+\\.[0-9]+\\)");
    private static final double HALF_STEP = 0.005;
    private static final double HYPER_TOLERANCE = 0.00101;
    private static final double UNSHIFTED_TOLERANCE = 0.00001;
    private record Key(int scan, int charge, int rank) {}

    private static final class Series {
        int count;
        double sum, lower, upper, logFactorial;

        void add(double intensity) {
            logFactorial += Math.log(++count);
            sum += intensity;
            lower += Math.max(0, intensity - HALF_STEP);
            upper += intensity + HALF_STEP;
        }
    }

    private static void assignments(MaxQuantTable t, String sequence, int charge, Series b, Series y)
            throws IOException {
        String[] fragments = t.get("fragments").split(";", -1);
        String[] intensities = t.get("fragment_intensities").split(";", -1);
        int n = fragments.length - 1;
        t.require(intensities.length == n + 1 && fragments[n].isEmpty() && intensities[n].isEmpty(),
                "Require parallel semicolon-terminated fragment and intensity arrays.");
        var labels = new HashSet<String>();
        for (int i = 0; i < n; i++) {
            var m = ION.matcher(fragments[i]);
            t.require(m.matches() && labels.add(fragments[i]),
                    "Use unique ntermN^Z and ctermN^Z annotations with positive integer N and Z.");
            int ordinal = t.integer(m.group(2), "fragment ordinal");
            int z = t.integer(m.group(3), "fragment charge");
            t.require(ordinal < sequence.length() && z <= charge,
                    "Fragment ordinal or charge is incompatible with the peptide.");
            t.require(SIGNAL.matcher(intensities[i]).matches(), "Require two-decimal fragment intensities.");
            double value = Double.parseDouble(intensities[i]);
            t.require(Double.isFinite(value) && value > 0, "Require positive finite fragment intensities.");
            (m.group(1).equals("nterm") ? b : y).add(value);
        }
        t.require(Double.isFinite(b.upper) && Double.isFinite(y.upper), "Fragment intensity sum overflow.");
    }

    private static boolean localization(MaxQuantTable t, String sequence) throws IOException {
        boolean present = !t.get("score_without_delta_mass").isEmpty();
        for (String name : List.of("best_locs", "best_score_with_delta_mass", "second_best_score_with_delta_mass",
                "delta_score", "localization_scores")) {
            t.require(!t.get(name).isEmpty() == present, "Require complete or entirely blank localization fields.");
        }
        if (!present) return false;
        t.number("second_best_score_with_delta_mass");
        t.number("delta_score");
        t.require(t.token("best_locs").equalsIgnoreCase(sequence), "Check best_locs against peptide.");
        var site = SITE.matcher(t.token("localization_scores"));
        int end = 0;
        for (int i = 0; i < sequence.length(); i++) {
            t.require(site.find() && site.start() == end && site.group(1).charAt(0) == sequence.charAt(i),
                    "Check localization_scores against peptide.");
            end = site.end();
        }
        t.require(end == t.get("localization_scores").length(), "Unexpected trailing localization scores.");
        return true;
    }

    private static double empirical(double logFactorial, double b, double y) {
        return logFactorial + Math.log(Math.max(1, b)) + Math.log(Math.max(1, y));
    }

    private static void row(MaxQuantTable t, BufferedWriter out, HashSet<Key> keys, Map<String,Long> stats)
            throws IOException {
        var key = new Key(t.id("scannum"), t.id("charge"), t.id("hit_rank"));
        t.require(key.scan() > 0 && key.charge() > 0 && key.rank() > 0 && keys.add(key),
                "Require a unique, positive scannum, charge and hit_rank combination.");
        String sequence = t.token("peptide");
        t.require(PEPTIDE.matcher(sequence).matches(), "Expected an uppercase peptide including any selenocysteine.");
        int reported = t.id("num_matched_ions");
        int total = t.id("tot_num_ions");
        var b = new Series();
        var y = new Series();
        assignments(t, sequence, key.charge(), b, y);
        int count = b.count + y.count;
        t.require(reported <= total && count <= total, "Ion count exceeds tot_num_ions.");
        double hyper = t.number("hyperscore");
        t.number("nextscore");
        t.number("expectscore");
        boolean localized = localization(t, sequence);
        double reference = localized ? t.number("score_without_delta_mass") : hyper;
        double tolerance = localized ? UNSHIFTED_TOLERANCE : HYPER_TOLERANCE;
        double maximum = localized ? Math.max(reference, t.number("best_score_with_delta_mass")) : Double.NaN;
        boolean agrees = Math.abs(hyper - maximum) <= HYPER_TOLERANCE;
        double factorial = b.logFactorial + y.logFactorial;
        double center = empirical(factorial, b.sum, y.sum);
        double low = empirical(factorial, b.lower, y.lower);
        double high = empirical(factorial, b.upper, y.upper);
        boolean inBounds = low - tolerance <= reference && reference <= high + tolerance;
        String status = count == 0 ? "NO_MATCH" : b.count == 0 ? "MISSING_B" : y.count == 0 ? "MISSING_Y" : "OK";
        String direct = status.equals("OK") ? Double.toString(factorial + Math.log(b.sum) + Math.log(y.sum)) : "";
        out.write(key.scan() + "\t" + key.charge() + "\t" + key.rank() + "\t" + sequence + "\t" + reported + "\t"
                + count + "\t" + (reported == count) + "\t" + b.count + "\t" + y.count + "\t" + b.sum + "\t"
                + y.sum + "\t" + status + "\t" + direct + "\t" + center + "\t" + low + "\t" + high + "\t"
                + (localized ? "score_without_delta_mass" : "hyperscore") + "\t" + reference + "\t" + inBounds
                + "\t" + t.get("hyperscore") + "\t" + t.get("score_without_delta_mass") + "\t"
                + t.get("best_score_with_delta_mass") + "\t" + (localized ? Double.toString(maximum) : "")
                + "\t" + (localized ? Boolean.toString(agrees) : "") + "\n");

        stats.merge("rows", 1L, Long::sum);
        stats.merge("exported_ions", (long) count, Long::sum);
        stats.merge("reported_ions", (long) reported, Long::sum);
        stats.merge("b_ions", (long) b.count, Long::sum);
        stats.merge("y_ions", (long) y.count, Long::sum);
        if (count != reported) stats.merge("count_disagreements", 1L, Long::sum);
        stats.merge(status.equals("OK") ? "direct_scores" : status.toLowerCase(java.util.Locale.ROOT), 1L, Long::sum);
        stats.merge(inBounds ? "within_bounds" : "outside_bounds", 1L, Long::sum);
        if (localized) {
            stats.merge("localized", 1L, Long::sum);
            if (!agrees) stats.merge("localization_disagreements", 1L, Long::sum);
        }
    }

    static void run(Path input, Path stage, Map<String,Long> totals, List<String> warnings) throws IOException {
        var stats = new LinkedHashMap<String,Long>();
        for (String name : List.of("rows", "exported_ions", "reported_ions", "count_disagreements", "b_ions",
                "y_ions", "direct_scores", "missing_b", "missing_y", "no_match", "within_bounds",
                "outside_bounds", "localized", "localization_disagreements")) stats.put(name, 0L);
        var keys = new HashSet<Key>();
        Path partial = Files.createTempFile(stage, "export-", ".part");
        try {
            try (var t = new MaxQuantTable(input); var out = Files.newBufferedWriter(partial)) {
                t.need(COLUMNS);
                out.write(HEADER);
                while (t.next()) row(t, out, keys, stats);
            }
            Files.move(partial, stage.resolve("export.tsv"));
        } finally {
            Files.deleteIfExists(partial);
        }
        totals.putAll(stats);
        warnings.add("The empirical reconstruction floors each intensity sum at one. Direct scores require "
                + "both series. Keep absent values blank and inspect direct_status.");
        if (stats.get("count_disagreements") != 0) warnings.add(stats.get("count_disagreements")
                + " ion counts differ. The supplied unshifted assignments may exclude localized matches. "
                + "Preserve both counts and review the original search.");
        if (stats.get("outside_bounds") != 0) warnings.add(stats.get("outside_bounds")
                + " reported scores fall outside the intensity rounding interval and score tolerance. "
                + "Inspect affected assignments and retain the reported values.");
        if (stats.get("localization_disagreements") != 0) warnings.add(stats.get("localization_disagreements")
                + " hyperscores differ from the maximum of unshifted and best localized scores. Check the original export.");
    }
}
