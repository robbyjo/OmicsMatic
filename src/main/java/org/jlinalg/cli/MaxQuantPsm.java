/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import org.jlinalg.cli.MaxQuantFragments.Ion;

/** Recalculate quantities identifiable from the P144 peptide-spectrum match export. */
final class MaxQuantPsm {
    private MaxQuantPsm() {}
    private static final String PROFILE = "14f059e455ddcf78e39cf1e70780889d36266c5ab64d22410c8b51aa773b61d8";
    private static final double MASS_LIMIT = 0.0001;
    private static final double PPM_LIMIT = 1e-7;
    private static final double SCORE_LIMIT = 0.005;
    private static final String[] COLUMNS = {"id", "Sequence", "Modified sequence", "Charge", "Fragmentation",
            "Neutral loss level", "Score", "Delta score", "All scores", "All sequences", "All modified sequences",
            "Matches", "Masses", "Mass deviations [Da]", "Mass deviations [ppm]", "Number of matches"};

    private static double finite(String s, String field, MaxQuantTable t) throws IOException {
        try {
            double value = Double.parseDouble(s);
            if (Double.isFinite(value) && !s.isEmpty() && s.equals(s.strip()) && s.indexOf('x') < 0 && s.indexOf('X') < 0
                    && Character.isDigit(s.charAt(s.length() - 1))) return value;
        } catch (NumberFormatException ignored) { }
        t.require(false, "Invalid decimal in " + field);
        throw new AssertionError();
    }

    private static String[] parts(MaxQuantTable t, String field, int n) throws IOException {
        String s = t.get(field);
        String[] values = s.isEmpty() ? new String[0] : s.split(";", -1);
        t.require(n == values.length, "Check parallel array lengths for " + field);
        for (String v : values) t.require(!v.isBlank() && v.equals(v.strip()), "Missing or padded value in " + field);
        return values;
    }

    record Scores(double top, double reported, Double calculated, Double positional, String status) {}

    static Scores compare(MaxQuantTable t, String sequence) throws IOException {
        String[] raw = t.token("All scores").split(";", -1);
        String[] seq = parts(t, "All sequences", raw.length);
        parts(t, "All modified sequences", raw.length);
        double top = finite(raw[0], "All scores", t);
        double reported = t.number("Delta score");
        Double first = null, best = null;
        for (int i = 1; i < raw.length; i++) {
            double value = finite(raw[i], "All scores", t);
            if (!sequence.equals(seq[i])) {
                if (first == null) first = value;
                if (best == null || value > best) best = value;
            }
        }
        if (!sequence.equals(seq[0])) return new Scores(top, reported, null, null, "LEADER_MISMATCH");
        if (best == null) return new Scores(top, reported, null, null, "NO_DISTINCT_RUNNER_UP");
        double delta = top - best;
        t.require(Double.isFinite(delta) && Double.isFinite(top - first), "Non-finite candidate score difference");
        return new Scores(top, reported, delta, top - first,
                Math.abs(delta - reported) <= SCORE_LIMIT ? "OK" : "DISCREPANCY");
    }

    private static String value(Object o) { return o == null ? "" : o.toString(); }

    private static void count(Map<String,Long> totals, String name, long increment) {
        totals.merge(name, increment, Long::sum);
    }

    private static void ions(MaxQuantTable t, int id, String sequence, Scores scores, Map<String,Long> totals,
                             BufferedWriter psms, BufferedWriter exceptions, BufferedWriter detail) throws IOException {
        var peptide = MaxQuantFragments.parse(sequence, t.token("Modified sequence"), t.id("Charge"), t.token("Neutral loss level"));
        int n = t.id("Number of matches");
        String[] names = parts(t, "Matches", n);
        String[] masses = parts(t, "Masses", n);
        String[] da = parts(t, "Mass deviations [Da]", n);
        String[] ppm = parts(t, "Mass deviations [ppm]", n);
        int supported = 0, unequal = 0, ambiguous = 0, invalidPpm = 0;
        Double y1 = null;
        for (int i = 0; i < n; i++) {
            Ion ion = peptide.calculate(names[i]);
            double observed = finite(masses[i], "Masses", t);
            double shift = finite(da[i], "Mass deviations [Da]", t);
            double printed = finite(ppm[i], "Mass deviations [ppm]", t);
            double ref = observed + shift;
            double derived = 1e6 * shift / observed;
            t.require(observed > 0 && ref > 0 && Double.isFinite(ref) && Double.isFinite(derived), "Invalid fragment mass");
            boolean consistent = Math.abs(printed - derived) <= PPM_LIMIT;
            if (!consistent) invalidPpm++;
            String status = ion.status();
            if (ion.supported()) {
                supported++;
                if (Math.abs(ion.mass() - ref) > MASS_LIMIT) {
                    unequal++;
                    status = "DISCREPANCY";
                }
                if (names[i].equals("y1") && y1 == null) y1 = ion.mass();
            } else if (status.startsWith("AMBIGUOUS_")) ambiguous++;
            if (!status.equals("OK")) count(totals, "ion_" + status, 1);
            if (!status.equals("OK") || !consistent || detail != null) {
                var alternatives = new java.util.StringJoiner(";");
                for (var h : ion.hypotheses()) alternatives.add(h.label() + "=" + h.mass());
                String line = id + "\t" + (i + 1) + "\t" + names[i] + "\t" + status + "\t" + observed + "\t" + shift
                        + "\t" + ref + "\t" + (ion.supported() ? Double.toString(ion.mass()) : "") + "\t"
                        + (ion.supported() ? Double.toString(ion.mass() - ref) : "") + "\t" + printed + "\t"
                        + derived + "\t" + consistent + "\t" + alternatives + "\n";
                if (!status.equals("OK") || !consistent) exceptions.write(line);
                if (detail != null) detail.write(line);
            }
        }
        int unknown = n - supported - ambiguous;
        int matched = supported - unequal;
        count(totals, "ions", n);
        count(totals, "matched", matched);
        count(totals, "discrepancies", unequal);
        count(totals, "ambiguous", ambiguous);
        count(totals, "unsupported", unknown);
        count(totals, "inconsistent_ppm", invalidPpm);
        String positionalMatch = "";
        if (scores.calculated() == null) {
            count(totals, scores.status().equals("LEADER_MISMATCH") ? "leader_mismatch" : "no_distinct_runner_up", 1);
        } else {
            count(totals, "delta_compared", 1);
            if (scores.status().equals("DISCREPANCY")) count(totals, "delta_discrepancies", 1);
            positionalMatch = Boolean.toString(Math.abs(scores.positional() - scores.reported()) <= SCORE_LIMIT);
            if (positionalMatch.equals("false")) count(totals, "positional_discrepancies", 1);
        }
        boolean scoreMatches = Math.abs(t.number("Score") - scores.top()) <= SCORE_LIMIT;
        if (!scoreMatches) count(totals, "score_discrepancies", 1);
        psms.write(id + "\t" + sequence + "\t" + scores.top() + "\t" + scores.reported() + "\t"
                + value(scores.calculated()) + "\t" + scores.status() + "\t" + n + "\t" + matched + "\t" + unequal
                + "\t" + ambiguous + "\t" + unknown + "\t" + invalidPpm + "\t" + value(y1) + "\t"
                + value(scores.positional()) + "\t" + positionalMatch + "\t" + scoreMatches + "\n");
    }

    static void analyze(Path input, String profileHash, boolean all, Path output, Map<String,Long> totals,
                        List<String> warnings, Map<String,Object> manifest) throws IOException {
        if (!PROFILE.equals(profileHash)) throw new IOException("Use the original P144 mqpar.xml (1.6.14.0)");
        manifest.put("fragment_mz_absolute_limit", MASS_LIMIT);
        manifest.put("ppm_identity_absolute_limit", PPM_LIMIT);
        manifest.put("printed_score_absolute_limit", SCORE_LIMIT);
        warnings.add("P144 deposited settings specify Trypsin/P and seven residues. The methods describe trypsin "
                + "and six residues. No digestion filter was imposed. Keep decoys and ambiguous assignments separate.");
        for (String key : List.of("psms","ions","matched","discrepancies","ambiguous","unsupported","inconsistent_ppm",
                "delta_compared","delta_discrepancies","no_distinct_runner_up","leader_mismatch",
                "score_discrepancies","positional_discrepancies","comparisons")) totals.put(key, 0L);
        String fields = "id\tion_index\tion\tstatus\tobserved_mz\tdeviation_da\texport_theory_mz\tcalculated_mz"
                + "\tresidual_mz\treported_ppm\tderived_ppm\tconsistent_ppm\talternative_mz\n";
        var seen = new HashSet<Integer>();
        try (var t = new MaxQuantTable(input);
             var psms = Files.newBufferedWriter(output.resolve("psm.tsv"));
             var exceptions = Files.newBufferedWriter(output.resolve("exceptions.tsv"));
             var detail = all ? Files.newBufferedWriter(output.resolve("ions.tsv")) : null) {
            exceptions.write(fields);
            if (detail != null) detail.write(fields);
            psms.write("id\tsequence\tleading_score\treported_delta\tcalculated_delta\tdelta_status\tions\tmatched"
                    + "\tdiscrepancies\tambiguous\tunsupported\tinconsistent_ppm\ty1_mz\tpositional_delta"
                    + "\tpositional_match\tleading_score_match\n");
            t.need(COLUMNS);
            while (t.next()) {
                int id = t.id("id");
                t.require(seen.add(id), "Duplicate PSM id");
                t.require(t.get("Fragmentation").equals("HCD"), "Require HCD for the P144 export");
                String seq = t.token("Sequence");
                try {
                    ions(t, id, seq, compare(t, seq), totals, psms, exceptions, detail);
                } catch (IOException ex) {
                    throw new IOException("PSM " + id + ". " + ex.getMessage(), ex);
                }
                count(totals, "psms", 1);
            }
        }
        totals.put("comparisons", totals.get("matched") + totals.get("discrepancies") + totals.get("delta_compared"));
        if (totals.get("no_distinct_runner_up") > 0)
            warnings.add(totals.get("no_distinct_runner_up") + " PSMs lack a distinct runner-up. No zero score was imputed.");
        if (totals.get("delta_discrepancies") + totals.get("leader_mismatch") + totals.get("score_discrepancies")
                + totals.get("positional_discrepancies") > 0)
            warnings.add("Candidate scores disagree. Inspect psm.tsv for the highest scoring distinct sequence and "
                    + "the first listed distinct sequence. Preserve original ordering and reported values.");
        if (totals.get("ambiguous") + totals.get("unsupported") + totals.get("discrepancies") + totals.get("inconsistent_ppm") > 0)
            warnings.add("Review exceptions.tsv before using fragment masses. Ambiguous labels remain unresolved. "
                    + "Alternative hypotheses are diagnostic only. See summary.tsv for counts.");
    }
}
