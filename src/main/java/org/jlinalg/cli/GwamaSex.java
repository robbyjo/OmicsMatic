/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.meta.GwamaMath;
import static org.jlinalg.cli.GwamaSexAnalysis.*;
import static org.jlinalg.cli.PhmTables.*;
import static org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Independent fixed-effect GWAMA 2.2.2 analysis on prepared sex-stratified estimates. */
final class GwamaSex {
    private GwamaSex() {}

    static final String HELP = """
            gwama-sex --input SUMMARY.tsv --scale beta|or|z --out NEW
              [--profile r035|p074] [--nominal-p P] [--ldsc true] [--effect-only true]
              Group rows by trait and marker. All scales require trait marker ea nea.
              beta adds cohort sex beta se. or adds cohort sex or lower95. Use M/F and
              independent estimates on the same strand. Only literal allele swaps are aligned.
              z takes one row per group with z male_z female_z for published-score checks.
              --ldsc true requires an ldsc_intercept per unadjusted effect.
              --effect-only true requires nea=. and identical effect alleles.
              R035 tests the three osteoarthritis thresholds. Opposite signs require a
              user-specified nominal cutoff. P074 tests only preselected independent leads.
              Inspect results.tsv, contributions.tsv and WARNINGS.md. Exit 3 skips missing
              files. On exit 2 correct the data or options and retry in a new directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "scale", "profile", "nominal-p",
                    "ldsc", "effect-only", "out"));
            return VariantScoreAnalysis.execute("gwama-sex", "fixed", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". Check gwama-sex --help and retry with a new directory.");
            return 2;
        }
    }

    private record Key(String trait, String marker) {}
    private record Contributor(String cohort, String sex) {}
    private static final class Group {
        final Key key;
        final String ea, nea;
        final Set<Contributor> seen = new HashSet<>();
        final List<Effect> effects = new ArrayList<>();
        Fit all, male, female;

        Group(Key key, String ea, String nea) {
            this.key = key;
            this.ea = ea;
            this.nea = nea;
        }

        void scores(CSVRecord row) throws IOException {
            if (all != null) throw new IOException("Repeated summary Z scores for " + key);
            all = Fit.fromZ(number(row, "z"));
            male = Fit.fromZ(number(row, "male_z"));
            female = Fit.fromZ(number(row, "female_z"));
            if (male.z() == 0 && female.z() == 0 && all.z() != 0)
                throw new IOException("Nonzero combined Z with two zero scores for " + key);
        }

        boolean add(CSVRecord row, String a, String b, boolean odds, boolean ldsc,
                    TableWriter contributions) throws IOException {
            String cohort = label(row, "cohort"), sex = label(row, "sex");
            if (!(sex.equals("M") || sex.equals("F"))) throw new IOException("Use M or F at row " + row.getRecordNumber());
            if (!seen.add(new Contributor(cohort, sex)))
                throw new IOException("Repeated cohort and sex for " + key + " at row " + row.getRecordNumber());
            boolean swap = ea.equals(b) && nea.equals(a);
            if (!swap && !(ea.equals(a) && nea.equals(b)))
                throw new IOException("Check strand and alleles at row " + row.getRecordNumber() + " for " + key);
            double beta, se;
            if (odds) {
                double or = number(row, "or"), lower = number(row, "lower95");
                if (!(lower > 0 && lower < or)) throw new IOException("Expected 0 < lower95 < or for " + key);
                beta = Math.log(or);
                se = (beta - Math.log(lower)) / 1.96;
            } else {
                beta = number(row, "beta");
                se = number(row, "se");
            }
            if (!(se > 0)) throw new IOException("Expected a positive SE for " + key);
            double adjusted = ldsc ? GwamaMath.inflateStandardError(se, number(row, "ldsc_intercept")) : se;
            double aligned = swap ? -beta : beta;
            effects.add(new Effect(aligned, adjusted, sex.equals("M")));
            contributions.printRecord(key.trait, key.marker, cohort, sex, a, b, beta, se, swap, aligned, adjusted);
            return swap;
        }

        Tests emit(TableWriter out, String profile, Double nominal) throws IOException {
            if (all == null) {
                all = fit(effects, null);
                male = fit(effects, true);
                female = fit(effects, false);
            }
            var result = tests(all, male, female, profile, nominal);
            var row = new ArrayList<Object>(List.of(key.trait, key.marker, ea, nea));
            for (Fit f : new Fit[] {all, male, female}) {
                row.add(f == null ? 0 : f.n() == 0 ? "NA" : f.n());
                row.add(f == null ? null : f.beta());
                row.add(f == null ? null : f.se());
                row.add(f == null ? null : f.z());
                row.add(f == null ? null : f.p());
            }
            Collections.addAll(row, result.differentiated(), result.heterogeneity(), result.q(), result.between(),
                    male == null || female == null ? null : result.opposite(), result.screen());
            row.replaceAll(v -> v == null ? "NA" : v);
            out.printRecord(row.toArray());
            return result;
        }
    }

    private static String label(CSVRecord row, String field) throws IOException {
        String value = field(row, field);
        if (!value.equals(value.strip()) || value.equals("NA") || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check " + field + " at row " + row.getRecordNumber());
        return value;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String scale = FollowupSupport.required(opts, "scale");
        boolean scores = scale.equals("z"), odds = scale.equals("or");
        boolean ldsc = flag(opts, "ldsc", false), effectOnly = flag(opts, "effect-only", false);
        String profile = opts.getOrDefault("profile", "none");
        Double nominal = opts.containsKey("nominal-p") ? number(opts.get("nominal-p"), "--nominal-p") : null;
        if (!Set.of("beta", "or", "z").contains(scale)) throw new IOException("Choose --scale beta, or or z");
        if (!Set.of("none", "r035", "p074").contains(profile)) throw new IOException("Choose --profile r035 or p074");
        if (nominal != null && (!profile.equals("r035") || !(nominal > 0 && nominal < 1)))
            throw new IOException("Use 0 < --nominal-p < 1 with --profile r035 only");
        if (scores && (profile.equals("p074") || ldsc))
            throw new IOException("Use effect estimates for P074 and LDSC inflation");
        var pin = input(opts, "input");
        var required = new ArrayList<>(List.of("trait", "marker", "ea", "nea"));
        if (scores) required.addAll(List.of("z", "male_z", "female_z"));
        else {
            required.addAll(List.of("cohort", "sex", odds ? "or" : "beta", odds ? "lower95" : "se"));
            if (ldsc) required.add("ldsc_intercept");
        }
        var seen = new HashSet<Key>();
        var summary = new TreeMap<String,Integer>();
        long records = 0, swapped = 0, zero = 0, negative = 0;
        try (var table = IntogenTables.open(pin.path(), required);
             var out = output(dir, "results.tsv", "trait", "marker", "ea", "nea", "n", "beta", "se", "z", "p",
                     "male_n", "male_beta", "male_se", "male_z", "male_p",
                     "female_n", "female_beta", "female_se", "female_z", "female_p",
                     "p_diff", "p_het", "q_between", "p_between", "opposite", "screen");
             var audit = scores ? null : output(dir, "contributions.tsv", "trait", "marker", "cohort", "sex",
                     "ea", "nea", "beta", "se", "swapped", "aligned_beta", "adjusted_se")) {
            var input = table.iterator();
            Group group = null;
            while (true) {
                CSVRecord row = input.hasNext() ? input.next() : null;
                Key key = row == null ? null : new Key(label(row, "trait"), label(row, "marker"));
                if (group != null && !group.key.equals(key)) {
                    var t = group.emit(out, profile, nominal);
                    summary.merge(t.screen(), 1, Integer::sum);
                    if (t.cancellation()) negative++;
                    if (group.all.p() == 0 || group.male != null && group.male.p() == 0
                            || group.female != null && group.female.p() == 0
                            || t.differentiated() != null && (t.differentiated() == 0 || t.heterogeneity() == 0)
                            || t.between() != null && t.between() == 0) zero++;
                    group = null;
                }
                if (row == null) break;
                records++;
                String ea = label(row, "ea"), nea = label(row, "nea");
                if (ea.equals(nea) || ea.equals(".") || effectOnly != nea.equals("."))
                    throw new IOException("Supply distinct alleles, or use --effect-only true with nea=. for " + key);
                if (group == null) {
                    if (!seen.add(key)) throw new IOException("Keep rows together for " + key);
                    group = new Group(key, ea, nea);
                }
                if (scores) group.scores(row);
                else if (group.add(row, ea, nea, odds, ldsc, audit)) swapped++;
            }
        }
        pin.check();
        if (seen.isEmpty()) throw new IOException("Supply at least one row of estimates");
        manifest.put("input_rows", records);
        manifest.put("marker_groups", seen.size());
        manifest.put("allele_swaps", swapped);
        manifest.put("screens", summary);
        manifest.put("gwama_source_sha256", GwamaMath.ORIGINAL_SOURCE_SHA256);
        if (scores) warnings.add("Using published signed Z scores. Check common allele orientation and combined Z. "
                + "No pooling, standard errors or independent two-stratum Q are inferred.");
        if (effectOnly) warnings.add("Only the effect allele was supplied. Confirm the other allele, strand and "
                + "biallelic identity independently before using the estimates.");
        if (ldsc) warnings.add("LDSC inflation applied only for intercepts > 1. Confirm SEs were unadjusted.");
        if (summary.containsKey("INCOMPLETE")) warnings.add(summary.get("INCOMPLETE")
                + " groups lack one sex. Between-sex analyses skipped. Supply both estimates to retest.");
        if (summary.containsKey("REVIEW_NOMINAL")) warnings.add(summary.get("REVIEW_NOMINAL")
                + " opposite-direction groups require an explicit --nominal-p cutoff to finish screening.");
        if (profile.equals("r035")) warnings.add("R035 screens statistical criteria only. Check conditional "
                + "independence and validation evidence separately before claiming a new association.");
        if (profile.equals("p074")) warnings.add("P074 uses the five independent sex-specific lead tests. "
                + "Verify the lead set. Do not apply this cutoff to the combined-sample lead analysis.");
        if (negative > 0) warnings.add(negative + " groups have a negative difference of squared statistics. "
                + "GWAMA uses its absolute value. Review rounding and combined-score compatibility.");
        if (zero > 0) warnings.add(zero + " groups contain a tail rounded to zero. Inspect Z scores. "
                + "Do not interpret underflow as an exact probability of zero.");
    }
}
