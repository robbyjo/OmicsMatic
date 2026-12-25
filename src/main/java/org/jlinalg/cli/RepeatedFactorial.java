/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.F;

/** Complete mixed design with one between-subject factor A and one repeated factor B. */
final class RepeatedFactorial {
    private RepeatedFactorial() {}

    record Row(String subject, String a, String b, double value) {}
    record Result(List<Effect> effects, double epsilon, int subjects) {}
    record Effect(String term, double ss, int df, double errorSS, int errorDf,
                  double f, double p, double epsilon) {}

    private record Subject(String a, Map<String,Double> observations) {}

    private static final class Group {
        final double[] profile;
        double mean;
        int count;
        Group(int levels) { profile = new double[levels]; }
    }

    static Result fit(List<Row> data, boolean gg) throws IOException {
        return fit(data, gg, false);
    }

    static Result fit(List<Row> data, boolean gg, boolean oneWay) throws IOException {
        if (data == null || data.isEmpty()) throw new IOException("Supply complete observations for each subject");
        var subjects = new TreeMap<String,Subject>();
        var levels = new TreeSet<String>();
        for (Row row : data) {
            if (row == null || missing(row.subject) || missing(row.a) || missing(row.b))
                throw new IOException("Supply a subject and both factor labels on every row");
            if (!Double.isFinite(row.value)) throw new IOException("Use finite values for each observation");
            Subject s = subjects.computeIfAbsent(row.subject, k -> new Subject(row.a, new HashMap<>()));
            if (!s.a.equals(row.a)) throw new IOException("Assign each subject to only one between-subject group");
            if (s.observations.putIfAbsent(row.b, row.value) != null)
                throw new IOException("Duplicate subject and within-subject level. Supply each combination once");
            levels.add(row.b);
        }
        int n = subjects.size(), b = levels.size();
        if (b < 2) throw new IOException("Supply at least two within-subject levels");
        var groups = new TreeMap<String,Group>();
        for (Subject s : subjects.values()) {
            if (s.observations.size() != b)
                throw new IOException("Missing repeated measurement. Supply every within-subject level for each subject");
            groups.computeIfAbsent(s.a, k -> new Group(b));
        }
        int a = groups.size();
        if (oneWay && a != 1) throw new IOException("One-way analysis requires a single set of matched subjects");
        if (!oneWay && a < 2) throw new IOException("Supply at least two between-subject groups");
        if (n <= a) throw new IOException("Need more subjects than groups for residual degrees of freedom");

        // Work relative to one common baseline. Each subject decomposes into a scalar
        // mean and a profile orthogonal to the all-ones vector.
        double origin = subjects.firstEntry().getValue().observations.get(levels.first());
        double[] means = new double[n];
        double[][] profiles = new double[n][b];
        int i = 0;
        for (Subject s : subjects.values()) {
            Group g = groups.get(s.a);
            int j = 0;
            for (String level : levels) profiles[i][j++] = s.observations.get(level) - origin;
            means[i] = Arrays.stream(profiles[i]).average().orElseThrow();
            // Take paired differences first so a common offset within a row
            // cannot create spurious variation in an otherwise constant profile.
            double first = profiles[i][0];
            for (j = 0; j < b; j++) profiles[i][j] -= first;
            double averageDifference = Arrays.stream(profiles[i]).average().orElseThrow();
            g.count++;
            g.mean += (means[i] - g.mean) / g.count;
            for (j = 0; j < b; j++) {
                profiles[i][j] -= averageDifference;
                g.profile[j] += (profiles[i][j] - g.profile[j]) / g.count;
            }
            i++;
        }

        // The interaction uses the frequency-weighted mean profile. The Type III
        // marginal B test contrasts the equally weighted mean of the group profiles.
        double grand = 0, inverseN = 0;
        double[] weighted = new double[b], marginal = new double[b];
        int groupsSeen = 0, subjectsSeen = 0;
        for (Group g : groups.values()) {
            inverseN += 1.0 / g.count;
            groupsSeen++;
            subjectsSeen += g.count;
            double fraction = (double) g.count / subjectsSeen;
            grand += (g.mean - grand) * fraction;
            for (int j = 0; j < b; j++) {
                weighted[j] += (g.profile[j] - weighted[j]) * fraction;
                marginal[j] += (g.profile[j] - marginal[j]) / groupsSeen;
            }
        }
        double between = 0, within = 0, interaction = 0;
        for (Group g : groups.values()) {
            between += g.count * square(g.mean - grand);
            for (int j = 0; j < b; j++) interaction += g.count * square(g.profile[j] - weighted[j]);
        }
        between *= b;
        for (double v : marginal) within += square(v);
        within *= (double) a * a / inverseN;

        double betweenError = 0, withinError = 0;
        i = 0;
        for (Subject s : subjects.values()) {
            Group g = groups.get(s.a);
            betweenError += square(means[i] - g.mean);
            for (int j = 0; j < b; j++) {
                profiles[i][j] -= g.profile[j];
                withinError += square(profiles[i][j]);
            }
            i++;
        }
        betweenError *= b;
        if (oneWay && (!(withinError > 0) || !Double.isFinite(withinError)))
            throw new IOException("Repeated-measures residual variance must be positive and finite. Check or rescale the data");
        if (!oneWay && (!(betweenError > 0 && withinError > 0)
                || !Double.isFinite(betweenError) || !Double.isFinite(withinError)))
            throw new IOException("Both pooled error sums of squares must be positive and finite. Check or rescale the data");

        double epsilon = greenhouseGeisser(profiles, withinError);
        double correction = gg ? epsilon : 1.0;
        int errorDf = (n - a) * (b - 1);
        if (oneWay)
            return new Result(List.of(effect("B", within, b - 1, withinError, errorDf, correction)), epsilon, n);
        return new Result(List.of(
                effect("A", between, a - 1, betweenError, n - a, 1.0),
                effect("B", within, b - 1, withinError, errorDf, correction),
                effect("A:B", interaction, (a - 1) * (b - 1), withinError, errorDf, correction)),
                epsilon, n);
    }

    private static boolean missing(String label) {
        return label == null || label.isBlank() || label.equals("NA") || !label.equals(label.strip())
                || label.chars().anyMatch(Character::isISOControl);
    }

    private static double square(double x) { return x * x; }

    private static Effect effect(String term, double ss, int df, double error, int errorDf, double epsilon)
            throws IOException {
        double f = (ss / df) / (error / errorDf);
        if (!Double.isFinite(f)) throw new IOException("Nonfinite statistic for " + term + ". Rescale the input");
        double p = F.cumulative(f, df * epsilon, errorDf * epsilon, false, false);
        if (!(p >= 0 && p <= 1)) throw new IOException("Invalid upper-tail probability for " + term);
        return new Effect(term, ss, df, error, errorDf, f, p, epsilon);
    }

    // R holds the pooled, within-group residual profiles. After scaling R to unit
    // Frobenius norm, trace(R'R) is 1. Compute trace((R'R)^2) via the smaller
    // Gram matrix without storing a second dense matrix.
    private static double greenhouseGeisser(double[][] residuals, double error) throws IOException {
        int n = residuals.length, b = residuals[0].length;
        if (b == 2) return 1.0;
        double norm = Math.sqrt(error);
        for (double[] row : residuals) for (int j = 0; j < b; j++) row[j] /= norm;
        int dimension = Math.min(n, b);
        double trace2 = 0;
        for (int i = 0; i < dimension; i++) {
            for (int j = 0; j <= i; j++) {
                double dot = 0;
                if (n < b) {
                    for (int k = 0; k < b; k++) dot += residuals[i][k] * residuals[j][k];
                } else {
                    for (double[] row : residuals) dot += row[i] * row[j];
                }
                trace2 += (i == j ? 1 : 2) * square(dot);
            }
        }
        if (!(trace2 > 0) || !Double.isFinite(trace2))
            throw new IOException("Residual covariance is undefined. Check the repeated measurements");
        return Math.max(1.0 / (b - 1), Math.min(1.0, 1.0 / ((b - 1) * trace2)));
    }
}
