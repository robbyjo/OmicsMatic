/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/** Combine PLINK 2 autosomal scores by participant, then standardize the combined sums (P114). */
final class PlinkScoreTotals {
    private PlinkScoreTotals() {}

    private static final String HEADER =
            "#FID\tIID\tALLELE_CT\tDENOM\tNAMED_ALLELE_DOSAGE_SUM\tBETA_AVG\tBETA_SUM";
    private record Id(String fid, String iid) {}

    // Neumaier summation retains small chromosome contributions when large effects cancel.
    private static class Sum {
        private double sum, correction;
        void add(double value) {
            double next = sum + value;
            correction += Math.abs(sum) >= Math.abs(value) ? (sum - next) + value : (value - next) + sum;
            sum = next;
        }
        double value() { return sum + correction; }
    }

    private static final class Score extends Sum {
        long observed, denom;
        int lastChromosome;
    }

    static void combine(Map<Integer,Path> reports, Map<Integer,Integer> variants, String missing,
                        String standardize, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        if (!"mean".equals(missing) && !"omit".equals(missing))
            throw new IOException("Select mean or omit for missing allele dosages");
        if (standardize == null || !List.of("sample", "population", "none").contains(standardize))
            throw new IOException("Select sample, population or none for standardization");
        if (reports.isEmpty() || !reports.keySet().equals(variants.keySet()))
            throw new IOException("Require matching nonempty chromosome sets for reports and variant counts");
        long variantCount = 0;
        for (Integer chr : reports.keySet()) {
            if (chr == null || chr < 1 || chr > 22 || reports.get(chr) == null
                    || variants.get(chr) == null || variants.get(chr) <= 0)
                throw new IOException("Require a report and positive variant count for each selected autosome 1–22");
            variantCount += variants.get(chr);
        }

        // The lowest numbered chromosome determines output order. Retain only one running total per ID.
        var totals = new LinkedHashMap<Id,Score>();
        for (var entry : new TreeMap<>(reports).entrySet()) {
            int chr = entry.getKey();
            read(entry.getValue(), chr, 2L * variants.get(chr), missing.equals("mean"), totals);
        }
        int zeroDenom = 0, zeroObserved = 0;
        for (Score score : totals.values()) {
            if (!Double.isFinite(score.value()))
                throw new IOException("Nonfinite combined BETA_SUM. Check the chromosome scores and weight scale");
            if (score.denom == 0) zeroDenom++;
            if (score.observed == 0) zeroObserved++;
        }
        int n = totals.size() - zeroDenom;
        Scale scale = standardize.equals("none") ? null : fit(totals, n, standardize.equals("sample"));
        try (var out = Files.newBufferedWriter(dir.resolve("scores.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write("FID\tIID\tALLELE_CT\tDENOM\tBETA_SUM\tZ\n");
            for (var entry : totals.entrySet()) {
                Id id = entry.getKey();
                Score score = entry.getValue();
                String z = scale == null || score.denom == 0 ? "NA" : Double.toString(scale.z(score.value()));
                out.write(id.fid + "\t" + id.iid + "\t" + score.observed + "\t" + score.denom
                        + "\t" + score.value() + "\t" + z + "\n");
            }
        }
        manifest.put("score_samples", totals.size());
        manifest.put("score_variants", variantCount);
        manifest.put("score_standardize", standardize);
        manifest.put("score_missing", missing);
        manifest.put("score_zero_denom", zeroDenom);
        manifest.put("score_zero_observed", zeroObserved);
        manifest.put("score_normalization_n", scale == null ? 0 : n);
        if (scale != null) {
            manifest.put("score_mean", scale.mean());
            manifest.put("score_sd", scale.sd());
        }
        if (zeroDenom > 0)
            warnings.add("WARNING. " + zeroDenom + " participants have zero total DENOM. Their reported sum of "
                    + "zero conveys no observed evidence. Z is NA and they are excluded from standardization. "
                    + "Check genotype coverage before use.");
        if (zeroObserved > zeroDenom)
            warnings.add("WARNING. " + (zeroObserved - zeroDenom) + " participants have no observed alleles. "
                    + "Their scores use only mean imputation and participate in any requested standardization. "
                    + "Review genotype coverage before interpreting these scores.");
    }

    private static void read(Path report, int chr, long capacity, boolean mean, Map<Id,Score> totals)
            throws IOException {
        boolean first = totals.isEmpty();
        int rows = 0;
        long lineNumber = 1;
        try (var in = Files.newBufferedReader(report)) {
            if (!HEADER.equals(in.readLine()))
                throw new IOException("Expected tab-separated PLINK 2 header " + HEADER);
            for (String line; (line = in.readLine()) != null;) {
                lineNumber++;
                String[] f = line.split("\t", -1);
                if (f.length != 7 || invalidId(f[0]) || invalidId(f[1]))
                    throw new IOException("Require seven fields and nonempty FID and IID without whitespace");
                Id id = new Id(f[0], f[1]);
                Score score = first ? totals.computeIfAbsent(id, key -> new Score()) : totals.get(id);
                if (score == null) throw new IOException("FID and IID pair absent from the first report");
                if (score.lastChromosome == chr) throw new IOException("Duplicate FID and IID pair");
                long observed = count(f[2]), denom = count(f[3]);
                if ((observed & 1) != 0 || observed > capacity || denom != (mean ? capacity : observed))
                    throw new IOException("Check diploid ALLELE_CT, DENOM, scored variant count and missing policy");
                double named = number(f[4]), sum = number(f[6]);
                // A six-significant-digit rendering can overshoot a large integer allele count.
                double namedLimit = observed < 1_000_000L ? observed : observed + observed * 5e-6;
                if (named < 0 || named > namedLimit)
                    throw new IOException("NAMED_ALLELE_DOSAGE_SUM outside observed allele count");
                if (denom == 0) {
                    if (sum != 0 || !(f[5].equals("NA") || f[5].equalsIgnoreCase("nan")))
                        throw new IOException("Expected a zero BETA_SUM and undefined BETA_AVG for zero DENOM");
                } else {
                    // PLINK prints AVG and SUM separately with six significant digits.
                    double estimated = number(f[5]) * denom;
                    double tolerance = 1.01e-5 * Math.max(Math.abs(estimated), Math.abs(sum));
                    if (!Double.isFinite(estimated) || Math.abs(estimated - sum) > tolerance)
                        throw new IOException("BETA_AVG times DENOM disagrees with BETA_SUM");
                }
                score.lastChromosome = chr;
                score.observed += observed;
                score.denom += denom;
                score.add(sum);
                rows++;
            }
        } catch (IOException e) {
            throw new IOException("Chromosome " + chr + " .sscore line " + lineNumber + ". " + e.getMessage(), e);
        }
        if (rows == 0 || rows != totals.size())
            throw new IOException("Chromosome " + chr + " .sscore is empty or missing participants");
    }

    private static boolean invalidId(String id) {
        if (id.isEmpty()) return true;
        for (int i = 0; i < id.length(); i++)
            if (Character.isWhitespace(id.charAt(i)) || Character.isISOControl(id.charAt(i))) return true;
        return false;
    }

    private static long count(String token) throws IOException {
        try {
            for (int i = 0; i < token.length(); i++)
                if (token.charAt(i) < '0' || token.charAt(i) > '9') throw new NumberFormatException();
            return Long.parseLong(token);
        } catch (NumberFormatException e) {
            throw new IOException("Require nonnegative integer ALLELE_CT and DENOM");
        }
    }

    private static double number(String token) throws IOException {
        try {
            // Reject Java-specific hex numbers, suffixes, whitespace and nonfinite values.
            boolean nonzero = false, exponent = false;
            for (int i = 0; i < token.length(); i++) {
                char c = token.charAt(i);
                if (c == 'e' || c == 'E') exponent = true;
                else if (c >= '0' && c <= '9') nonzero |= !exponent && c != '0';
                else if (c != '.' && c != '-' && c != '+') throw new NumberFormatException();
            }
            double value = Double.parseDouble(token);
            if (Double.isFinite(value) && (value != 0 || !nonzero)) return value;
        } catch (NumberFormatException ignored) {
            // Use a consistent diagnostic, without including participant data.
        }
        throw new IOException("Require finite decimal dosage and score values");
    }

    // Work in units of a power of two near the largest score to avoid squaring very large or small values.
    // For scores of one sign, center relative to the observation nearest zero to preserve small differences.
    private record Scale(int exponent, double origin, double offset, double spread) {
        double mean() { return Math.scalb(origin + offset, exponent); }
        double sd() { return Math.scalb(spread, exponent); }
        double z(double x) { return ((Math.scalb(x, -exponent) - origin) - offset) / spread; }
    }

    private static Scale fit(Map<Id,Score> totals, int n, boolean sample) throws IOException {
        if (n < 2) throw new IOException("Standardization requires at least two participants with positive DENOM");
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for (Score s : totals.values()) if (s.denom > 0) {
            min = Math.min(min, s.value());
            max = Math.max(max, s.value());
        }
        int exponent = Math.getExponent(Math.max(Math.abs(min), Math.abs(max)));
        double origin = Math.scalb(Math.max(min, Math.min(0, max)), -exponent);
        var offsets = new Sum();
        for (Score s : totals.values()) if (s.denom > 0)
            offsets.add(Math.scalb(s.value(), -exponent) - origin);
        double offset = offsets.value() / n;
        var squares = new Sum();
        for (Score s : totals.values()) if (s.denom > 0) {
            double d = (Math.scalb(s.value(), -exponent) - origin) - offset;
            squares.add(d * d);
        }
        var result = new Scale(exponent, origin, offset, Math.sqrt(squares.value() / (sample ? n - 1 : n)));
        if (!(result.sd() > 0) || !Double.isFinite(result.sd()) || !Double.isFinite(result.mean()))
            throw new IOException("Cannot standardize constant scores or an unrepresentable mean or SD. Check BETA_SUM");
        return result;
    }
}
