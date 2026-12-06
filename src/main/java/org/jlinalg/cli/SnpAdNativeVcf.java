package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.Locale;

/** VCF fields for the ordinary and GL caller paths in the 0.3.11 release. */
final class SnpAdNativeVcf {
    private static final double LOG10 = Math.log(10);
    private final BufferedWriter writer;
    private final boolean gl, pplog;
    private final DecimalFormat glFormat = new DecimalFormat("0.00", DecimalFormatSymbols.getInstance(Locale.ROOT));
    long nonfinite;

    SnpAdNativeVcf(BufferedWriter writer, String sample, boolean gl, boolean pplog) throws IOException {
        this.writer = writer;
        this.gl = gl;
        this.pplog = pplog;
        writer.write("##fileformat=VCFv4.1\n");
        for (char base : SnpAdNative.BASES.toCharArray())
            header(base + "", "2", "Integer", "Number of " + base + " bases on forward and reverse strand");
        header("GT", "1", "String", "Genotype");
        header("DP", "1", "Integer", "Read Depth");
        header("GQ", "1", "Float", "Genotype Quality (difference between lowest and second lowest PP value)");
        header("PP", "10", "Integer", (gl ? "Normalized, " : "") + "Phred-scaled posteror probability for genotypes AA, CC, GG, TT, AC, AG, AT, CG, CT, GT, in this order");
        if (gl) header("GL", "10", "Float", "Genotype Likelihoods (log10 in order AA,AB,BB,AC,BC,CC,AD,BD,CD,DD for ref:alt = A:B,C,D)");
        writer.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n");
    }

    private void header(String id, String n, String type, String description) throws IOException {
        writer.write("##FORMAT=<ID=" + id + ",Number=" + n + ",Type=" + type + ",Description=\"" + description + "\">\n");
    }

    void write(String chrom, long pos, char ref, SnpAdNative.Site site, double[] priors) throws IOException {
        double[] scores = site.likelihood.clone();
        int best = 0;
        boolean hasImpossible = false;
        for (int g = 0; g < scores.length; g++) {
            // VCFfac_GL starts its prior loop at genotype 1; the ordinary caller starts at 0.
            if (!gl || g != 0) scores[g] += priors[g];
            if (scores[g] > scores[best]) best = g;
            if (scores[g] == Double.NEGATIVE_INFINITY) hasImpossible = true;
        }
        if (scores[best] == Double.NEGATIVE_INFINITY)
            throw new IOException("Every genotype is impossible at " + chrom + ":" + pos + ". Check the fitted error classes used by the reads.");
        if (hasImpossible) nonfinite++;

        double other = Double.NEGATIVE_INFINITY;
        for (int g = 0; g < scores.length; g++)
            if (g != best) other = logAdd(other, scores[g] - scores[best]);
        double normalizer = Math.log1p(Math.exp(other));
        double[] logPost = new double[scores.length];
        long[] pp = new long[scores.length];
        long lowest = Long.MAX_VALUE, second = Long.MAX_VALUE;
        for (int g = 0; g < scores.length; g++) {
            logPost[g] = (scores[g] - scores[best]) - normalizer;
            pp[g] = phred(gl ? scores[g] : logPost[g]);
            if (pp[g] < lowest) { second = lowest; lowest = pp[g]; }
            else if (pp[g] < second) second = pp[g];
        }
        long qual = phred(other - normalizer);
        if (gl) for (int g = 1; g < scores.length; g++) pp[g] -= lowest;
        String gt = SnpAdNative.GENOTYPES[best];
        StringBuilder alleles = new StringBuilder().append(ref);
        for (int i = 0; i < gt.length(); i++) {
            char a = gt.charAt(i);
            if (alleles.indexOf(String.valueOf(a)) < 0) alleles.append(a);
        }
        int first = alleles.indexOf(gt.substring(0, 1)), last = alleles.indexOf(gt.substring(1));
        if (gl) for (char base : SnpAdNative.BASES.toCharArray())
            if (alleles.indexOf(String.valueOf(base)) < 0) alleles.append(base);

        StringBuilder row = new StringBuilder(256);
        row.append(chrom).append('\t').append(pos).append("\t.\t").append(ref).append('\t');
        if (alleles.length() == 1) row.append('.');
        for (int i = 1; i < alleles.length(); i++) {
            if (i > 1) row.append(',');
            row.append(alleles.charAt(i));
        }
        row.append('\t').append(qual).append("\t.\t.\tGT:DP:A:C:G:T:PP:GQ");
        if (gl) row.append(":GL");
        row.append('\t').append(Math.min(first, last)).append('/').append(Math.max(first, last)).append(':').append(site.depth);
        for (int i = 0; i < 8; i += 2) row.append(':').append(site.counts[i]).append(',').append(site.counts[i+1]);
        row.append(':');
        for (int g = 0; g < pp.length; g++) {
            if (g > 0) row.append(',');
            if (pplog && !gl) row.append(shortFloat(logPost[g]));
            else row.append(pp[g]);
        }
        row.append(':').append(second - lowest);
        if (gl) {
            row.append(':');
            int ordinal = 0;
            for (int j = 0; j < 4; j++) for (int i = 0; i <= j; i++) {
                if (ordinal++ > 0) row.append(',');
                if (SnpAdNative.BASES.indexOf(ref) < 0) row.append("1.00");
                else {
                    double ll = site.likelihood[genotypeIndex(alleles.charAt(i), alleles.charAt(j))] / LOG10;
                    row.append(Double.isFinite(ll) ? glFormat.format(ll) : "-inf");
                }
            }
        }
        writer.write(row.append('\n').toString());
    }

    private static double logAdd(double a, double b) {
        if (a == Double.NEGATIVE_INFINITY) return b;
        if (b == Double.NEGATIVE_INFINITY) return a;
        return Math.max(a, b) + Math.log1p(Math.exp(-Math.abs(a-b)));
    }

    private static int genotypeIndex(char a, char b) {
        for (int i = 0; i < SnpAdNative.GENOTYPES.length; i++) {
            String gt = SnpAdNative.GENOTYPES[i];
            if ((gt.charAt(0) == a && gt.charAt(1) == b) || (gt.charAt(0) == b && gt.charAt(1) == a)) return i;
        }
        throw new IllegalArgumentException("Unsupported GL alleles " + a + b);
    }

    private static long phred(double naturalLog) {
        // The original Linux x86-64 integer output casts a positive infinite score to zero.
        return naturalLog == Double.NEGATIVE_INFINITY ? 0 : Math.round(-10 * naturalLog / LOG10);
    }

    private static String shortFloat(double x) {
        if (x == 0) return "0";
        if (x == Double.NEGATIVE_INFINITY) return "-inf";
        String s = String.format(Locale.ROOT, "%.6g", x);
        int e = s.indexOf('e');
        String digits = e < 0 ? s : s.substring(0, e);
        if (digits.indexOf('.') >= 0) {
            int end = digits.length();
            while (end > 0 && digits.charAt(end-1) == '0') end--;
            if (end > 0 && digits.charAt(end-1) == '.') end--;
            digits = digits.substring(0, end);
        }
        return e < 0 ? digits : digits + s.substring(e);
    }
}
