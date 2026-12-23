/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.Arrays;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** Independent-cohort summary-statistic calculations for the 2020-05-05 METAL profile. */
final class MetalPooling {
    private MetalPooling() {}
    static final String NA = "NA";
    static final String[] HEADER = ("MarkerName Allele1 Allele2 Freq1 FreqSE MinFreq MaxFreq Effect StdErr "
            + "Weight Zscore log10P Direction HetISq HetChiSq HetDf log10HetP metalLog10HetP DeclaredN").split(" ");
    private static final double LN10 = Math.log(10), LN2 = Math.log(2);

    static double finite(double x, String what) throws IOException {
        if (!Double.isFinite(x)) throw new IOException("Nonfinite " + what + ". Check scale and source precision");
        return x;
    }
    static double positive(double x, String what) throws IOException {
        if (finite(x,what) <= 0) throw new IOException("Expected positive " + what);
        return x;
    }
    static double signedZ(double sign, double logP) throws IOException {
        if (!Double.isFinite(logP) || logP > 0 || (sign == 0 && logP < 0))
            throw new IOException("Check signed EFFECT and two-sided P. A zero effect requires P=1");
        if (logP == 0) return 0;
        return Math.copySign(positive(Normal.quantile(logP-LN2,0,1,false,true),"absolute Z"),sign);
    }
    static double log10P(double z) throws IOException {
        return z == 0 ? 0 : finite((LN2 + Normal.cumulative(Math.abs(z),0,1,false,true))/LN10,"log10 P");
    }

    /** Store only the one-dimensional chi-square sample needed to estimate inflation. */
    static final class Control {
        final String requested;
        private double[] sample;
        private int n;
        private double raw;
        Control(String requested) throws IOException {
            this.requested = requested;
            if (requested.equals("auto")) sample = new double[1024];
            else raw = requested.equals("off") ? 1 : positive(MetalNative.decimal(requested,"GC lambda"),"GC lambda");
        }
        double fixed() { return Math.max(1,raw); }
        boolean auto() { return requested.equals("auto"); }
        void add(double z) throws IOException {
            if (n == sample.length) sample = Arrays.copyOf(sample,Math.multiplyExact(n,2));
            sample[n++] = finite(z*z,"genomic control chi-square");
        }
        double finish(TableWriter controls, String stage, Object study, int count) throws IOException {
            if (auto()) {
                if (count != n || n == 0) throw new IOException("Incomplete GC population");
                Arrays.sort(sample,0,n);
                // The reference selects the upper middle order statistic, including for even n.
                raw = finite(sample[n/2] / 0.4549364,"GC lambda");
                sample = null;
            }
            double applied = Math.max(1,raw);
            controls.printRecord(stage,study,count,requested,raw,applied);
            return applied;
        }
    }

    record Row(String id, String alleles, boolean complement, double estimate, double weight,
               double z, double frequency, double n) {
        Row correct(boolean stderr, double lambda) throws IOException {
            if (lambda == 1) return this;
            double adjusted = finite(z/Math.sqrt(lambda),"GC-adjusted Z");
            return new Row(id,alleles,complement,stderr ? estimate : adjusted/Math.sqrt(weight),
                    stderr ? positive(weight/lambda,"adjusted weight") : weight,adjusted,frequency,n);
        }
    }

    /** Weighted online central moments avoid subtracting large, nearly equal sums of squares. */
    static final class Marker {
        final String id, alleles;
        final boolean complement;
        final char[] direction;
        private double total, mean, q, n, frequency, variance;
        private double min = 1, max = 0;
        private double overlapWeight, effectiveN;
        private int count;

        Marker(Row row, int studies) {
            this(row.id, row.alleles, row.complement, studies);
        }

        Marker(String id, String alleles, boolean complement, int studies) {
            this.id = id;
            this.alleles = alleles;
            this.complement = complement;
            direction = new char[studies];
            Arrays.fill(direction,'?');
        }
        void add(int study, Row row) throws IOException {
            addEstimate(study, row);
            n = positive(n + row.n, "DeclaredN sum");
        }

        // A contrast has a precision but no declared sample-size or frequency fields.
        void addContrast(int study, double effect, double error) throws IOException {
            double precision = positive(1 / (error * error), "contrast inverse variance");
            addEstimate(study, new Row(id, alleles, complement, effect, precision,
                    finite(effect / error, "contrast Z"), Double.NaN, Double.NaN));
        }

        private void addEstimate(int study, Row row) throws IOException {
            if (!row.id.equals(id)) throw new IOException("Marker case collision between " + row.id + " and " + id);
            if (!row.alleles.equals(alleles)) throw new IOException("Incompatible alleles for " + id);
            if (direction[study] != '?') throw new IOException("Duplicate marker in study " + (study+1) + ": " + id);
            direction[study] = row.z > 0 ? '+' : row.z < 0 ? '-' : '0';
            double combined = positive(total + row.weight,"total weight");
            double fraction = row.weight/combined;
            double cross = total < row.weight ? total*fraction : row.weight*(total/combined);
            double delta = row.estimate - mean;
            q = finite(q + cross*delta*delta,"Cochran Q");
            mean = finite(mean + fraction*delta,"pooled estimate");
            if (Double.isFinite(row.frequency)) {
                double df = row.frequency-frequency;
                frequency += fraction*df;
                variance += cross*df*df;
                min = Math.min(min,row.frequency);
                max = Math.max(max,row.frequency);
            }
            total = combined;
            count++;
        }
        double adjustedN() { return overlapWeight==0 ? n : effectiveN; }
        double adjustedWeight() { return overlapWeight==0 ? total : overlapWeight; }
        int cohorts() { return count; }

        double estimate() { return mean; }

        double correctedQ() throws IOException {
            double displacement = mean * (1 - total / adjustedWeight());
            return finite(q + total*displacement*displacement,"corrected Q");
        }

        private static double heterogeneityLogP(double q, int df) throws IOException {
            return df == 0 || q < 1e-7 ? 0 : finite(ChiSquare.cumulative(q,df,false,true)/LN10,"heterogeneity log10 P");
        }

        double heterogeneityLogP() throws IOException { return heterogeneityLogP(correctedQ(),count-1); }

        boolean onlyIn(int study) { return count==1 && direction[study]!='?'; }

        void addOverlap(int study, Row row, double rho) throws IOException {
            double before = adjustedWeight();
            double shared = rho * Math.sqrt(before*row.weight);
            effectiveN = positive(row.n + (adjustedN()-shared),"overlap-adjusted N");
            overlapWeight = positive(row.weight + (before+2*shared),"overlap weight");
            add(study,row);
        }

        double pooledZ() throws IOException {
            return finite(overlapWeight==0 ? mean*Math.sqrt(total) : mean*total/Math.sqrt(overlapWeight),"pooled Z");
        }
        double se() throws IOException { return positive(1/Math.sqrt(total),"pooled standard error"); }
        private static double rounded(double x,int places) {
            return new BigDecimal(x).setScale(places,RoundingMode.HALF_EVEN).doubleValue();
        }
        private static double significant(double x,int digits) {
            return new BigDecimal(x).round(new MathContext(digits,RoundingMode.HALF_EVEN)).doubleValue();
        }

        /** Re-ingest printed values for the one-study second pass. Keep all primary statistics intact. */
        Row printed(boolean stderr) throws IOException {
            double pN = positive(significant(n,6),"printed DeclaredN");
            double f = min > max ? Double.NaN : rounded(frequency*(total/adjustedWeight()),4);
            if (stderr) {
                double b = rounded(mean,12);
                double s = positive(rounded(se(),12),"printed StdErr for " + id);
                return new Row(id,alleles,complement,b,positive(1/(s*s),"printed precision"),finite(b/s,"printed Z"),f,pN);
            }
            double w = positive(rounded(adjustedN(),2),"printed Weight for " + id);
            double z = pooledZ();
            double lp = log10P(z);
            // The source switches to a scientific mantissa with two decimals at |Z| >= 20.
            double logP;
            if (Math.abs(z) < 20) {
                logP = Math.log(significant(Math.pow(10,lp),4));
            } else {
                double exponent = Math.floor(lp);
                if (exponent < -999) throw new IOException("Printed P outside the supported METAL tail for " + id);
                double mantissa = rounded(Math.pow(10,lp-exponent),2);
                logP = Math.log(mantissa)+exponent*LN10;
            }
            double score = signedZ(rounded(z,3),logP);
            return new Row(id,alleles,complement,score/Math.sqrt(w),w,score,f,pN);
        }

        double reportedFrequency() { return frequency*(total/adjustedWeight()); }
        boolean outsideRange() { return min<=max && reportedFrequency()<min-1e-14; }

        boolean write(TableWriter out, boolean stderr, boolean primary, boolean overlap) throws IOException {
            String a1 = NA, a2 = NA;
            if (!alleles.isEmpty()) {
                char first = alleles.charAt(0), second = alleles.charAt(1);
                a1 = String.valueOf(complement ? other(first) : first);
                a2 = String.valueOf(complement ? other(second) : second);
            }
            int df = count-1;
            // Center independent weighted residuals at the adjusted mean without losing
            // the unadjusted moments used when the next study arrives.
            double factor = total/adjustedWeight();
            double q = correctedQ();
            double i2 = df > 0 && q > df ? 100*((q-df)/q) : 0;
            double hetP = heterogeneityLogP(q,df);
            boolean freq = min <= max;
            double original = comparisonLogP(q,df);
            double score = pooledZ();
            double spread = Math.sqrt(variance/adjustedWeight()+factor*(1-factor)*frequency*frequency);
            Object[] fields = {id,a1,a2,freq ? reportedFrequency() : NA,freq ? finite(spread,"frequency spread") : NA,
                    freq ? min : NA,freq ? max : NA,stderr ? mean : NA,stderr ? se() : NA,
                    stderr ? NA : adjustedWeight(),score,log10P(score),new String(direction),
                    primary ? i2 : NA,primary ? q : NA,primary ? df : NA,primary ? hetP : NA,primary && Double.isFinite(original) ? original : NA,n};
            if (overlap) {
                fields = Arrays.copyOf(fields,fields.length+1);
                fields[fields.length-1] = adjustedN();
            }
            out.printRecord(fields);
            return Double.isFinite(original);
        }
    }

    /**
     * Upper regularized gamma at the historical convergence tolerance. Compute the
     * small-x branch by a power series and the large-x branch by a continued fraction.
     * This auxiliary value is only for comparing printed results. A source underflow
     * or exhausted iteration budget is reported as unavailable, never a finite zero P.
     */
    static double comparisonLogP(double q, int df) {
        if (df==0 || q<1e-7) return 0;
        double a = 0.5*df, x = 0.5*q;
        double logDensity = a*Math.log(x) - x - jdistlib.math.MathFunctions.lgammafn(a);
        if (x < a+1) {
            double part = 1, series = 1;
            for (int k=1; k<=200; k++) {
                part *= x/(a+k);
                series += part;
                if (part < 3e-7*series)
                    return Math.log1p(-series*Math.exp(logDensity)/a)/LN10;
            }
        } else {
            double base = 1+x-a, c = 1e30, inv = 1/base, scale = inv;
            for (int k=1; k<=200; k++) {
                double numerator = k*(a-k), denominator = base+2*k;
                inv = 1/safeDenominator(denominator+numerator*inv);
                c = safeDenominator(denominator+numerator/c);
                double step = c*inv;
                scale *= step;
                if (Math.abs(step-1)<3e-7) {
                    double p = Math.exp(logDensity)*scale;
                    return p>0 ? Math.log10(p) : Double.NaN;
                }
            }
        }
        return Double.NaN;
    }
    private static double safeDenominator(double d) { return Math.abs(d)<1e-30 ? 1e-30 : d; }

    static char other(char allele) {
        return switch (allele) {
            case 'a' -> 't';
            case 't' -> 'a';
            case 'c' -> 'g';
            case 'g' -> 'c';
            default -> throw new IllegalArgumentException("Invalid allele " + allele);
        };
    }
}
