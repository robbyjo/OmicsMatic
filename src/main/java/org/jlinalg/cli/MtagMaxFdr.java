/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import jdistlib.Normal;

/**
 * MTAG 1.0.8 fdr and MTAG_var_Z_jt_c, Maghzian, Walters and Turley,
 * commit 9e17f3cf1fbcf57b6bc466daefdc51fd0de3c5dc. Stream the simplex in source order.
 */
final class MtagMaxFdr {
    private final int traits, intervals, states;
    private final double[][] omega, scaled, pivots;
    private final int[] bits;
    private final double[] prob, fdr, numerator, denominator;
    private final List<Profile> profiles;
    private final double critical;
    private final BufferedWriter grid, results;
    final double[] maximum;
    final long[] index;
    final long candidates;
    long accepted, noOverlap, indefinite;

    /** Conditional Z variance coefficients for one rounded N profile. */
    static final class Profile {
        final long count;
        final double[][][] cross;
        final double[] noise;
        Profile(MtagAlgebra.Covariance cov, double[] n, long count) {
            int t = cov.traits;
            this.count = count;
            cross = new double[t][t][t];
            noise = new double[t];
            double[][] error = new double[t][t];
            for (int i=0;i<t;i++) for (int j=0;j<t;j++)
                error[i][j] = (1/Math.sqrt(n[i])) * cov.sigma[i][j] * (1/Math.sqrt(n[j]));
            for (int k=0;k<t;k++) {
                double[] ratios = new double[t];
                double[][] matrix = new double[t][t], transpose = new double[t][t];
                double tau = cov.omega[k][k];
                for (int i=0;i<t;i++) {
                    ratios[i] = cov.omega[i][k] / tau;
                    for (int j=0;j<t;j++)
                        transpose[j][i] = matrix[i][j] = cov.omega[i][j]
                                - cov.omega[i][k]*cov.omega[j][k]/tau + error[i][j];
                }
                double[] left = MtagAlgebra.solve(transpose,ratios);
                double[] right = MtagAlgebra.solve(matrix,ratios);
                double norm = 0;
                for (int i=0;i<t;i++) norm += ratios[i]*right[i];
                if (!(norm>0) || !Double.isFinite(norm))
                    throw new ArithmeticException("Check the MTAG conditional covariance denominator");
                for (int i=0;i<t;i++) for (int j=0;j<t;j++) {
                    cross[k][i][j] = left[i]*right[j]/norm;
                    noise[k] += cross[k][i][j]*error[i][j];
                }
            }
        }
    }

    static long candidates(int traits, int intervals) {
        if (traits<2 || traits>8 || intervals<1)
            throw new IllegalArgumentException("Use 2 to 8 traits and positive intervals");
        // Binomial(intervals + states - 1, states - 1).
        long n = 1;
        for (int i=1;i<(1<<traits);i++) {
            n = n*(intervals+(long)i)/i;
            if (n>4_000_000) throw new IllegalArgumentException(
                    "Grid exceeds 4000000 candidates. Check trait count and --intervals. A coarser grid changes the estimate");
        }
        return n;
    }

    MtagMaxFdr(double[][] omega, int intervals, double p, List<Profile> profiles,
               BufferedWriter grid, BufferedWriter results) {
        this.traits = omega.length;
        this.intervals = intervals;
        this.candidates = candidates(traits,intervals);
        this.omega = omega;
        this.profiles = profiles;
        this.grid = grid;
        this.results = results;
        if (profiles.isEmpty() || !(p>0 && p<1)) throw new IllegalArgumentException("Require observations and 0 < p-sig < 1");
        critical = Normal.quantile(p/2,0,1,false,false);
        if (!Double.isFinite(critical)) throw new ArithmeticException("Unassessable significance threshold");
        states = 1<<traits;
        bits = new int[traits];
        for (int j=0;j<traits;j++) bits[j] = 1<<(traits-1-j);
        prob = new double[states];
        scaled = new double[traits][traits];
        pivots = new double[traits][traits];
        numerator = new double[traits];
        denominator = new double[traits];
        fdr = new double[traits];
        maximum = new double[traits];
        Arrays.fill(maximum,-1);
        index = new long[traits];
    }

    void run() throws IOException {
        enumerate(0,intervals);
        if (accepted==0 || noOverlap+indefinite+accepted!=candidates)
            throw new IOException("Incomplete or empty MTAG grid. Check covariance matrices and intervals");
    }

    private void enumerate(int state, int remaining) throws IOException {
        if (state==states-1) {
            prob[state] = remaining/(double)intervals;
            evaluate();
        } else {
            for (int i=0;i<=remaining;i++) {
                prob[state] = i/(double)intervals;
                enumerate(state+1,remaining-i);
            }
        }
    }

    private void evaluate() throws IOException {
        for (int i=0;i<traits;i++) for (int j=0;j<=i;j++) {
            int both = bits[i]|bits[j];
            double mass = 0;
            for (int s=both;s<states;s++) if ((s&both)==both) mass += prob[s];
            if (mass==0) { noOverlap++; return; }
            double v = omega[i][j]/mass;
            if (!Double.isFinite(v)) throw new ArithmeticException("Nonfinite conditional covariance");
            scaled[i][j] = scaled[j][i] = v;
        }
        if (!admissible()) { indefinite++; return; }
        Arrays.fill(numerator,0);
        Arrays.fill(denominator,0);
        for (int s=0;s<states;s++) if (prob[s]!=0) {
            for (Profile profile : profiles) {
                double weight = prob[s]*profile.count;
                for (int t=0;t<traits;t++) {
                    double variance = profile.noise[t];
                    for (int i=0;i<traits;i++) if ((s&bits[i])!=0)
                        for (int j=0;j<traits;j++) if ((s&bits[j])!=0)
                            variance += scaled[i][j]*profile.cross[t][i][j];
                    if (!(variance>0) || !Double.isFinite(variance))
                        throw new ArithmeticException("Nonpositive or nonfinite conditional Z variance");
                    // N frequencies multiply both joint probabilities. The common
                    // normalizer cancels in the ratio. Never average the FDRs.
                    double significant = weight*MtagAlgebra.p(critical/Math.sqrt(variance));
                    denominator[t] += significant;
                    if ((s&bits[t])==0) numerator[t] += significant;
                }
            }
        }
        for (int k=0;k<traits;k++) {
            fdr[k] = numerator[k]/denominator[k];
            if (!(fdr[k]>=0 && fdr[k]<=1))
                throw new ArithmeticException("Undefined MTAG FDR. Check --p-sig and conditional power");
            if (fdr[k]>maximum[k]) {
                index[k] = accepted;
                maximum[k] = fdr[k];
            }
        }
        write(grid,prob);
        write(results,fdr);
        accepted++;
    }

    private boolean admissible() {
        if (traits==2)
            return Math.sqrt(scaled[0][0]*scaled[1][1]) >= Math.abs(scaled[0][1]);
        // Fast interior test. Recheck a near-zero pivot with the exact binary64
        // rational PSD test used by the MTAG auditor, without adding jitter.
        for (int i=0;i<traits;i++) for (int j=0;j<=i;j++) {
            double value = scaled[i][j];
            for (int k=0;k<j;k++) value -= pivots[i][k]*pivots[j][k];
            if (i==j) {
                if (!Double.isFinite(value) || Math.abs(value)<=1e-10*scaled[i][i])
                    return MtagAlgebra.positiveSemidefinite(scaled);
                if (value<0) return false;
                pivots[i][i] = Math.sqrt(value);
            } else pivots[i][j] = value/pivots[j][j];
        }
        return true;
    }

    private static void write(BufferedWriter stream, double[] values) throws IOException {
        for (int i=0;i<values.length;i++) {
            if (i!=0) stream.write('\t');
            stream.write(Double.toString(values[i]));
        }
        stream.write('\n');
    }
}
