/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.distribution.BinomialDistribution;

/** Scaled hapROH forward/backward recursion with one background state and one state per reference haplotype. */
final class HaprohInference {
    private HaprohInference() {}

    enum Mode { HAPLOID, DIPLOID, READCOUNTS }
    record Marker(long position, double map, long[] alternate, int altCount, int observed, int depth) {
        boolean allele(int hap) { return (alternate[hap >>> 6] & (1L << (hap & 63))) != 0; }
    }
    record Panel(List<Marker> markers, int haplotypes) {}
    record Parameters(double rohIn, double rohOut, double rohJump, double error, double referenceError, double initialCopy) {
        Parameters {
            for (double r : new double[]{rohIn, rohOut, rohJump, error, referenceError, initialCopy})
                if (!Double.isFinite(r) || r < 0) throw new IllegalArgumentException("Rates and probabilities must be finite and nonnegative");
            if (error > 1 || referenceError > 1 || initialCopy > 1 || !Double.isFinite(rohIn + rohOut + rohJump))
                throw new IllegalArgumentException("Invalid probability or transition rate");
        }
    }
    record Result(double[] posterior0, double logLikelihood) {}
    record Transition(double zeroStay, double enterCopy, double exitCopy, double otherCopy, double sameExtra) {}
    record Emission(double background, double copyRef, double copyAlt) {}

    static Transition transition(Parameters p, double distance, int haplotypes) {
        double gap = Math.min(.05, Math.max(1e-10, distance));
        double total = p.rohIn + p.rohOut;
        double integrated = total == 0 ? gap : -Math.expm1(-total * gap) / total;
        double enter = p.rohIn * integrated;
        double exit = p.rohOut * integrated;
        double copyRate = (p.rohOut + p.rohJump) * gap;
        return new Transition(1 - enter, enter / haplotypes, exit,
                (-Math.expm1(-copyRate) - exit) / haplotypes, Math.exp(-copyRate));
    }

    static Emission emission(Marker marker, int haplotypes, Mode mode, Parameters p) {
        int obs = marker.observed;
        double freq = marker.altCount / (double)haplotypes, ref = 1 - freq, err = p.error;
        if (mode == Mode.HAPLOID) {
            double copyRef = obs == 0 ? 1 - err : err;
            double copyAlt = obs == 1 ? 1 - err : err;
            return new Emission(ref * copyRef + freq * copyAlt, copyRef, copyAlt);
        }
        if (mode == Mode.DIPLOID) {
            double expected = switch (obs) { case 0 -> ref*ref; case 1 -> 2*ref*freq; default -> freq*freq; };
            return new Emission(expected*(1-err) + (1-expected)*err/2,
                    obs == 0 ? 1-err : err/2, obs == 2 ? 1-err : err/2);
        }
        double l0 = binomial(marker.depth, obs, err), l1 = binomial(marker.depth, obs, .5);
        double l2 = binomial(marker.depth, obs, 1-err), e = p.referenceError;
        return new Emission(ref*ref*l0 + 2*ref*freq*l1 + freq*freq*l2,
                (1-e)*l0 + e/2*(l1+l2), (1-e)*l2 + e/2*(l0+l1));
    }

    private static double binomial(int depth, int alt, double frequency) {
        return new BinomialDistribution(null, depth, frequency).probability(alt);
    }

    static Result infer(Panel panel, Mode mode, Parameters p) throws IOException {
        int count = panel.markers.size(), haps = panel.haplotypes;
        if (count == 0 || haps < 2) throw new IOException("At least one aligned marker and two complete reference haplotypes are required");
        if (p.initialCopy * haps > 1) throw new IOException("Initial copy probability times the reference haplotype count exceeds one; lower --initial-copy");
        double[] copies = new double[haps], forward0 = new double[count], scale = new double[count];
        Arrays.fill(copies, p.initialCopy);
        forward0[0] = 1 - haps * p.initialCopy;
        scale[0] = 1; // Upstream starts at the prior and applies the first emission at marker index 1.
        double logLikelihood = 0;
        for (int i=1; i<count; i++) {
            Marker marker = panel.markers.get(i);
            Transition t = transition(p, marker.map - panel.markers.get(i-1).map, haps);
            Emission em = emission(marker, haps, mode, p);
            double prev0 = forward0[i-1], prevR = 1-prev0;
            double background = em.background * (prev0*t.zeroStay + prevR*t.exitCopy);
            double common = prev0*t.enterCopy + prevR*t.otherCopy, sum = background;
            for (int j=0; j<haps; j++) {
                copies[j] = (marker.allele(j) ? em.copyAlt : em.copyRef) * (common + copies[j]*t.sameExtra);
                sum += copies[j];
            }
            if (!(sum > 0) || !Double.isFinite(sum)) throw new IOException("Zero or nonfinite likelihood at position " + marker.position + "; inspect observations and error rates");
            scale[i] = sum;
            forward0[i] = background/sum;
            for (int j=0; j<haps; j++) copies[j] /= sum;
            logLikelihood += Math.log(sum);
        }
        Arrays.fill(copies, 1);
        double backward0 = 1;
        for (int i=count-1; i>0; i--) {
            Marker marker = panel.markers.get(i);
            Transition t = transition(p, marker.map - panel.markers.get(i-1).map, haps);
            Emission em = emission(marker, haps, mode, p);
            forward0[i] *= backward0;
            double sum = 0;
            for (int j=0; j<haps; j++) {
                copies[j] *= marker.allele(j) ? em.copyAlt : em.copyRef;
                sum += copies[j];
            }
            double background = backward0 * em.background;
            double common = background*t.exitCopy + sum*t.otherCopy;
            for (int j=0; j<haps; j++) copies[j] = (common + copies[j]*t.sameExtra)/scale[i];
            backward0 = (background*t.zeroStay + sum*t.enterCopy)/scale[i];
        }
        forward0[0] *= backward0;
        for (int i=0; i<count; i++)
            if (!Double.isFinite(forward0[i]) || forward0[i] < -1e-9 || forward0[i] > 1+1e-9)
                throw new IOException("Invalid posterior at position " + panel.markers.get(i).position);
        return new Result(forward0, logLikelihood);
    }
}
