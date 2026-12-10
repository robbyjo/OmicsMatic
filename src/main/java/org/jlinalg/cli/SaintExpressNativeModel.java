/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.math3.special.Gamma;
import java.util.*;

/** Control-based spectral-count mixture in the absence of a prey–prey network. */
final class SaintExpressNativeModel {
    private SaintExpressNativeModel() {}
    record Background(double eta, double meanTrue, double dispersion, int controlMean) {}
    record Score(double avg, double max, double minLogOdds, double fold, double bfdr) {
        Score withFdr(double fdr) { return new Score(avg,max,minLogOdds,fold,fdr); }
    }
    record Fit(double logPriorOdds, int iterations, boolean converged, List<Score> scores) {}

    private static final class Terms {
        final double[] positive, negative;
        final boolean[] detected;
        final boolean active;
        Terms(int[] counts, Background bg) {
            positive = new double[counts.length];
            negative = new double[counts.length];
            detected = new boolean[counts.length];
            boolean present = false;
            for (int i=0; i<counts.length; i++) {
                int y = counts[i];
                positive[i] = logP((int)Math.min(y,bg.meanTrue), bg.meanTrue, 0.1);
                negative[i] = logP((int)Math.max(y,bg.eta), bg.eta, bg.dispersion);
                detected[i] = y > 2 * bg.eta;
                present |= y > 0;
            }
            active = present;
        }
    }

    static Background background(int[] counts, int useControls) {
        int[] sorted = counts.clone();
        Arrays.sort(sorted);
        int take = Math.min(useControls, sorted.length);
        int sum = 0;
        for (int i=sorted.length-take; i<sorted.length; i++) sum += sorted[i];
        double mean = (double)sum/take;
        double eta = Math.max(0.1,mean);
        double variance = 0;
        if (take > 1) {
            // The release sorts controls descending, then libstdc++ performs
            // valarray expression sum() backwards. Reversing this fold can
            // switch the dispersion branch when variance is equal to eta.
            for (int i=sorted.length-take; i<sorted.length; i++) {
                double delta = sorted[i]-mean;
                variance += delta*delta;
            }
            variance /= take-1;
        }
        double dispersion = variance>eta ? 1-Math.sqrt(eta/variance) : 0.1;
        double offset = 5*eta - eta;
        return new Background(eta,eta+offset,dispersion,Arrays.stream(counts).sum()/counts.length);
    }

    static double logP(int k, double mean, double dispersion) {
        double lambda = mean*(1-dispersion);
        if (k==0) return -lambda;
        double shifted = lambda+k*dispersion;
        return Math.log(lambda)+(k-1)*Math.log(shifted)-shifted-Gamma.logGamma(k+1.0);
    }

    static Fit fit(SaintExpressNativeInputs.Matrix data, int maxReps, int maxControls) {
        Background[] bg = Arrays.stream(data.controls()).map(row -> background(row,maxControls)).toArray(Background[]::new);
        List<SaintExpressNativeInputs.Pair> pairs = data.pairs();
        List<Terms> all = pairs.stream().map(p -> new Terms(p.counts(),bg[p.preyIndex()])).toList();
        List<Integer> scanOrder = new ArrayList<>();
        for (int i = 0; i < all.size(); i++) if (all.get(i).active) scanOrder.add(i);
        scanOrder.sort(Comparator.comparingInt((Integer i) -> pairs.get(i).preyIndex()).thenComparing(i -> pairs.get(i).bait()));
        List<Terms> active = scanOrder.stream().map(all::get).toList();
        double beta = 0;
        double previous = completeLikelihood(active,beta);
        int iterations = 0;
        boolean converged = active.isEmpty();
        while (!converged && iterations<15) {
            iterations++;
            for (Terms t : active) {
                for (int r=0; r<t.detected.length; r++) {
                    double pos = beta+t.positive[r], neg = t.negative[r];
                    t.detected[r] = pos==neg ? !t.detected[r] : pos>neg;
                }
            }
            beta = SaintExpressNativePrior.minimize(beta, x -> priorObjective(active, x));
            double current = completeLikelihood(active,beta);
            converged = current>=previous && Math.expm1(current-previous)<0.001;
            previous = current;
        }
        List<Score> scores = new ArrayList<>();
        for (int i=0; i<pairs.size(); i++) {
            var p = pairs.get(i);
            scores.add(score(p.counts(),bg[p.preyIndex()],all.get(i),maxReps,beta));
        }
        double[] fdr = falseDiscovery(scores.stream().mapToDouble(Score::avg).toArray());
        for (int i=0; i<scores.size(); i++) scores.set(i,scores.get(i).withFdr(fdr[i]));
        return new Fit(beta,iterations,converged,List.copyOf(scores));
    }

    private static double priorObjective(List<Terms> terms, double beta) {
        double weight = Math.exp(beta);
        double present = weight / (1 + weight), absent = 1 / (1 + weight);
        double loss = 0;
        for (Terms term : terms) {
            double product = 1;
            int successes = 0;
            for (boolean detected : term.detected) {
                product *= detected ? present : absent;
                if (detected) successes++;
            }
            int n = term.detected.length;
            // Very long runs can underflow the release's replicate product.
            double logProduct = product > 0 ? Math.log(product)
                    : successes * Math.log(present) + (n - successes) * Math.log(absent);
            loss -= logProduct / n;
        }
        return loss;
    }

    private static double completeLikelihood(List<Terms> terms, double beta) {
        double result = 0;
        double logPriorNorm = Math.log1p(Math.exp(beta));
        for (Terms t : terms) {
            double total = 0;
            for (int i=0; i<t.detected.length; i++)
                total += (t.detected[i] ? beta+t.positive[i] : t.negative[i])-logPriorNorm;
            result += total/t.detected.length;
        }
        return result;
    }

    private static Score score(int[] counts, Background bg, Terms t, int maxReps, double beta) {
        double[] posterior = new double[counts.length];
        double minOdds = Double.POSITIVE_INFINITY;
        int sum = 0;
        for (int i=0; i<counts.length; i++) {
            int y = counts[i];
            sum += y;
            double mean = y >= 5 ? Math.min(bg.meanTrue,5*bg.eta) : bg.meanTrue;
            double logTrue = mean==bg.meanTrue ? t.positive[i] : logP((int)Math.min(y,mean),mean,0.1);
            double falseWeight = Math.exp(t.negative[i]-logTrue);
            minOdds = Math.min(minOdds,beta-Math.log(falseWeight));
            if (y>1 && y>bg.controlMean) {
                double trueWeight = Math.exp(beta);
                posterior[i] = trueWeight/(trueWeight+falseWeight);
            }
        }
        Arrays.sort(posterior);
        int take = Math.min(posterior.length,maxReps);
        double avg = 0;
        for (int i=posterior.length-1; i>=posterior.length-take; i--) avg += posterior[i];
        return new Score(avg/take,posterior[posterior.length-1],minOdds,((double)sum/counts.length)/bg.eta,0);
    }

    /** The release compares strictly greater unrounded averages; tied maxima all get zero. */
    static double[] falseDiscovery(double[] probabilities) {
        double[] sorted = probabilities.clone();
        Arrays.sort(sorted);
        Map<Double,Double> fdr = new HashMap<>();
        int above = 0;
        double sum = 0;
        for (int i=sorted.length-1; i>=0;) {
            double value = sorted[i];
            fdr.put(value,above==0 ? 0 : 1-sum/above);
            while (i>=0 && sorted[i]==value) {
                sum += sorted[i--];
                above++;
            }
        }
        return Arrays.stream(probabilities).map(x -> fdr.get(x)).toArray();
    }
}
