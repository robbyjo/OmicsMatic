/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;
import jdistlib.Normal;

/**
 * Approximate conditional and joint analysis with external hard-call LD.
 * Yang et al., Nat Genet 2012, doi:10.1038/ng.2213. Numerical conventions
 * follow GCTA 1.94.1 main/joint_meta.cpp, including the marginal denominator
 * in conditional tests and the minimum effective sample size in cross-products.
 */
public final class GctaCojo {
    private GctaCojo() {}

    /** Dosages are GWAS A1 counts in the same sample order. -1 marks missing calls. */
    public record Marker(String id, int chromosome, long position, String a1, String a2,
                         double freq, double beta, double se, double p, double n,
                         double refFreq, byte[] dosage) {}

    public enum Mode { SELECT, JOINT, CONDITION }

    public record Options(Mode mode, long windowBp, double threshold, double collinear) {
        public Options {
            Objects.requireNonNull(mode);
            require(windowBp > 0 && windowBp <= 100_000_000, "Use an LD window up to 100000 kb");
            require(threshold > 0 && threshold <= .05, "Use a selection P threshold in (0, 0.05]");
            require(collinear >= .01 && collinear <= .99, "Use a collinearity threshold between 0.01 and 0.99");
        }
    }

    public record Estimate(int index, double effectiveN, double marginalP,
                           double beta, double se, double p, String status) {}
    public record Step(String action, int index, double p) {}
    public record Result(List<Estimate> joint, List<Estimate> conditional,
                         List<Step> trace, double[][] ld) {}

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    public static Result fit(List<Marker> markers, double variance, Options options,
                             Set<String> conditioning) {
        require(markers != null && !markers.isEmpty(), "Supply at least one usable variant");
        require(variance > 0 && Double.isFinite(variance), "Invalid phenotype variance from GWAS summaries");
        require(conditioning != null && (options.mode == Mode.CONDITION) == !conditioning.isEmpty(),
                "Supply conditioning IDs only for condition mode");
        return new Analysis(markers, variance, options).run(conditioning);
    }


    /** Evaluate each target given a single named predictor, in pair order. */
    public record Pair(String target, String given) {}

    public static List<Estimate> conditionalPairs(List<Marker> markers, double variance,
                                                   Options options, List<Pair> pairs) {
        require(options.mode == Mode.CONDITION, "Use conditional settings for paired tests");
        require(!markers.isEmpty() && variance > 0 && Double.isFinite(variance), "Check markers and variance");
        Analysis scan = new Analysis(markers,variance,options);
        Map<String,Integer> ids = new HashMap<>();
        for (int i = 0; i < markers.size(); i++) ids.put(markers.get(i).id,i);
        List<Estimate> rows = new ArrayList<>();
        for (Pair p : pairs) {
            Integer a = ids.get(p.target), b = ids.get(p.given);
            require(a != null && b != null && !a.equals(b),
                    "Pair needs two distinct IDs retained after QC. Check " + p.target + " and " + p.given);
            Analysis.Model fixed = scan.new Model(List.of(b));
            rows.add(fixed.conditional(a,new double[1]));
        }
        return List.copyOf(rows);
    }

    private static double probability(double z) {
        require(Double.isFinite(z), "Invalid standardized effect. Check summary scales");
        return 2 * Normal.cumulative(-Math.abs(z), 0, 1, true, false);
    }

    private static final class Analysis {
        final List<Marker> variants;
        final Options config;
        final double variance;
        final int samples;
        final double[] h, n, refVariance, marginal;
        final List<Step> trace = new ArrayList<>();
        // Cache columns of fitted variants. Avoid storing all pairs in the scan.
        final Map<Integer,double[]> columns = new LinkedHashMap<>(16, .75f, true);
        final int cacheLimit;

        Analysis(List<Marker> variants, double variance, Options config) {
            this.variants = variants;
            this.config = config;
            this.variance = variance;
            samples = variants.get(0).dosage.length;
            int m = variants.size();
            require(samples >= 2, "Supply at least two reference samples");
            cacheLimit = (int)Math.max(1, Math.min(512, Runtime.getRuntime().maxMemory()/32/(8L*m)));
            h = new double[m];
            n = new double[m];
            refVariance = new double[m];
            marginal = new double[m];
            Set<String> names = new HashSet<>();
            for (int i = 0; i < m; i++) {
                Marker v = variants.get(i);
                require(v.id != null && !v.id.isBlank() && names.add(v.id), "Missing or duplicated variant ID");
                require(v.dosage.length == samples && v.chromosome > 0 && v.chromosome <= 22 && v.position > 0,
                        "Check autosome, position and sample count for " + v.id);
                require(v.freq > 0 && v.freq < 1 && v.se > 0 && Double.isFinite(v.se) && Double.isFinite(v.beta)
                                && v.p >= 0 && v.p <= 1 && v.n >= 10 && Double.isFinite(v.n),
                        "Invalid summary values for " + v.id);
                long sum = 0;
                int observed = 0;
                for (byte dose : v.dosage) {
                    if (dose == -1) continue;
                    if (dose < 0 || dose > 2) throw new IllegalArgumentException("Invalid dosage at " + v.id);
                    sum += dose;
                    observed++;
                }
                require(observed > 0 && Math.abs(v.refFreq - sum/(2.0*observed)) <= 1e-12,
                        "Check GWAS A1 orientation and reference frequency for " + v.id);
                refVariance[i] = covariance(v,v);
                require(refVariance[i] > 0, "No reference variation at " + v.id);
                h[i] = 2*v.freq*(1-v.freq);
                n[i] = (variance - h[i]*v.beta*v.beta)/(h[i]*v.se*v.se) + 1;
                require(n[i] > 0 && Double.isFinite(n[i]), "Invalid effective sample size for " + v.id);
                marginal[i] = probability(v.beta/v.se);
            }
        }

        // Missing calls are imputed to the observed variant mean. Their
        // centered contribution is zero, but the divisor is the full panel N.
        double covariance(Marker a, Marker b) {
            double x = 2*a.refFreq, y = 2*b.refFreq, sum = 0;
            for (int i = 0; i < samples; i++) {
                int u = a.dosage[i], v = b.dosage[i];
                if (u >= 0 && v >= 0) sum += (u-x)*(v-y);
            }
            return sum/samples;
        }

        double ld(int i, int j) {
            if (i == j) return refVariance[i];
            Marker a = variants.get(i), b = variants.get(j);
            if (a.chromosome != b.chromosome || Math.abs(a.position-b.position) >= config.windowBp) return 0;
            double[] column = columns.get(i);
            if (column == null) {
                if (columns.size() >= cacheLimit) columns.remove(columns.keySet().iterator().next());
                column = new double[variants.size()];
                Arrays.fill(column, Double.NaN);
                columns.put(i,column);
            }
            if (Double.isNaN(column[j])) column[j] = covariance(a,b);
            return column[j];
        }

        double scaled(int i, int j, double cov) {
            if (i == j) return h[i]*n[i];
            return cov * Math.min(n[i],n[j]) * Math.sqrt(h[i]*h[j]/(refVariance[i]*refVariance[j]));
        }

        final class Model {
            final int[] ids;
            final double[][] refInverse;
            final double[] effects;
            final List<Estimate> estimates = new ArrayList<>();

            Model(List<Integer> selected) {
                ids = selected.stream().mapToInt(Integer::intValue).toArray();
                int size = ids.length;
                require(size > 0 && size < samples, "Fewer fitted variants than reference samples are required");
                require(64L*size*size < Runtime.getRuntime().maxMemory()/2,
                        "Insufficient heap for this joint fit. Increase Java heap or supply a smaller region");
                double[][] ref = new double[size][size], weighted = new double[size][size];
                double[] rhs = new double[size];
                for (int i = 0; i < size; i++) {
                    int a = ids[i];
                    rhs[i] = h[a]*n[a]*variants.get(a).beta;
                    for (int j = 0; j <= i; j++) {
                        double c = ld(a,ids[j]);
                        ref[i][j] = ref[j][i] = c;
                        weighted[i][j] = weighted[j][i] = scaled(a,ids[j],c);
                    }
                }
                refInverse = inverse(ref,true);
                for (int i = 0; i < size; i++)
                    if (1 - 1/(refVariance[ids[i]]*refInverse[i][i]) > config.collinear)
                        throw new Collinear();
                double[][] precision = inverse(weighted,false);
                effects = new double[size];
                for (int i = 0; i < size; i++) {
                    int idx = ids[i];
                    effects[i] = dot(precision[i],rhs);
                    double v = variance*precision[i][i];
                    require(v > 1e-30 && Double.isFinite(v), "Invalid joint variance. Check data and LD reference");
                    estimates.add(estimate(idx,effects[i],Math.sqrt(v)));
                }
            }

            Estimate conditional(int target, double[] cov) {
                double adjustment = 0;
                for (int i = 0; i < ids.length; i++) {
                    cov[i] = ld(ids[i],target);
                    adjustment += scaled(ids[i],target,cov[i])*effects[i];
                }
                double explained = 0;
                for (int i = 0; i < ids.length; i++)
                    if (cov[i] != 0) explained += cov[i]*dot(refInverse[i],cov);
                if (explained/refVariance[target] >= config.collinear)
                    return unavailable(target,"COLLINEAR");
                double denom = h[target]*n[target], v = variance/denom;
                if (!(v > 1e-10*variance) || !Double.isFinite(v))
                    return unavailable(target,"VARIANCE_LIMIT");
                return estimate(target, variants.get(target).beta - adjustment/denom, Math.sqrt(v));
            }

            double[][] correlations() {
                double[][] result = new double[ids.length][ids.length];
                for (int i = 0; i < ids.length; i++) {
                    result[i][i] = 1;
                    for (int j = 0; j < i; j++) {
                        int a = ids[i], b = ids[j];
                        result[i][j] = result[j][i] = ld(a,b)/Math.sqrt(refVariance[a]*refVariance[b]);
                    }
                }
                return result;
            }
        }

        Estimate estimate(int i, double b, double se) {
            return new Estimate(i,n[i],marginal[i],b,se,probability(b/se),"OK");
        }

        Estimate unavailable(int i, String status) {
            return new Estimate(i,n[i],marginal[i],Double.NaN,Double.NaN,Double.NaN,status);
        }

        Model backward(List<Integer> chosen, Model model) {
            while (model != null) {
                Estimate worst = model.estimates.get(0);
                for (Estimate e : model.estimates) if (e.p > worst.p) worst = e;
                if (worst.p <= config.threshold) break;
                trace.add(new Step("REMOVE",worst.index,worst.p));
                chosen.remove(Integer.valueOf(worst.index));
                model = chosen.isEmpty() ? null : new Model(chosen);
            }
            return model;
        }

        Model select(List<Integer> chosen, BitSet left) {
            Model model = null;
            boolean defer = config.threshold > 1e-3;
            boolean singleLead = false;
            while (!left.isEmpty()) {
                if (model == null) {
                    int lead = -1;
                    double best = -1;
                    for (int i = left.nextSetBit(0); i >= 0; i = left.nextSetBit(i+1)) {
                        Marker m = variants.get(i);
                        double z = Math.abs(m.beta/m.se);
                        if (z > best) { best = z; lead = i; }
                    }
                    if (marginal[lead] >= config.threshold) break;
                    trace.add(new Step("LEAD",lead,marginal[lead]));
                    chosen.add(lead);
                    left.clear(lead);
                    model = new Model(chosen);
                    singleLead = true;
                    continue;
                }
                singleLead = false;
                List<Estimate> candidates = new ArrayList<>();
                double[] cov = new double[chosen.size()];
                for (int i = left.nextSetBit(0); i >= 0; i = left.nextSetBit(i+1)) {
                    Estimate e = model.conditional(i,cov);
                    if (e.p < config.threshold) candidates.add(e);
                }
                candidates.sort(Comparator.comparingDouble(Estimate::p));
                boolean added = false;
                for (Estimate e : candidates) {
                    left.clear(e.index);
                    int at = -Collections.binarySearch(chosen,e.index)-1;
                    chosen.add(at,e.index);
                    try {
                        model = new Model(chosen);
                        trace.add(new Step("ENTER",e.index,e.p));
                        added = true;
                        break;
                    } catch (Collinear ex) {
                        chosen.remove(at);
                        trace.add(new Step("REJECT_LD",e.index,e.p));
                    }
                }
                if (!added) break;
                if (!defer) model = backward(chosen,model);
            }
            return defer || singleLead ? backward(chosen,model) : model;
        }

        Result run(Set<String> conditioning) {
            List<Integer> chosen = new ArrayList<>();
            BitSet left = new BitSet(variants.size());
            left.set(0,variants.size());
            Model model;
            if (config.mode == Mode.SELECT) {
                model = select(chosen,left);
            } else {
                for (int i = 0; i < variants.size(); i++)
                    if (config.mode == Mode.JOINT || conditioning.contains(variants.get(i).id)) {
                        chosen.add(i);
                        left.clear(i);
                    }
                if (config.mode == Mode.CONDITION)
                    require(chosen.size() == conditioning.size(), "Conditioning IDs missing from retained markers");
                model = new Model(chosen);
            }
            if (model == null) return new Result(List.of(),List.of(),List.copyOf(trace),new double[0][0]);
            List<Estimate> conditional = new ArrayList<>();
            double[] cov = new double[chosen.size()];
            for (int i = left.nextSetBit(0); i >= 0; i = left.nextSetBit(i+1))
                conditional.add(model.conditional(i,cov));
            return new Result(List.copyOf(model.estimates),List.copyOf(conditional),
                    List.copyOf(trace),model.correlations());
        }
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i]*b[i];
        return sum;
    }

    private static final class Collinear extends IllegalArgumentException {
        private static final long serialVersionUID = 1L;
        Collinear() { super("Collinear or ill-conditioned LD reference. Check variants or use selection"); }
    }

    // Factor a symmetric covariance as L D L' and solve for its inverse by
    // columns. Use the original scale of the reference for the pivot test.
    private static double[][] inverse(double[][] a, boolean reference) {
        int size = a.length;
        double min = Double.POSITIVE_INFINITY, max = 0;
        double[] d = new double[size];
        for (int i = 0; i < size; i++) {
            for (int j = 0; j <= i; j++) {
                double s = a[i][j];
                for (int k = 0; k < j; k++) s -= a[i][k]*a[j][k]*d[k];
                if (i == j) {
                    if (!(s > 0) || !Double.isFinite(s)) throw new Collinear();
                    d[i] = s;
                    min = Math.min(min,s);
                    max = Math.max(max,s);
                } else a[i][j] = s/d[j];
            }
        }
        if (reference && Math.sqrt(max/min) > 30) throw new Collinear();
        double[][] inv = new double[size][size];
        for (int j = 0; j < size; j++) {
            double[] x = inv[j];
            x[j] = 1;
            for (int i = j+1; i < size; i++)
                for (int k = j; k < i; k++) x[i] -= a[i][k]*x[k];
            for (int i = size-1; i >= 0; i--) {
                x[i] /= d[i];
                for (int k = i+1; k < size; k++) x[i] -= a[k][i]*x[k];
            }
        }
        return inv;
    }
}
