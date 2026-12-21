/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Paired observation-level comparisons and chain-aware PSIS diagnostics. */
final class LooAnalysis {
    private LooAnalysis() {}

    static TableWriter pointwise(Path dir) throws IOException {
        return output(dir,"pointwise.tsv","model","id","elpd_loo","p_loo","looic","pareto_k",
                "n_eff","mcse","r_eff","tail_length","k_threshold","high_k");
    }

    static final class Scorer {
        final String name;
        final int draws;
        private final TableWriter writer;
        private final Map<String,LooPsis.Point> values = new LinkedHashMap<>();
        private final double threshold;
        private int poor;
        private double sum;

        Scorer(String name, int draws, TableWriter writer) {
            this.name = name;
            this.draws = draws;
            this.writer = writer;
            threshold = Math.min(0.7,1-1/Math.log10(draws));
        }

        void add(String id, double[] ll, double eff) throws IOException {
            if (id.isBlank() || values.containsKey(id))
                throw new IOException("Use distinct nonempty observation IDs in "+name);
            if (ll.length!=draws) throw new IOException("Inconsistent draw count in "+name);
            var p = LooPsis.evaluate(ll,eff);
            values.put(id,p);
            sum += p.elpd();
            boolean high = !Double.isFinite(p.k()) || p.k()>threshold;
            if (high) poor++;
            writer.printRecord(name,id,p.elpd(),p.pLoo(),p.looic(),p.k(),p.nEff(),p.mcse(),
                    eff,p.tailLength(),threshold,high);
        }
    }

    static void compare(Path dir, List<Scorer> models, List<String> warnings) throws IOException {
        models.sort(Comparator.comparingDouble((Scorer s) -> s.sum).reversed());
        var best = models.get(0);
        int n = best.values.size();
        if (n<2) throw new IOException("Supply at least two observations for paired standard errors");
        var order = new ArrayList<>(best.values.keySet());
        try (var out = output(dir,"comparison.tsv","model","elpd_diff","se_elpd_diff","elpd_loo",
                "se_elpd_loo","p_loo","se_p_loo","looic","se_looic","observations","draws",
                "high_k","k_threshold")) {
            for (var s : models) {
                if (!order.equals(new ArrayList<>(s.values.keySet())))
                    throw new IOException("Use identical observation IDs in the same order in every model");
                var elpd = new Total();
                var p = new Total();
                var diff = new Total();
                for (String id : order) {
                    var row = s.values.get(id);
                    elpd.add(row.elpd());
                    p.add(row.pLoo());
                    diff.add(row.elpd()-best.values.get(id).elpd());
                }
                out.printRecord(s.name,diff.sum,diff.se(),elpd.sum,elpd.se(),p.sum,p.se(),
                        -2*elpd.sum,2*elpd.se(),n,s.draws,s.poor,s.threshold);
                if (s.poor>0) warnings.add(s.name+" has "+s.poor+" of "+n
                        +" Pareto k diagnostics above "+s.threshold+" or nonfinite. Check pointwise.tsv, "
                        +"increase effective draws and refit influential observations before trusting the comparison.");
                if (s.draws<100) warnings.add(s.name+" has fewer than 100 draws. Increase sampling for stable PSIS.");
            }
        }
        if (n<100) warnings.add("Only "+n+" observations. Treat normal-approximation standard errors cautiously.");
        if (models.size()>11) warnings.add("Comparing many models can bias selection. Confirm on independent data.");
    }

    private static final class Total {
        double sum, mean, m2;
        int n;
        void add(double x) {
            sum += x;
            double d = x-mean;
            mean += d/(++n);
            m2 += d*(x-mean);
        }
        double se() throws IOException {
            double se = Math.sqrt(m2*(n/(n-1.0)));
            if (!Double.isFinite(se) || !Double.isFinite(2*sum) || !Double.isFinite(2*se))
                throw new IOException("Totals overflowed. Check the scale of the log likelihoods");
            return se;
        }
    }

    /** ESS of shifted likelihoods, following posterior::ess_mean on split chains. */
    static double efficiency(double[] ll, int chains) throws IOException {
        if (chains<1 || ll.length%chains!=0 || ll.length/chains<6)
            throw new IOException("Use equal chain lengths with at least six draws per chain");
        int len = ll.length/chains, n = len/2, m = 2*chains;
        double max = Arrays.stream(ll).max().orElseThrow();
        double[] x = new double[n*m];
        var centers = new Total();
        for (int c=0; c<m; c++) {
            int start = (c/2)*len+(c%2)*(len-n);
            double mean = 0;
            for (int j=0; j<n; j++) mean += (x[c*n+j] = Math.exp(ll[start+j]-max));
            mean /= n;
            centers.add(mean);
            for (int j=0; j<n; j++) x[c*n+j] -= mean;
        }
        double base = covariance(x,n,0);
        double within = base*n/(n-1);
        double pooled = base+centers.m2/(m-1);
        if (!(pooled>0) || !Double.isFinite(pooled))
            throw new IOException("Undefined relative efficiency. Check chain variability or supply explicit r_eff");
        // Compute only lags needed for Geyer's initial positive and monotone sequences.
        int lag = 0;
        double even = 1, odd = 1-(within-covariance(x,n,1))/pooled;
        double sum = 0, previous = Double.POSITIVE_INFINITY;
        while (lag<n-5 && even+odd>0) {
            previous = Math.min(previous,even+odd);
            sum += previous;
            lag += 2;
            even = 1-(within-covariance(x,n,lag))/pooled;
            odd = 1-(within-covariance(x,n,lag+1))/pooled;
        }
        // posterior's 1:max_t indexing includes lag zero when max_t is zero.
        if (lag==0) sum = 1;
        double tau = -1+2*sum+(even+odd>=0 || even>0 ? even : 0);
        return (x.length/(double)ll.length)/Math.max(tau,1/Math.log10(x.length));
    }

    private static double covariance(double[] x, int n, int lag) {
        double sum = 0;
        for (int start=0; start<x.length; start+=n)
            for (int i=start; i<start+n-lag; i++) sum += x[i]*x[i+lag];
        return sum/x.length;
    }
}
