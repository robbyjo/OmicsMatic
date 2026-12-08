/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;

/** Error-free 1240K profile model from hapROH 0.70 fit_ne.MLE_ROH_Ne and roh_expectations.Expected_Roh. */
final class HaprohPopulationSize {
    private HaprohPopulationSize() {}
    private static final double WIDTH = .1;
    private static final double[] CHROMOSOME_M = {2.8426,2.688187,2.232549,2.14201,2.040477,1.917145,
            1.871491,1.680018,1.661367,1.8090949,1.5821669,1.745901,1.2551429,1.1859521,1.413411,
            1.340264,1.2849959,1.175495,1.0772971,1.082123,0.636394,0.724438};

    record Model(double[] midCm, long[] counts, int individuals) {}
    record Profile(double[] sizes, double[] logLike, int best, int lower, int upper) {}

    static Model model(List<double[]> lengthsCm, double minCm, double maxCm) {
        if (lengthsCm.isEmpty() || !Double.isFinite(minCm) || !Double.isFinite(maxCm)
                || minCm < 0 || maxCm <= minCm || maxCm > 60)
            throw new IllegalArgumentException("Supply individuals and a cM length range within [0,60]");
        double[] sourceBins = new double[601];
        for (int i=0; i<sourceBins.length; i++) sourceBins[i] = i*WIDTH;
        int first = lowerBound(sourceBins, minCm), last = lowerBound(sourceBins, maxCm);
        if (first == last) throw new IllegalArgumentException("The range must cover at least one 0.1 cM bin");
        double[] mid = new double[last-first], edges = new double[mid.length+1];
        for (int i=0; i<edges.length; i++) {
            double midpoint = sourceBins[first+i]+WIDTH/2;
            edges[i] = midpoint-WIDTH/2;
            if (i<mid.length) mid[i] = midpoint;
        }
        long[] counts = new long[mid.length];
        for (double[] individual : lengthsCm) {
            for (double cm : individual) {
                if (!Double.isFinite(cm) || cm < 0) throw new IllegalArgumentException("Invalid ROH length");
                if (cm < edges[0] || cm > edges[edges.length-1]) continue;
                // Same as Python bisect_left(...)-1 including its negative index for an exact lower edge.
                int bin = lowerBound(edges, cm)-1;
                counts[bin < 0 ? counts.length-1 : bin]++;
            }
        }
        return new Model(mid, counts, lengthsCm.size());
    }

    private static int lowerBound(double[] positions, double key) {
        int index = Arrays.binarySearch(positions, key);
        return index < 0 ? -index-1 : index;
    }

    static double logLikelihood(Model model, double haploidN) {
        if (!Double.isFinite(haploidN) || haploidN <= 0)
            throw new IllegalArgumentException("2Ne must be finite and positive");
        double logL = 0;
        for (int i=0; i<model.counts().length; i++) {
            double x = model.midCm()[i]/100;
            double density = panmicticDensity(x,haploidN);
            double rate = density/100*WIDTH;
            logL -= model.individuals()*rate;
            if (model.counts()[i] > 0) logL += model.counts()[i]*Math.log(rate);
        }
        return logL;
    }

    static double panmicticDensity(double x, double haploidN) {
        double t = 2*x + 1/haploidN;
        double density = 0;
        for (double c : CHROMOSOME_M) {
            if (x < c) density += 8*(c-x)/haploidN/(t*t*t) + 4/haploidN/(t*t);
        }
        return density;
    }

    static double cousinDensity(double x, int meioses) {
        double decay = Math.exp(-x*meioses);
        double density = 0;
        for (double c : CHROMOSOME_M) {
            if (x < c) density += (c-x)*meioses*meioses*decay + 2*decay*meioses;
        }
        return density*4*Math.scalb(1.0,-meioses);
    }

    static Profile profile(Model model, double lowN, double highN, int points, double drop) {
        if (!Double.isFinite(lowN) || !Double.isFinite(highN) || lowN <= 0 || highN <= lowN
                || !Double.isFinite(drop) || drop < 0 || points < 2)
            throw new IllegalArgumentException("Provide increasing positive 2Ne bounds, two or more points and a nonnegative likelihood drop");
        double[] sizes = new double[points], scores = new double[points];
        double low = Math.log10(lowN), high = Math.log10(highN);
        int best = 0;
        for (int i=0; i<points; i++) {
            sizes[i] = Math.pow(10, i == points-1 ? high : low+i*((high-low)/(points-1)));
            scores[i] = logLikelihood(model, sizes[i]);
            if (!Double.isFinite(scores[i])) throw new IllegalArgumentException("Nonfinite population likelihood; check the search grid and observations");
            if (scores[i] > scores[best]) best = i;
        }
        double cutoff = scores[best]-drop;
        int lower = 0, upper = points-1;
        while (scores[lower] < cutoff) lower++;
        while (scores[upper] < cutoff) upper--;
        return new Profile(sizes,scores,best,lower,upper);
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path roster = Path.of(FollowupSupport.required(options,"manifest")).toAbsolutePath().normalize();
        var data = HaprohCohort.load(roster, manifest);
        var lengths = data.samples().values().stream().map(sample -> sample.blocks().stream()
                .mapToDouble(block -> block.lengthM()*100).toArray()).toList();
        double min = FollowupSupport.number(options, "min-cm", 4), max = FollowupSupport.number(options, "max-cm", 20);
        var model = model(lengths, min, max);
        double drop = FollowupSupport.number(options,"likelihood-drop",1.92);
        var result = profile(model,FollowupSupport.number(options,"min-2ne",100),
                FollowupSupport.number(options,"max-2ne",100000),FollowupSupport.integer(options,"grid-points",1000,2,1000000),drop);
        double best = result.sizes()[result.best()], lower = result.sizes()[result.lower()], upper = result.sizes()[result.upper()];
        try (var table = VariantScoreAnalysis.output(dir,"population-size.tsv","individuals","segments_in_range",
                "min_cM","max_cM","estimate_2Ne","lower_2Ne","upper_2Ne","diploid_Ne","diploid_lower","diploid_upper",
                "log_likelihood","likelihood_drop")) {
            table.printRecord(model.individuals(),Arrays.stream(model.counts()).sum(),min,max,best,lower,upper,
                    best/2,lower/2,upper/2,result.logLike()[result.best()],drop);
        }
        try (var table = VariantScoreAnalysis.output(dir,"profile.tsv","size_2Ne","diploid_Ne","log_likelihood")) {
            for (int i=0; i<result.sizes().length; i++)
                table.printRecord(result.sizes()[i],result.sizes()[i]/2,result.logLike()[i]);
        }
        if (result.lower()==0 || result.upper()==result.sizes().length-1)
            warnings.add("The supported population-size interval reaches a search-grid endpoint. Expand --min-2ne or --max-2ne and rerun in a new output directory before interpreting that bound.");
        manifest.put("population_model","hapROH 0.70 MLE_ROH_Ne.fit_ll_profile, 22 default 1240K chromosome lengths, error_model=False");
    }
}
