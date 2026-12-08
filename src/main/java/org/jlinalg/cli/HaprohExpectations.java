/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import org.jlinalg.plot.HaprohPlot;

/** Source create_cousins_roh and create_Ne_roh use 10,000 integration points in each class. */
final class HaprohExpectations {
    private HaprohExpectations() {}
    private static final double[] EDGES = {.04,.08,.12,.20,3.0};
    private static final int POINTS = 10000;
    private static final int PER_PAGE = 24;

    static double[] expected(int degree, int n) {
        double[] lengths = new double[4];
        int m = 2*degree + 4;
        for (int k=0; k<lengths.length; k++) {
            double first = EDGES[k], last = EDGES[k+1];
            double step = (last-first)/(POINTS-1);
            // Upstream uses linspace with both endpoints and its measured first spacing as the integration width.
            double width = (first+step)-first;
            for (int i=0; i<POINTS; i++) {
                double x = (i==POINTS-1 ? last : first+i*step)+width/2;
                double density = degree == 0 ? HaprohPopulationSize.panmicticDensity(x,n)
                        : HaprohPopulationSize.cousinDensity(x,m);
                lengths[k] += density*x*width*100;
            }
        }
        return lengths;
    }

    static void plot(Path dir, List<HaprohCohort.Stats> stats, double[] cutoffs) throws IOException {
        if (!Arrays.equals(cutoffs,new double[]{4,8,12,20}))
            throw new IllegalArgumentException("--plot true requires four source length cutoffs, --cutoffs-cm 4,8,12,20");
        var reference = new ArrayList<HaprohPlot.Bar>();
        for (int d=1; d<=3; d++) reference.add(new HaprohPlot.Bar("Expected cousin degree " + d,expected(d,0)));
        for (int n : new int[]{400,800,1600,3200,6400})
            reference.add(new HaprohPlot.Bar("Expected 2Ne=" + n,expected(0,n)));
        try (var table = VariantScoreAnalysis.output(dir,"expected-length-bins.tsv","scenario","lower_cM","upper_cM","expected_sum_cM")) {
            for (var bar : reference)
                for (int k=0; k<4; k++)
                    table.printRecord(bar.label(),EDGES[k]*100,EDGES[k+1]*100,bar.lengthsCm()[k]);
        }
        var observed = new ArrayList<HaprohPlot.Bar>();
        for (var stat : stats) {
            double[] b = new double[4];
            for (int k=0; k<4; k++) b[k]=(stat.sumsM()[k]-(k==3 ? 0 : stat.sumsM()[k+1]))*100;
            observed.add(new HaprohPlot.Bar("Observed " + stat.sample().iid(),b));
        }
        double obsMax = stats.stream().mapToDouble(s -> s.sumsM()[0]*100).max().orElse(0);
        double expMax = reference.stream().mapToDouble(b -> Arrays.stream(b.lengthsCm()).sum()).max().orElseThrow();
        double yMax = 1.08*Math.max(obsMax,expMax);
        for (int i=0; i<observed.size(); i+=PER_PAGE) {
            var bars = new ArrayList<>(observed.subList(i,Math.min(i+PER_PAGE,observed.size())));
            bars.addAll(reference);
            String page = String.format(Locale.ROOT,"roh-classes-%03d.pdf",i/PER_PAGE+1);
            HaprohPlot.save(dir.resolve(page),bars,yMax);
        }
    }
}
