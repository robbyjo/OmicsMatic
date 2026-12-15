/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.DoubleSummaryStatistics;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.TreeSet;

final class MatplotlibNativeProfiles {
    private MatplotlibNativeProfiles() {}
    private record Sample(String gene, String group, String bin, String sample) {}
    private record Profile(String gene, String group) {}

    static Map<String,Double> calculate(Map<String,String> opts, List<MatplotlibNativeConcordance.Gene> genes,
            Path dir, List<String> warnings) throws IOException {
        String first=opts.get("group-a"), second=opts.get("group-b");
        if (first.isBlank() || second.isBlank() || first.equals(second))
            throw new IOException("Supply two distinct nonempty profile group names");
        var names=new HashSet<String>();
        for (var g : genes) names.add(g.name());
        var means=new HashMap<Sample,DoubleSummaryStatistics>();
        long missing=0;
        try (var t=IntogenTables.open(Path.of(opts.get("profiles")),List.of("gene","group","bin","sample","expression"))) {
            for (var r : t) {
                if (!r.isConsistent()) throw new IOException("Ragged profile record "+r.getRecordNumber());
                var s=new Sample(r.get("gene"),r.get("group"),r.get("bin"),r.get("sample"));
                if (!names.contains(s.gene) || !(s.group.equals(first)||s.group.equals(second))
                        || s.bin.isBlank() || s.sample.isBlank())
                    throw new IOException("Unknown gene, unexpected group or empty bin/sample at profile record "+r.getRecordNumber());
                double value=VariantScoreAnalysis.score(r.get("expression"));
                if (Double.isNaN(value)) { missing++; continue; }
                means.computeIfAbsent(s,k->new DoubleSummaryStatistics()).accept(value);
            }
        }
        if (missing>0) warnings.add(missing+" missing spot expressions omitted before sample averaging.");
        var batches=new HashMap<Profile,Map<String,List<Double>>>();
        for (var e : means.entrySet()) {
            var s=e.getKey();
            double mean=e.getValue().getAverage();
            if (!Double.isFinite(mean)) throw new IOException("Nonfinite sample mean for "+s.gene);
            batches.computeIfAbsent(new Profile(s.gene,s.group),k->new TreeMap<>())
                .computeIfAbsent(s.bin,k->new ArrayList<>()).add(mean);
        }
        var scores=new HashMap<String,Double>();
        int filled=0, constants=0;
        try (var t=VariantScoreAnalysis.output(dir,"profiles.tsv","gene","group","bin","n_samples",
                "median_sample_mean","centered_expression","filled_after_centering")) {
            for (var g : genes) {
                var a=batches.get(new Profile(g.name(),first));
                var b=batches.get(new Profile(g.name(),second));
                if (a==null || b==null) throw new IOException("Both groups need observed expression for "+g.name());
                var bins=new TreeSet<>(a.keySet());
                bins.addAll(b.keySet());
                double[][] centered=new double[2][bins.size()];
                int side=0;
                for (var m : List.of(a,b)) {
                    var medians=new TreeMap<String,Double>();
                    for (var e : m.entrySet()) medians.put(e.getKey(),median(e.getValue()));
                    double center=medians.values().stream().mapToDouble(Double::doubleValue).average().orElseThrow();
                    int index=0;
                    for (String bin : bins) {
                        Double v=medians.get(bin);
                        boolean absent=v==null;
                        if (absent) filled++;
                        double x=absent?0:v-center;
                        centered[side][index++]=x;
                        t.printRecord(g.name(),side==0?first:second,bin,absent?0:m.get(bin).size(),
                                absent?"NA":v,x,absent);
                    }
                    side++;
                }
                double na=norm(centered[0]),nb=norm(centered[1]);
                if (na==0 || nb==0) constants++;
                // sklearn normalizes each row before taking its dot product; near-zero norms are left alone.
                if (na<10*Math.ulp(1.0)) na=1;
                if (nb<10*Math.ulp(1.0)) nb=1;
                double cosine=0;
                for (int i=0;i<centered[0].length;i++)
                    cosine+=(centered[0][i]/na)*(centered[1][i]/nb);
                if (!Double.isFinite(cosine)) throw new IOException("Nonfinite centered cosine for "+g.name());
                scores.put(g.name(),Math.max(-1,Math.min(1,cosine)));
            }
        }
        if (filled>0) warnings.add(filled+" absent profile bins filled with zero after centering, as in the source pivot.");
        if (constants>0) warnings.add(constants+" genes have at least one zero-norm centered profile and cosine zero.");
        return scores;
    }

    private static double median(List<Double> entries) {
        entries.sort(null);
        int mid=entries.size()/2;
        return entries.size()%2==1?entries.get(mid):entries.get(mid-1)/2+entries.get(mid)/2;
    }
    private static double norm(double[] x) {
        double norm=0;
        for (double v : x) norm=Math.hypot(norm,v);
        return norm;
    }
}
