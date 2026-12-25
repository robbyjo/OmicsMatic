/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.StatisticalTests;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Welch tests of gland densities and paired tests of within-image arithmetic means. */
final class GlandDensity {
    private GlandDensity() {}

    private record Groups(List<Double> control, List<Double> muc6) {
        Groups() { this(new ArrayList<>(),new ArrayList<>()); }
        void add(boolean first,double v) { (first ? control : muc6).add(v); }
        void addMeans(Groups image) {
            if (!image.control.isEmpty()) control.add(mean(vector(image.control)));
            if (!image.muc6.isEmpty()) muc6.add(mean(vector(image.muc6)));
        }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        var file = AnalysisFileSupport.input(options,"input");
        String format = FollowupSupport.required(options,"format");
        var glands = GlandMeasurements.read(file.path(),format);
        var images = new TreeSet<String>();
        glands.keySet().forEach(id -> images.add(id.image()));
        String omit = options.get("exclude-image");
        if (omit!=null && !images.contains(omit))
            throw new IOException("Unknown --exclude-image. Supply the exact image name");
        meta.put("input_sha256",file.sha256());
        meta.put("format",format);
        meta.put("images",images.size());
        meta.put("glands",glands.size());
        meta.put("unit","cells per square micrometre");
        meta.put("contrast","control minus MUC6+");
        if (omit!=null) meta.put("excluded_image_sensitivity",omit);
        var names = glands.values().iterator().next().counts().keySet();
        var ids = new ArrayList<>(glands.keySet());
        ids.sort(Comparator.comparing(GlandMeasurements.Id::image).thenComparing(GlandMeasurements.Id::gland));
        warnings.add("Review the sampling unit. Welch tests treat glands as independent even within an image. "
                + "Paired tests weight each matched image equally. Confirm that images are independent for your design. "
                + "P-values are two-sided and unadjusted. Check skipped rows before interpretation.");
        try (var densities = output(dir,"densities.tsv","image","gland","group","area_um2","phenotype","count","density");
             var means = output(dir,"image-means.tsv","image","phenotype","group","glands","mean_density");
             var results = output(dir,"results.tsv","scope","image","phenotype","method","n_control","n_muc6",
                    "mean_control","mean_muc6","difference","se","df","t","p","lower","upper","status");
             var skipped = output(dir,"skipped.tsv","scope","image","phenotype","method","reason")) {
            var report = new Report(results,skipped);
            for (String name : names) {
                Map<String,Groups> byImage = new TreeMap<>();
                for (var id : ids) {
                    var g = glands.get(id);
                    long count = g.counts().get(name);
                    double density = count / g.area();
                    if (!Double.isFinite(density) || (count>0 && density==0))
                        throw new IOException("Density outside numeric range for " + id);
                    byImage.computeIfAbsent(id.image(),key -> new Groups()).add(g.control(),density);
                    densities.printRecord(id.image(),id.gland(),g.control() ? "control" : "MUC6+",g.area(),name,count,density);
                }
                report.aggregate(name,byImage,null);
                if (omit!=null) report.aggregate(name,byImage,omit);
                for (var item : byImage.entrySet()) {
                    Groups g = item.getValue();
                    means.printRecord(item.getKey(),name,"control",g.control.size(),value(mean(vector(g.control))));
                    means.printRecord(item.getKey(),name,"MUC6+",g.muc6.size(),value(mean(vector(g.muc6))));
                    report.test("by_image",item.getKey(),name,g,false,false);
                }
            }
            meta.put("tests_completed",report.completed);
            meta.put("tests_skipped",report.omitted);
            if (report.omitted>0) warnings.add("SKIPPED " + report.omitted + " comparisons. See skipped.tsv for each reason. "
                    + "Check image matching, sample sizes and variation. Do not substitute zero for missing p-values.");
        }
        file.check();
    }

    private static final class Report {
        final TableWriter results, skipped;
        int completed, omitted;
        Report(TableWriter results, TableWriter skipped) { this.results=results; this.skipped=skipped; }

        void aggregate(String name, Map<String,Groups> images, String omit) throws IOException {
            Groups glands = new Groups(), pairs = new Groups();
            boolean incomplete = false;
            for (var item : images.entrySet()) {
                if (item.getKey().equals(omit)) continue;
                Groups g = item.getValue();
                incomplete |= g.control.isEmpty() || g.muc6.isEmpty();
                glands.control.addAll(g.control);
                glands.muc6.addAll(g.muc6);
                pairs.addMeans(g);
            }
            String scope = omit==null ? "all" : "excluded";
            String key = omit==null ? "ALL" : omit;
            test(scope,key,name,glands,false,false);
            test(scope,key,name,pairs,true,incomplete);
        }

        void test(String scope,String image,String name,Groups g,boolean paired,boolean incomplete) throws IOException {
            String method = paired ? "paired" : "welch";
            double[] x = vector(g.control), y = vector(g.muc6);
            double mx = mean(x), my = mean(y), delta = mx-my;
            String reason;
            if (incomplete) reason="No matched pair for at least one image";
            else if (x.length<2 || y.length<2) reason="Need at least two observations per group";
            else {
                double se;
                if (paired) {
                    double[] diffs = new double[x.length];
                    for (int i=0;i<x.length;i++) diffs[i]=x[i]-y[i];
                    delta=mean(diffs);
                    se=standardError(diffs,delta);
                } else se=Math.hypot(standardError(x,mx),standardError(y,my));
                double ref = paired ? Math.abs(delta) : Math.max(Math.abs(mx),Math.abs(my));
                if (!Double.isFinite(se)) throw new IOException("Non-finite standard error for " + name);
                if (se==0 || se<10*Math.ulp(1.0)*ref) reason="Zero or essentially constant variation";
                else {
                    var result = paired ? StatisticalTests.pairedT(x,y,0,Alternative.TWO_SIDED,0.95)
                            : StatisticalTests.studentT(x,y,0,false,Alternative.TWO_SIDED,0.95);
                    var ci = result.confidenceInterval().orElseThrow();
                    double df = result.parameters().get("df");
                    for (double v : new double[]{df,result.statistic(),result.pValue(),ci.lower(),ci.upper()})
                        if (!Double.isFinite(v)) throw new IOException("Non-finite test for " + name);
                    results.printRecord(scope,image,name,method,x.length,y.length,mx,my,delta,se,df,
                            result.statistic(),result.pValue(),ci.lower(),ci.upper(),"ok");
                    completed++;
                    return;
                }
            }
            results.printRecord(scope,image,name,method,x.length,y.length,value(mx),value(my),
                    incomplete ? "NA" : value(delta),"NA","NA","NA","NA","NA","NA","skipped");
            skipped.printRecord(scope,image,name,method,reason);
            omitted++;
        }
    }

    private static Object value(double x) { return Double.isFinite(x) ? x : "NA"; }
    private static double[] vector(List<Double> values) { return values.stream().mapToDouble(Double::doubleValue).toArray(); }
    private static double mean(double[] x) {
        if (x.length==0) return Double.NaN;
        double result = x[0];
        for (int i=1;i<x.length;i++) result += (x[i]-result)/(i+1);
        return result;
    }
    private static double standardError(double[] values,double center) {
        double norm=0;
        for (double v : values) norm=Math.hypot(norm,v-center);
        return norm / Math.sqrt((double)values.length*(values.length-1));
    }
}
