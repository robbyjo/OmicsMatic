/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Unweighted sample point intervals, histogram slabs and bounded density eyes. */
final class GgdistNative {
    private GgdistNative() {}
    static final Set<String> OPTIONS = Set.of("input","value","group","out","widths","scale","lower","upper",
            "bin-width","orientation","side","label","limit-lower","limit-upper");
    static void run(String operation,Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path input = GgdistData.file(o,"input",manifest);
        var tr = GgdistData.Transform.parse(o);
        double[] widths = GgdistData.widths(o.getOrDefault("widths","0.66,0.95"));
        String side = o.getOrDefault("side",operation.equals("eye") ? "both" : "top");
        String orientation = o.getOrDefault("orientation","horizontal");
        if (!Set.of("both","top").contains(side) || !Set.of("horizontal","vertical").contains(orientation))
            throw new IOException("Choose --side top or both and --orientation horizontal or vertical");
        Double binWidth = o.containsKey("bin-width") ? FollowupSupport.number(o,"bin-width",1) : null;
        if (binWidth != null && (!operation.equals("slabinterval") || binWidth <= 0))
            throw new IOException("Use a positive --bin-width with slabinterval");
        var groups = GgdistData.groups(input,o,tr,warnings);
        var panels = new ArrayList<GgdistFigure.Panel>();
        var audit = new ArrayList<Map<String,Object>>();
        try (var intervals = VariantScoreAnalysis.output(dir,"intervals.tsv","group","width","median","lower","upper");
             var original = VariantScoreAnalysis.output(dir,"intervals-data-scale.tsv","group","width","median","lower","upper");
             var layer = operation.equals("pointinterval") ? null :
                     VariantScoreAnalysis.output(dir,"slab.tsv","group","x","pdf","cdf");
             var bins = operation.equals("slabinterval") ?
                     VariantScoreAnalysis.output(dir,"bins.tsv","group","lower","upper","count","pdf") : null) {
            for (var group : groups) {
                var details = new LinkedHashMap<String,Object>();
                details.put("group",group.name()); details.put("input_rows",group.input()); details.put("omitted",group.omitted());
                details.put("limit_censored",group.censored()); details.put("used",group.values().length); details.put("clipped_below",group.below()); details.put("clipped_above",group.above());
                GgdistStats.Result result;
                if (operation.equals("pointinterval")) {
                    result = new GgdistStats.Result(GgdistStats.intervals(group.values(),widths),List.of(),List.of());
                } else if (operation.equals("eye") || constant(group.values())) {
                    var estimate = GgdistEye.estimate(group.values());
                    if (Double.isFinite(estimate.bandwidth())) details.put("bandwidth",estimate.bandwidth());
                    if (estimate.fallback()) warnings.add("Group '" + group.name() + "' used the upstream nrd0 bandwidth fallback.");
                    result = new GgdistStats.Result(GgdistStats.intervals(group.values(),widths),List.of(),estimate.slab());
                } else result = GgdistStats.calculate(group.values(),widths,binWidth);
                for (var r : result.intervals()) {
                    intervals.printRecord(group.name(),r.width(),r.point(),r.lower(),r.upper());
                    original.printRecord(group.name(),r.width(),tr.original(r.point()),tr.original(r.lower()),tr.original(r.upper()));
                }
                if (layer != null) for (var s : result.slab())
                    layer.printRecord(group.name(),s.x(),s.pdf() == Double.POSITIVE_INFINITY ? "Inf" : s.pdf(),s.cdf());
                if (bins != null) for (var b : result.bins())
                    bins.printRecord(group.name(),b.lower(),b.upper(),b.count(),b.pdf());
                panels.add(new GgdistFigure.Panel(group.name(),result));
                audit.add(details);
            }
        }
        GgdistFigure.write(dir.resolve("plot.svg"),o.getOrDefault("label",o.getOrDefault("value","value")),tr,orientation,side,panels);
        manifest.put("groups",audit); manifest.put("operation",operation); manifest.put("scale",tr.log() ? "log10" : "identity");
        manifest.put("widths",Arrays.stream(widths).boxed().toList()); manifest.put("orientation",orientation); manifest.put("side",side);
    }
    private static boolean constant(double[] v) {
        for (double x : v) if (x != v[0]) return false;
        return true;
    }
}
