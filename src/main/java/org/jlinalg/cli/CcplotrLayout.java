/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/** CCPlotR option C, using circlize's sorted group and unsorted-link data frame conventions. */
final class CcplotrLayout {
    record Input(long row, String source, String target, String ligand, String receptor, double score) {
        String from() { return source + "|" + ligand; }
        String to() { return target + "|" + receptor; }
    }
    record Sector(String key, String cell, String gene, double mass, double start, double end, double gap) {
        double degrees(double position) { return start - position / mass * (start - end); }
    }
    record Chord(Input input, double value1, double value2, int order1, int order2, double x1, double x2,
                 double width, double fromAngle, double toAngle, boolean visible) {}
    record Geometry(List<Sector> sectors, List<Chord> chords) {}
    private record Weighted(Input input,double sourceWeight,double targetWeight) {}
    private static final class Allocation {
        int count;
        double extent;
        void advance(double weight) { count++; extent += Math.abs(weight); }
    }

    private CcplotrLayout() {}

    static Geometry calculate(List<Input> selected, boolean scale, List<String> warnings) {
        if (selected.isEmpty()) throw new IllegalArgumentException("No selected interactions to allocate to sectors");
        var originalMass = new LinkedHashMap<String,Double>();
        var genes = new LinkedHashMap<String,String>();
        var cells = new LinkedHashMap<String,String>();
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for (Input i : selected) {
            if (!Double.isFinite(i.score())) throw new IllegalArgumentException("Selected interaction scores must be finite");
            originalMass.merge(i.from(),Math.abs(i.score()),Double::sum);
            originalMass.merge(i.to(),Math.abs(i.score()),Double::sum);
            genes.putIfAbsent(i.from(),i.ligand());
            cells.putIfAbsent(i.from(),i.source());
            min = Math.min(min,i.score());
            max = Math.max(max,i.score());
        }
        for (Input i : selected) {
            genes.putIfAbsent(i.to(),i.receptor());
            cells.putIfAbsent(i.to(),i.target());
        }

        List<Weighted> rows = new ArrayList<>();
        for (Input i : selected) {
            double a = i.score(), b = i.score();
            if (scale) {
                a = originalMass.get(i.from()) == 0 ? 0 : a / originalMass.get(i.from());
                b = originalMass.get(i.to()) == 0 ? 0 : b / originalMass.get(i.to());
            }
            rows.add(new Weighted(i,a,b));
        }

        Map<String,Double> mass;
        double reduction = 1e-5;
        while (true) {
            var current = new LinkedHashMap<String,Double>();
            for (Weighted r : rows) {
                current.merge(r.input().from(),Math.abs(r.sourceWeight()),Double::sum);
                current.merge(r.input().to(),Math.abs(r.targetWeight()),Double::sum);
            }
            double total = current.values().stream().mapToDouble(Double::doubleValue).sum();
            if (!(total > 0) || !Double.isFinite(total)) {
                throw new IllegalArgumentException("Sector widths require positive finite total absolute score; check zero or unrepresentably large scores");
            }
            var excluded = new LinkedHashSet<String>();
            for (var entry : current.entrySet()) if (entry.getValue() / total < reduction) excluded.add(entry.getKey());
            if (excluded.isEmpty()) { mass = current; break; }
            rows.removeIf(r -> excluded.contains(r.input().from()) || excluded.contains(r.input().to()));
            warnings.add("circlize reduced " + excluded.size() + " negligible sector(s). Only retained sectors are displayed; the original CCPlotR highlight step may fail when a requested sector was reduced.");
            reduction = 1e-10;
        }

        // group is a character vector: split(names(group),group) sorts groups
        // but preserves the first-seen sector ordering within each group.
        var byCell = new TreeMap<String,List<String>>(CcplotrLayout::compareCodePoints);
        for (var key : genes.keySet()) if (mass.containsKey(key)) {
            byCell.computeIfAbsent(cells.get(key),k -> new ArrayList<>()).add(key);
        }
        double drawable = 360.0 - mass.size() - 2.0 * byCell.size();
        if (drawable <= 0) throw new IllegalArgumentException("The selected cell groups and expression sectors require at least 360 degrees of gaps; request fewer interactions");
        double total = mass.values().stream().mapToDouble(Double::doubleValue).sum();
        var sectors = new LinkedHashMap<String,Sector>();
        double start = 360;
        for (var group : byCell.entrySet()) {
            List<String> keys = group.getValue();
            for (int i = 0; i < keys.size(); i++) {
                String key = keys.get(i);
                double end = start - mass.get(key) * (drawable / total);
                double gap = i == keys.size()-1 ? 3 : 1;
                sectors.put(key,new Sector(key,group.getKey(),genes.get(key),mass.get(key),start,end,gap));
                start = end - gap;
            }
        }

        // Outgoing intervals precede incoming intervals at a shared sector.
        // link.sort=FALSE still uses link.decreasing=TRUE on both sides.
        int n = rows.size();
        var allocation = new LinkedHashMap<String,Allocation>();
        int[] o1 = new int[n], o2 = new int[n];
        double[] x1 = new double[n], x2 = new double[n];
        for (int i=n-1; i>=0; i--) {
            Weighted r=rows.get(i);
            var a=allocation.computeIfAbsent(r.input().from(),k -> new Allocation());
            a.advance(r.sourceWeight());
            o1[i]=a.count; x1[i]=a.extent;
        }
        for (int i=n-1; i>=0; i--) {
            Weighted r=rows.get(i);
            var a=allocation.computeIfAbsent(r.input().to(),k -> new Allocation());
            a.advance(r.targetWeight());
            o2[i]=a.count; x2[i]=a.extent;
        }
        if (min == max) warnings.add("All selected scores are equal. CCPlotR's score-to-line-width formula is undefined; chords.tsv records NA and the SVG uses the R graphics default line width of 1.");
        double total1 = rows.stream().mapToDouble(r->Math.abs(r.sourceWeight())).sum();
        double total2 = rows.stream().mapToDouble(r->Math.abs(r.targetWeight())).sum();
        var chords = new ArrayList<Chord>();
        for (int i=0; i<n; i++) {
            Weighted r = rows.get(i);
            Sector from = sectors.get(r.input().from()), to = sectors.get(r.input().to());
            double d1 = Math.abs(r.sourceWeight()), d2 = Math.abs(r.targetWeight());
            double a = from.degrees(x1[i] - d1), b = from.degrees(x1[i]);
            double c = to.degrees(x2[i] - d2), d = to.degrees(x2[i]);
            double width = min == max ? Double.NaN : 1 + 4*((r.input().score()-min)/(max-min));
            boolean negligible = d1 / total1 < 1e-6 && d2 / total2 < 1e-6;
            boolean overlap = overlaps(b,c,d,a);
            chords.add(new Chord(r.input(),r.sourceWeight(),r.targetWeight(),o1[i],o2[i],x1[i],x2[i],
                width,(a+b)/2,(c+d)/2,!negligible && !overlap));
        }
        return new Geometry(List.copyOf(sectors.values()),List.copyOf(chords));
    }

    private static int compareCodePoints(String a,String b) {
        int i=0,j=0;
        while(i<a.length() && j<b.length()) {
            int ca=a.codePointAt(i), cb=b.codePointAt(j);
            if(ca!=cb) return Integer.compare(ca,cb);
            i+=Character.charCount(ca); j+=Character.charCount(cb);
        }
        return Integer.compare(a.length()-i,b.length()-j);
    }

    private static boolean overlaps(double theta12,double theta21,double theta22,double theta11) {
        double first = angleDiff(theta12,theta21), second = angleDiff(theta22,theta11);
        double spans = angleDiff(theta22,theta21) + angleDiff(theta12,theta11);
        return (first <= spans && first >= second) || (second <= spans && second >= first);
    }
    private static double angleDiff(double from,double to) {
        return positiveAngle(positiveAngle(to) - positiveAngle(from));
    }
    private static double positiveAngle(double x) {
        double rem=x%360;
        return rem<0 ? rem+360 : rem;
    }

    static void draw(Path dir,List<Input> selected,Map<String,String> cellColors,Map<String,Double> expressionBySegment,
                     Map<String,String> expressionColors,List<Double> breaks,List<String> breakColors,
                     boolean scale,boolean legend,double cex,List<String> warnings) throws IOException {
        Geometry g=calculate(selected,scale,warnings);
        try(var table=VariantScoreAnalysis.output(dir,"sectors.tsv","sector","cell_type","gene","xmin","xmax",
                "start_degree","end_degree","gap_after_degree","mean_exp","cell_colour","expression_colour")) {
            for(Sector s:g.sectors()) {
                Double value=expressionBySegment.get(s.key());
                table.printRecord(s.key(),s.cell(),s.gene(),0,s.mass(),s.start(),s.end(),s.gap(),
                    value==null || !Double.isFinite(value) ? "NA" : value,
                    cellColors.getOrDefault(s.cell(),"NA"),expressionColors.getOrDefault(s.key(),"NA"));
            }
        }
        try(var table=VariantScoreAnalysis.output(dir,"chords.tsv","source_row","source_sector","target_sector","score",
                "value1","value2","o1","o2","x1","x2","source_start","target_start","source_mid_degree",
                "target_mid_degree","arrow_width","arrow_visible")) {
            for(Chord c:g.chords()) {
                Input i=c.input();
                table.printRecord(i.row(),i.from(),i.to(),i.score(),c.value1(),c.value2(),c.order1(),c.order2(),c.x1(),c.x2(),
                    c.x1()-Math.abs(c.value1()),c.x2()-Math.abs(c.value2()),c.fromAngle(),c.toAngle(),
                    Double.isFinite(c.width())?c.width():"NA",c.visible());
            }
        }
        CcplotrLayoutSvg.write(dir.resolve("circos.svg"),g,cellColors,expressionColors,breaks,breakColors,legend,cex,warnings);
    }
}
