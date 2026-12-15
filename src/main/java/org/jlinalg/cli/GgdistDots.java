/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVPrinter;

/** Fixed-viewport compact beeswarm centers for the unweighted ggdist dot layer. */
final class GgdistDots {
    static final Set<String> OPTIONS = Set.of("input","value","group","out","observation","alpha","baseline-column",
        "bin-width","bin-width-npc","panel-width-in","panel-height-in","axis-min","axis-max","side","orientation",
        "lower","upper","limit-lower","limit-upper","scale","label","color");
    static final String HELP = """
            ggdist dots --input TSV --value COLUMN --group COLUMN --bin-width WIDTH --out NEW
              Supply --bin-width in plotting-scale units or --bin-width-npc as a fraction of the panel.
              --side top|both  --orientation horizontal|vertical  --scale identity|log10
              --axis-min N --axis-max N are plotting-scale viewport bounds. --lower/--upper clip raw data.
              --panel-width-in W --panel-height-in H specify the physical data panel, excluding margins.
              --baseline-column COLUMN (normalized group baseline), --observation COLUMN, --alpha COLUMN, --color COLUMN (#RRGGBB)
              Replay ggdist original --stat swarm for a device's automatically chosen bin width.
            """;
    private static final double DOT_SIZE = 1.07;
    private record Item(long row, String id, double value, double alpha, double baseline, String color) {}
    private record Dot(String group, Item item, double x, double y, double baseline, String color) {}
    private GgdistDots() {}

    static void run(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path input = GgdistData.file(o,"input",manifest);
        var transform = GgdistData.Transform.parse(o);
        String side = o.getOrDefault("side","top"), orientation = o.getOrDefault("orientation","horizontal");
        if (!Set.of("top","both").contains(side)) throw new IllegalArgumentException("Use --side top or both");
        if (!Set.of("horizontal","vertical").contains(orientation)) throw new IllegalArgumentException("Use --orientation horizontal or vertical");
        boolean horizontal = orientation.equals("horizontal");
        double panelWidth = positive(o,"panel-width-in",7), panelHeight = positive(o,"panel-height-in",5);
        if (o.containsKey("bin-width") == o.containsKey("bin-width-npc")) {
            throw new IllegalArgumentException("Supply exactly one of --bin-width (plotting-scale units) or --bin-width-npc (panel fraction); ggdist original --stat swarm records the automatically selected width");
        }
        int omitted = 0;
        var groups = new LinkedHashMap<String,List<Item>>();
        try (var reader = GwasE2gTsv.open(input)) {
            var header = GenomeStudioInputs.header(reader,input);
            var columns = header.names();
            int valueCol = GgdistData.column(columns,o.getOrDefault("value","value"));
            int groupCol = optionalColumn(columns,o,"group"), alphaCol = optionalColumn(columns,o,"alpha");
            int idCol = optionalColumn(columns,o,"observation"), baselineCol = optionalColumn(columns,o,"baseline-column");
            int colorCol = optionalColumn(columns,o,"color");
            try (var rows = header.format().parse(reader)) {
                for (var row : rows) {
                    GgdistData.size(row,columns.size());
                    long i = row.getRecordNumber();
                    double val, alpha, base;
                    try {
                        val = transform.apply(GgdistData.number(row.get(valueCol)));
                        alpha = alphaCol < 0 ? 1 : GgdistData.number(row.get(alphaCol));
                        base = baselineCol < 0 ? Double.NaN : GgdistData.number(row.get(baselineCol));
                    } catch (NumberFormatException ex) { throw new IOException("Nonnumeric dot coordinate or aesthetic on row " + i,ex); }
                    if (!Double.isFinite(val)) { omitted++; continue; }
                    if (!(alpha >= 0 && alpha <= 1)) throw new IOException("Expected alpha in [0,1] on row " + i);
                    if (baselineCol >= 0 && !(base >= 0 && base <= 1)) throw new IOException("Expected baseline in [0,1] on row " + i);
                    String group = groupCol < 0 ? "all" : row.get(groupCol);
                    var items = groups.computeIfAbsent(group,k -> new ArrayList<>());
                    if (baselineCol >= 0 && !items.isEmpty() && items.get(0).baseline() != base) {
                        throw new IOException("The baseline must be constant within group '" + group + "'");
                    }
                    String color = colorCol < 0 ? null : row.get(colorCol);
                    if (color != null && !color.matches("#[0-9a-fA-F]{6}")) throw new IOException("Supply #RRGGBB colors on row " + i);
                    items.add(new Item(i,idCol < 0 ? Long.toString(i) : row.get(idCol),val,alpha,base,color));
                }
            }
        }
        if (groups.isEmpty()) throw new IOException("No finite dot coordinates after transformation");
        if (omitted > 0) warnings.add("Omitted " + omitted + " missing, nonfinite or out-of-limit observations.");
        double lo = groups.values().stream().flatMap(List::stream).mapToDouble(Item::value).min().orElseThrow();
        double hi = groups.values().stream().flatMap(List::stream).mapToDouble(Item::value).max().orElseThrow();
        double pad = lo == hi ? .5 : .05 * (hi - lo);
        double axisMin = numeric(o,"axis-min",lo - pad), axisMax = numeric(o,"axis-max",hi + pad);
        if (!(axisMin < axisMax) || !Double.isFinite(axisMax-axisMin)) throw new IllegalArgumentException("Require finite --axis-min < --axis-max");
        double bin = o.containsKey("bin-width") ? positive(o,"bin-width",0) / (axisMax - axisMin) : positive(o,"bin-width-npc",0);
        if (!(bin > 0 && Double.isFinite(bin))) throw new IllegalArgumentException("Bin width is unrepresentable in the requested viewport");
        double ratio = horizontal ? panelWidth / panelHeight : panelHeight / panelWidth;
        double height = bin * DOT_SIZE * ratio;
        if (!(height > 0 && Double.isFinite(height))) throw new IllegalArgumentException("Invalid physical dot spacing; check dimensions and bin width");
        var dots = new ArrayList<Dot>();
        int g = 0;
        int outside = 0;
        for (var entry : groups.entrySet()) {
            var items = entry.getValue();
            double base = items.get(0).baseline();
            if (Double.isNaN(base)) base = (g + .6) / (groups.size() + .2);
            String color = GgdistFigure.color(entry.getKey(),g++);
            double[] positions = new double[items.size()];
            for (int i = 0; i < positions.length; i++) {
                positions[i] = (items.get(i).value() - axisMin) / (axisMax - axisMin);
                if (!Double.isFinite(positions[i])) throw new IOException("Unrepresentable normalized coordinate on row " + items.get(i).row());
            }
            double[] offsets = offsets(positions,bin,side.equals("both"));
            for (int i = 0; i < offsets.length; i++) {
                double cross = base + offsets[i] * height + (side.equals("top") ? height / 2 : 0);
                double x = horizontal ? positions[i] : cross, y = horizontal ? cross : positions[i];
                if (x < 0 || x > 1 || y < 0 || y > 1) outside++;
                Item item = items.get(i);
                dots.add(new Dot(entry.getKey(),item,x,y,base,item.color() == null ? color : item.color()));
            }
        }
        if (outside > 0) warnings.add(outside + " centers fall outside the specified panel. Coordinates are retained in dots.tsv; the SVG clips the viewport.");
        dots.sort(Comparator.comparingLong(d -> d.item().row()));
        try (var writer = Files.newBufferedWriter(dir.resolve("dots.tsv"),StandardCharsets.UTF_8);
             var tsv = new CSVPrinter(writer,CSVFormat.TDF)) {
            tsv.printRecord("source_row","observation","group","position","x_npc","y_npc","baseline_npc","alpha","colour");
            for (Dot d : dots) tsv.printRecord(d.item().row(),d.item().id(),d.group(),d.item().value(),d.x(),d.y(),d.baseline(),d.item().alpha(),d.color());
        }
        draw(dir.resolve("dots.svg"),o.getOrDefault("label",o.getOrDefault("value","value")),dots,
            panelWidth,panelHeight,axisMin,axisMax,bin,horizontal,transform);
        manifest.put("observations",dots.size());
        manifest.put("groups",groups.size());
        manifest.put("binwidth_npc",bin);
        manifest.put("binwidth_scale",bin * (axisMax - axisMin));
        manifest.put("panel_width_in",panelWidth);
        manifest.put("panel_height_in",panelHeight);
        manifest.put("axis_min",axisMin);
        manifest.put("axis_max",axisMax);
        manifest.put("dot_size_ratio",DOT_SIZE);
        manifest.put("side",side);
        manifest.put("orientation",orientation);
    }

    /** Ascending priority, stable ties and compact placement, in units of center spacing. */
    static double[] offsets(double[] positions, double bin, boolean both) {
        int n = positions.length;
        Integer[] order = new Integer[n];
        for (int i = 0; i < n; i++) order[i] = i;
        Arrays.sort(order,Comparator.comparingDouble(i -> positions[i]));
        double[] normalized = new double[n], above = new double[n], below = new double[n], best = new double[n];
        boolean[] used = new boolean[n];
        for (int i = 0; i < n; i++) normalized[i] = positions[i] / bin;
        for (int step = 0; step < n; step++) {
            int next = -1;
            for (int i : order) {
                if (!used[i] && (next < 0 || Math.abs(best[i]) < Math.abs(best[next]))) next = i;
            }
            used[next] = true;
            for (int i : order) {
                if (used[i]) continue;
                double dx = Math.abs(normalized[i] - normalized[next]);
                if (dx >= 1) continue;
                double dy = Math.sqrt(1 - dx * dx);
                above[i] = Math.max(above[i],best[next] + dy);
                if (both) below[i] = Math.min(below[i],best[next] - dy);
                best[i] = both && -below[i] < above[i] ? below[i] : above[i];
            }
        }
        return best;
    }

    private static int optionalColumn(Map<String,Integer> columns,Map<String,String> o,String key) throws IOException {
        return o.containsKey(key) ? GgdistData.column(columns,o.get(key)) : -1;
    }
    private static double numeric(Map<String,String> o,String key,double fallback) {
        double n = o.containsKey(key) ? Double.parseDouble(o.get(key)) : fallback;
        if (!Double.isFinite(n)) throw new IllegalArgumentException("--" + key + " must be finite");
        return n;
    }
    private static double positive(Map<String,String> o,String key,double fallback) {
        double n = numeric(o,key,fallback);
        if (!(n > 0)) throw new IllegalArgumentException("--" + key + " must be positive");
        return n;
    }

    private static void draw(Path file,String label,List<Dot> dots,double widthIn,double heightIn,
                             double low,double high,double bin,boolean horizontal,GgdistData.Transform transform) throws IOException {
        double width = 96 * widthIn, height = 96 * heightIn, left = 110, top = 20;
        double radius = (horizontal ? width : height) * bin * DOT_SIZE / 2;
        StringBuilder s = new StringBuilder("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" font-family=\"system-ui,sans-serif\" viewBox=\"0 0 ");
        s.append(left + width + 24).append(' ').append(top + height + 70).append("\"><title>").append(GgdistFigure.xml(label)).append("</title>");
        s.append("<rect width=\"100%\" height=\"100%\" fill=\"white\"/><defs><clipPath id=\"panel\"><rect x=\"")
            .append(left).append("\" y=\"").append(top).append("\" width=\"").append(width).append("\" height=\"").append(height).append("\"/></clipPath></defs>");
        var baselines = new LinkedHashMap<String,Double>();
        dots.forEach(d -> baselines.putIfAbsent(d.group(),d.baseline()));
        for (var e : baselines.entrySet()) {
            if (horizontal) GgdistFigure.text(s,left - 8,top + (1 - e.getValue()) * height + 4,"end",e.getKey());
            else GgdistFigure.text(s,left + e.getValue()*width,top + height + 20,"middle",e.getKey());
        }
        s.append("<g clip-path=\"url(#panel)\">");
        var ordered = new ArrayList<>(dots);
        ordered.sort(Comparator.comparingDouble((Dot d) -> horizontal ? d.x() : d.y()).thenComparingDouble(d -> horizontal ? d.y() : d.x()));
        for (Dot d : ordered) {
            s.append("<circle cx=\"").append(left + width * d.x()).append("\" cy=\"").append(top + height * (1 - d.y()))
                .append("\" r=\"").append(radius).append("\" fill=\"").append(d.color()).append("\" fill-opacity=\"")
                .append(d.item().alpha()).append("\"><title>").append(GgdistFigure.xml(d.group() + " " + d.item().id())).append("</title></circle>");
        }
        s.append("</g>");
        for (int i = 0; i <= 4; i++) {
            double f = i * .25;
            String tick = GgdistFigure.value(transform.original((1-f)*low + f*high));
            if (horizontal) GgdistFigure.text(s,left+f*width,top+height+20,"middle",tick);
            else GgdistFigure.text(s,left-7,top+(1-f)*height+4,"end",tick);
        }
        if (horizontal) GgdistFigure.text(s,left+width/2,top+height+48,"middle",label);
        else {
            s.append("<g transform=\"translate(17 ").append(top + height/2).append(") rotate(-90)\">");
            GgdistFigure.text(s,0,0,"middle",label);
            s.append("</g>");
        }
        s.append("</svg>\n");
        Files.writeString(file,s,StandardCharsets.UTF_8);
    }
}
