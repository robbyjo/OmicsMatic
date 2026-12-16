/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Quasirandom layer in the R046 age-by-organ plot, with separate organ medians. */
final class GgBeeswarmCli {
    private GgBeeswarmCli() {}
    private static final String HELP = """
            ggbeeswarm age-organ --input neighborhoods.tsv --out NEW [--old-coordinates false]
              Columns are organ, anno_group and logFC. Use stomach, duodenum, ileum or colon.
              Supply complete annotations in source order. Pooled group medians set the category order.
              Old density coordinates correspond to R before 4.4. The study did not pin that choice.
              Produces points.tsv, medians.tsv and age-organ.svg. This layer does not test significance.
              SKIP3. Restore missing files. FAIL2. Correct input or options, then retry with a new output.
              See docs/literature/ggbeeswarm.md.
            """;
    static final List<String> ORGANS = List.of("stomach","duodenum","ileum","colon");
    private record Point(long row, double logFC) {}
    private record Layer(String organ, String label, int level, List<Point> points, double median, double[] offsets) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("age-organ")) throw new IllegalArgumentException("Choose age-organ");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out","old-coordinates"));
            return VariantScoreAnalysis.execute("ggbeeswarm",args[0],opts,out,err,(dir,m,w)-> {
                var pin = input(opts,"input");
                boolean old = FollowupSupport.bool(opts,"old-coordinates",false);
                var panels = new LinkedHashMap<String,Map<String,List<Point>>>();
                var pooled = new LinkedHashMap<String,List<Point>>();
                try (var t = open(pin.path(),"organ","anno_group","logFC")) {
                    for (var row : t) {
                        String organ = field(row,"organ"), group = field(row,"anno_group");
                        if (!ORGANS.contains(organ)) throw new IOException("Use one of " + ORGANS + " at row " + row.getRecordNumber());
                        if (group.equals("NA") || !group.equals(group.strip()) || group.codePoints().anyMatch(Character::isISOControl))
                            throw new IOException("Supply complete, trimmed annotations at row " + row.getRecordNumber());
                        var point = new Point(row.getRecordNumber(),number(field(row,"logFC"),"logFC"));
                        pooled.computeIfAbsent(group,k -> new ArrayList<>()).add(point);
                        panels.computeIfAbsent(organ,k -> new LinkedHashMap<>())
                              .computeIfAbsent(group,k -> new ArrayList<>()).add(point);
                    }
                }
                if (pooled.isEmpty()) throw new IOException("Supply at least one neighborhood");
                Map<String,Double> score = new LinkedHashMap<>();
                pooled.forEach((label, values) -> score.put(label,median(values)));
                // Stable order for equal pooled medians, as in dplyr::arrange.
                var labels = new ArrayList<>(score.keySet());
                labels.sort(Comparator.comparingDouble(score::get).reversed());
                var layers = new ArrayList<Layer>();
                try (var table = output(dir,"points.tsv","input_row","organ","anno_group","logFC","level","offset","position");
                     var medians = output(dir,"medians.tsv","organ","anno_group","level","n","pooled_median","median","width")) {
                    for (String organ : ORGANS) {
                        var panel = panels.get(organ);
                        if (panel == null) continue;
                        int previous = 0, gap = Integer.MAX_VALUE;
                        for (int i = 1; i <= labels.size(); i++) if (panel.containsKey(labels.get(i-1))) {
                            if (previous != 0) gap = Math.min(gap,i - previous);
                            previous = i;
                        }
                        double width = .4 * (gap == Integer.MAX_VALUE ? 1 : gap);
                        for (int i = 1; i <= labels.size(); i++) {
                            String label = labels.get(i-1);
                            var points = panel.get(label);
                            if (points == null) continue;
                            double[] offsets = offsets(points.stream().mapToDouble(Point::logFC).toArray(),width,old);
                            double med = median(points);
                            layers.add(new Layer(organ,label,i,points,med,offsets));
                            medians.printRecord(organ,label,i,points.size(),score.get(label),med,width);
                            for (int j = 0; j < points.size(); j++) {
                                var p = points.get(j);
                                table.printRecord(p.row,organ,label,p.logFC,i,offsets[j],i+offsets[j]);
                            }
                        }
                    }
                }
                render(dir.resolve("age-organ.svg"),labels,layers,panels.keySet());
                m.put("input_sha256",pin.sha256());
                m.put("old_coordinates",old);
                m.put("density_grid",1024);
                m.put("bandwidth_adjustment",.5);
                m.put("organ_groups",layers.size());
                m.put("annotations",labels.size());
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ggbeeswarm --help.");
            return 2;
        }
    }

    private static double median(List<Point> rows) {
        double[] x = rows.stream().mapToDouble(Point::logFC).sorted().toArray();
        int k = x.length / 2;
        return x.length % 2 != 0 ? x[k] : x[k - 1] / 2 + x[k] / 2;
    }

    static double[] offsets(double[] y, double width, boolean old) throws IOException {
        double[] result = new double[y.length];
        if (y.length < 2) return result;
        Integer[] order = IntStream.range(0,y.length).boxed().toArray(Integer[]::new);
        Arrays.sort(order,Comparator.comparingDouble(i -> y[i] == 0 ? 0 : y[i]));
        double low = y[order[0]], high = y[order[y.length-1]];
        // bw.nrd0 with the 0.5 adjustment of geom_quasirandom.
        double sd = new org.apache.commons.math3.stat.descriptive.moment.StandardDeviation().evaluate(y);
        double scale = Math.min(sd,(Ggplot2Density.quantile(y,.75)-Ggplot2Density.quantile(y,.25))/1.34);
        if (scale == 0) scale = sd > 0 ? sd : Math.abs(y[0]);
        if (scale == 0) scale = 1;
        double bw = .45 * scale * Math.pow(y.length,-.2);
        var grid = Ggplot2Density.withBandwidth(y,low - 3*bw,high + 3*bw,bw,1024,old);
        double peak = Arrays.stream(grid.density()).max().orElseThrow();
        for (int rank = 1; rank <= order.length; rank++) {
            int index = order[rank-1];
            double vdc = Integer.toUnsignedLong(Integer.reverse(rank)) * 0x1.0p-32;
            double density = Ggplot2Density.interpolate(grid,y[index]) / peak;
            result[index] = width * (2 * vdc - 1) * density;
            if (!Double.isFinite(result[index])) throw new IOException("Check logFC scale for numerical overflow");
        }
        return result;
    }

    private static String escape(String label) {
        return label.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;");
    }

    private static String format(double x) { return String.format(Locale.ROOT, "%.4g",x); }

    private static void render(Path file, List<String> labels, List<Layer> layers, Set<String> present) throws IOException {
        String[] colors = {"#276BB0","#AB541B","#087E78","#9355A0"};
        int margin = 36 + 9 * labels.stream().mapToInt(String::length).max().orElseThrow();
        int width = margin + 242 * present.size() + 24, height = 162 + 50 * labels.size();
        double bound = layers.stream().flatMap(layer -> layer.points.stream()).mapToDouble(p -> Math.abs(p.logFC)).max().orElseThrow();
        if (bound == 0) bound = 1;
        try (var w = Files.newBufferedWriter(file)) {
            w.write("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " + width + " " + height + "\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#183046\">\n");
            w.write("<title>Age association by organ and annotation</title><rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
            w.write("<text x=\"22\" y=\"29\" font-weight=\"bold\" font-size=\"19\">Age by organ</text>\n");
            w.write("<text x=\"22\" y=\"50\">Neighborhood logFC · Black dots show group medians</text>\n");
            for (int i = 0; i < labels.size(); i++) {
                int y = height - 86 - i*50;
                if (i%2 == 0) w.write("<rect x=\"12\" y=\"" + (y-25) + "\" width=\"" + (width-24) + "\" height=\"50\" fill=\"#F0F5F8\"/>\n");
                w.write("<text x=\"" + (margin-8) + "\" y=\"" + (y+4) + "\" text-anchor=\"end\">" + escape(labels.get(i)) + "</text>\n");
            }
            int panel = 0;
            for (String organ : ORGANS) if (present.contains(organ)) {
                int center = margin + 121 + panel++*242;
                String color = colors[ORGANS.indexOf(organ)];
                w.write("<g text-anchor=\"middle\"><text x=\"" + center + "\" y=\"82\" font-size=\"14\" font-weight=\"bold\" fill=\"" + color + "\">" + organ + "</text>\n");
                w.write("<path d=\"M " + center + " 98 V " + (height-61) + "\" stroke=\"#708090\" stroke-dasharray=\"3 4\"/>\n");
                for (int k = -1; k <= 1; k++)
                    w.write("<text x=\"" + (center + k*92) + "\" y=\"" + (height-39) + "\">" + (k==0 ? "0" : format(k*bound)) + "</text>\n");
                w.write("<text x=\"" + center + "\" y=\"" + (height-16) + "\">logFC</text>\n");
                for (Layer layer : layers) if (layer.organ.equals(organ)) {
                    int y = height-86-(layer.level-1)*50;
                    for (int i = 0; i < layer.points.size(); i++) {
                        var point = layer.points.get(i);
                        double px = center + point.logFC/bound*92;
                        double py = y - layer.offsets[i]*50;
                        w.write("<circle cx=\"" + px + "\" cy=\"" + py + "\" r=\"2.6\" fill=\"" + color + "\" fill-opacity=\"0.64\"><title>Row " + point.row + " · " + point.logFC + "</title></circle>\n");
                    }
                    w.write("<circle cx=\"" + (center + layer.median/bound*92) + "\" cy=\"" + y + "\" r=\"4\" fill=\"black\" stroke=\"white\"><title>Median " + layer.median + "</title></circle>\n");
                }
                w.write("</g>\n");
            }
            w.write("</svg>\n");
        }
    }
}
