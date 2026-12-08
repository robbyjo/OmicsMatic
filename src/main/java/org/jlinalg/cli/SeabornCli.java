/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.SeabornEstimates.*;

final class SeabornCli {
    private SeabornCli() {}
    static final String HELP = """
        seaborn scatterplot --input TSV --x COLUMN --y COLUMN [--hue COLUMN] --out NEW
        seaborn regplot --input TSV --x COLUMN --y COLUMN [--hue COLUMN] --out NEW
            [--ci 95|none --n-boot 1000 --seed 0]  Fit each hue group separately.
        seaborn kdeplot --input TSV --x COLUMN [--hue COLUMN] [--facet COLUMN --col-wrap 4] --out NEW
            [--weights COLUMN --bw-method scott|silverman|FACTOR --bw-adjust 1 --gridsize 200
             --cut 3 --clip-min X --clip-max X --common-grid false --common-norm true --fill false]
        seaborn qqplot --input TSV --x EXPECTED --y OBSERVED [--hue COLUMN] --out NEW
            Plot the supplied quantiles on their given scales with an identity line.
        Native XY commands accept labelled plain or gzip TSV and export figure.png plus plotted coordinates.
        """ + SeabornHeatmap.HELP + "\n" + SeabornOriginal.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) { out.print(HELP); return 0; }
        String op = args[0]; String[] rest = Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original")) return SeabornOriginal.run(op,rest,out,err);
        if (op.equals("heatmap") || op.equals("clustermap")) return SeabornHeatmap.run(args,out,err);
        try {
            Set<String> keys = new HashSet<>(Set.of("input","x","hue","out"));
            switch (op) {
                case "scatterplot","qqplot" -> keys.add("y");
                case "regplot" -> keys.addAll(List.of("y","ci","n-boot","seed"));
                case "kdeplot" -> keys.addAll(List.of("weights","bw-method","bw-adjust","gridsize","cut",
                        "clip-min","clip-max","common-grid","common-norm","fill","facet","col-wrap"));
                default -> throw new IllegalArgumentException("Unknown seaborn operation " + op);
            }
            Map<String,String> opts = options(rest,keys);
            List<String> warnings = new ArrayList<>();
            int[] code = {0};
            externalTransaction(opts, "seaborn "+op, (dir,manifest) -> {
                Path products = Files.createDirectory(dir.resolve("work"));
                try {
                    analyze(op,opts,products,manifest,warnings);
                } catch (NoSuchFileException e) {
                    code[0] = 3;
                    warnings.add("SKIP3. Missing input " + e.getFile() + ". Restore the input and rerun in a new output directory.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException e) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + e.getMessage() + ". Check the selected columns, values and plot options, then rerun in a new directory.");
                }
                if (code[0] == 0) try (var files = Files.list(products)) {
                    for (Path file : files.toList()) Files.move(file,dir.resolve(file.getFileName()));
                }
                removeTree(products);
                String status = code[0] == 2 ? "failed" : code[0] == 3 ? "skipped" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",status); manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# Seaborn "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            if (code[0] == 0) out.println("Wrote seaborn "+op+" to "+opts.get("out"));
            return code[0];
        } catch (Exception e) { err.println("FAIL2. "+e.getMessage()+". See seaborn --help."); return 2; }
    }

    private static void analyze(String op, Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        boolean kde = op.equals("kdeplot");
        String x = required(opts,"x"), y = kde ? null : required(opts,"y");
        String hue = opts.get("hue"), weights = opts.get("weights"), facet = opts.get("facet");
        if (facet == null && opts.containsKey("col-wrap")) throw new IOException("--col-wrap requires --facet");
        Set<String> fields = new LinkedHashSet<>(); fields.add(x);
        if (!kde) fields.add(y);
        if (hue != null) fields.add(hue);
        if (weights != null) fields.add(weights);
        if (facet != null) fields.add(facet);
        Map<String,Map<String,List<Point>>> panels = new LinkedHashMap<>();
        int dropped = 0;
        try (var table = IntogenTables.open(Path.of(required(opts,"input")),fields)) {
            for (var record : table) {
                if (!record.isConsistent()) throw new IOException("Ragged input at data row "+record.getRecordNumber());
                String group = hue == null ? "all" : record.get(hue);
                String panel = facet == null ? "all" : record.get(facet);
                double vx = value(record.get(x)), vy = kde ? 0 : value(record.get(y));
                double weight = weights == null ? 1 : value(record.get(weights));
                if (Double.isNaN(vx) || Double.isNaN(vy) || Double.isNaN(weight) || missing(group) || missing(panel)) { dropped++; continue; }
                if (weight < 0) throw new IOException("Negative density weight at data row "+record.getRecordNumber());
                panels.computeIfAbsent(panel,k->new LinkedHashMap<>()).computeIfAbsent(group,k->new ArrayList<>()).add(new Point(vx,vy,weight));
            }
        }
        if (dropped > 0) warnings.add("Omitted "+dropped+" rows with missing selected values. Check the analysis input and expected sample count.");
        if (panels.isEmpty()) throw new IOException("No complete observations in the selected columns");
        manifest.put("rows_dropped",dropped);
        Map<String,List<Point>> groups = panels.values().iterator().next();
        Map<String,Curve> curves = new LinkedHashMap<>();
        if (kde) {
            List<Point> all = panels.values().stream().flatMap(m->m.values().stream()).flatMap(Collection::stream).toList();
            if (facet != null) {
                List<String> labels = new ArrayList<>();
                List<String> palette = panels.values().stream().flatMap(m->m.keySet().stream()).distinct().toList();
                Map<String,Object> details = new LinkedHashMap<>();
                try (var index = Files.newBufferedWriter(dir.resolve("panels.tsv"))) {
                    index.write("panel\tlabel\tobservations\n");
                    for (var panel : panels.entrySet()) {
                        String key = String.format(Locale.ROOT,"panel-%04d",labels.size()+1);
                        Path path = Files.createDirectory(dir.resolve(key));
                        var estimates = new LinkedHashMap<String,Curve>();
                        var parameters = new LinkedHashMap<String,Object>();
                        var messages = new ArrayList<String>();
                        densities(opts,panel.getValue(),all,estimates,messages,parameters);
                        for (String message : messages) warnings.add(panel.getKey()+": "+message);
                        writeTables(path,panel.getValue(),estimates,true);
                        SeabornFigure.write(path.resolve("figure.png"),op,x,"Density",hue!=null,bool(opts,"fill",false),panel.getValue(),estimates,palette);
                        long count = panel.getValue().values().stream().mapToLong(List::size).sum();
                        row(index,new String[]{key,panel.getKey(),Long.toString(count)});
                        labels.add(panel.getKey());
                        details.put(key,parameters);
                    }
                }
                SeabornFigure.facets(dir,labels,integer(opts,"col-wrap",4,1,Integer.MAX_VALUE));
                manifest.put("density_panels",details);
                return;
            }
            densities(opts,groups,all,curves,warnings,manifest);
        } else if (op.equals("regplot")) {
            String interval = opts.getOrDefault("ci","95");
            double ci = interval.equalsIgnoreCase("none") ? 0 : Double.parseDouble(interval);
            if (!Double.isFinite(ci) || ci<0 || ci>100) throw new IOException("Require --ci none or a percentage from 0 through 100");
            int boots = integer(opts,"n-boot",1000,1,Integer.MAX_VALUE);
            long seed = Long.parseLong(opts.getOrDefault("seed","0"));
            if (seed < 0) throw new IOException("Require a nonnegative --seed");
            manifest.put("bootstrap_seed",seed); manifest.put("bootstrap_replicates",boots); manifest.put("ci_percent",ci);
            for (var group : groups.entrySet()) {
                Curve curve = regression(group.getValue(),ci,boots,seed);
                if (curve == null) warnings.add("Group "+group.getKey()+" has fewer than two distinct predictor values. Its points are shown without a regression line.");
                else curves.put(group.getKey(),curve);
            }
        } else if (op.equals("qqplot")) {
            for (var group : groups.entrySet()) {
                DoubleSummaryStatistics range = group.getValue().stream().mapToDouble(Point::x).summaryStatistics();
                double[] line = {range.getMin(),range.getMax()};
                curves.put(group.getKey(),new Curve(line,line,null,null));
            }
        }
        manifest.put("series_sizes",groups.entrySet().stream().collect(java.util.stream.Collectors.toMap(Map.Entry::getKey,e->e.getValue().size(),(a,b)->a,LinkedHashMap::new)));
        writeTables(dir,groups,curves,kde);
        SeabornFigure.write(dir.resolve("figure.png"),op,x,kde?"Density":y,hue!=null,bool(opts,"fill",false),groups,curves,List.copyOf(groups.keySet()));
    }

    private static boolean missing(String s) {
        return s.isBlank() || Set.of("NA","NaN","N/A","<NA>","null","#N/A","nan").contains(s.strip());
    }
    private static double value(String s) {
        if (missing(s)) return Double.NaN;
        double v = Double.parseDouble(s.strip());
        if (!Double.isFinite(v)) throw new IllegalArgumentException("Nonfinite coordinate or weight "+s);
        return v;
    }
    private static void densities(Map<String,String> opts, Map<String,List<Point>> groups, List<Point> all, Map<String,Curve> curves,
                                  List<String> warnings, Map<String,Object> manifest) throws IOException {
        double adjust = number(opts,"bw-adjust",1), cut = number(opts,"cut",3);
        double lower = opts.containsKey("clip-min") ? number(opts,"clip-min",0) : Double.NEGATIVE_INFINITY;
        double upper = opts.containsKey("clip-max") ? number(opts,"clip-max",0) : Double.POSITIVE_INFINITY;
        if (adjust<=0 || cut<0 || lower>=upper) throw new IOException("Require positive bandwidth, nonnegative cut and increasing clip limits");
        int size = integer(opts,"gridsize",200,2,Integer.MAX_VALUE);
        boolean commonNorm = bool(opts,"common-norm",true), commonGrid = bool(opts,"common-grid",false);
        String method = opts.getOrDefault("bw-method","scott");
        boolean weighted = opts.containsKey("weights");
        Kernel pooled = kernel(all,method,adjust,weighted);
        if (!(pooled.weight()>0) || !Double.isFinite(pooled.weight())) throw new IOException("Density weights must have a finite positive total");
        // Seaborn 0.12.2 always builds its support with unweighted observations.
        Kernel gridKernel = commonGrid && weighted ? kernel(all,method,adjust,false) : pooled;
        double[] shared = commonGrid && Double.isFinite(gridKernel.bandwidth()) && gridKernel.bandwidth()>0
                ? support(gridKernel,cut,lower,upper,size) : null;
        Map<String,Double> bandwidths = new LinkedHashMap<>();
        for (var group : groups.entrySet()) {
            Kernel k = kernel(group.getValue(),method,adjust,weighted);
            if (!Double.isFinite(k.bandwidth()) || k.bandwidth()<=0) {
                warnings.add("Group "+group.getKey()+" has insufficient positive-weight variation for a density estimate. Inspect the weights or distinct x values.");
                continue;
            }
            Kernel supportKernel = shared == null && weighted ? kernel(group.getValue(),method,adjust,false) : k;
            double[] grid = shared == null ? support(supportKernel,cut,lower,upper,size) : shared;
            curves.put(group.getKey(),density(group.getValue(),k,grid,commonNorm ? k.weight()/pooled.weight() : 1));
            bandwidths.put(group.getKey(),k.bandwidth());
        }
        manifest.put("bandwidths",bandwidths); manifest.put("common_norm",commonNorm); manifest.put("common_grid",commonGrid);
    }

    private static void writeTables(Path dir, Map<String,List<Point>> groups, Map<String,Curve> curves, boolean kde) throws IOException {
        if (!kde) try (BufferedWriter points = Files.newBufferedWriter(dir.resolve("points.tsv"))) {
            points.write("group\tx\ty\n");
            for (var group : groups.entrySet()) for (Point p : group.getValue())
                row(points,new String[]{group.getKey(),Double.toString(p.x()),Double.toString(p.y())});
        }
        if (kde || !curves.isEmpty()) try (BufferedWriter line = Files.newBufferedWriter(dir.resolve("curve.tsv"))) {
            line.write(kde ? "group\tx\tdensity\n" : "group\tx\ty\n");
            for (var group : curves.entrySet()) {
                Curve c = group.getValue();
                for (int i=0;i<c.x().length;i++) row(line,new String[]{group.getKey(),Double.toString(c.x()[i]),Double.toString(c.y()[i])});
            }
        }
        if (curves.values().stream().anyMatch(c->c.low()!=null)) try (BufferedWriter band = Files.newBufferedWriter(dir.resolve("band.tsv"))) {
            band.write("group\tx\tlower\tupper\n");
            for (var group : curves.entrySet()) {
                Curve c = group.getValue();
                for (int i=0;i<c.x().length;i++) row(band,new String[]{group.getKey(),Double.toString(c.x()[i]),Double.toString(c.low()[i]),Double.toString(c.high()[i])});
            }
        }
    }
}
