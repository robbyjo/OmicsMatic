/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.stats.MassKde2d;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class MassKde2dCli {
    private MassKde2dCli() {}

    private record Point(int index, String id, String group, double x, double y) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && args[0].equals("--help"))) {
            out.println("""
                mass-kde2d --input TSV --out NEW --x X --y Y [--group hub] [--id id] [--plot true]
                  Grid options  [--n 25 or 8,11] [--h 4 or 4,8] [--lims xmin,xmax,ymin,ymax]
                  P051 options  --group hub --profile display|core --assign nearest|bilinear
                Use finite coordinates and unique IDs. Bandwidth h = 4 kernel standard deviations.
                Each group has its own density grid. Profiles fix n=100 and automatic ranges and bandwidths.
                Display retains density >= q15. Core retains density > q80. Assignment is an explicit assumption.
                Read summary.tsv and grid.tsv, plus points.tsv for profiles and plots.tsv for SVGs.
                Exit 3 skips missing input. Exit 2 signals invalid data or options. See WARNINGS.md on failure.
                """);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input","out","x","y","group","id",
                    "profile","assign","n","h","lims","plot"));
            return VariantScoreAnalysis.execute("mass-kde2d","density",opts,out,err,
                    (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mass-kde2d --help.");
            return 2;
        }
    }

    private static double[] numbers(Map<String,String> opts, String key) throws IOException {
        if (!opts.containsKey(key)) return null;
        String[] parts = opts.get(key).split(",",-1);
        double[] values = new double[parts.length];
        for (int i=0; i<parts.length; i++) values[i] = number(parts[i],"--"+key);
        return values;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        String xc = FollowupSupport.required(opts,"x"), yc = FollowupSupport.required(opts,"y");
        String gc = opts.get("group"), ic = opts.get("id");
        boolean plot = FollowupSupport.bool(opts,"plot",false);
        boolean profile = opts.containsKey("profile");
        String mode = opts.getOrDefault("profile","grid"), method = opts.getOrDefault("assign","none");
        if (profile) {
            if (!Set.of("display","core").contains(mode) || gc == null ||
                    !Set.of("nearest","bilinear").contains(method) ||
                    !Collections.disjoint(opts.keySet(),List.of("h","n","lims")))
                throw new IOException("Use --profile display|core with --group and --assign nearest|bilinear. Omit --n, --h and --lims");
        } else if (opts.containsKey("assign")) {
            throw new IOException("Use --assign only with a profile");
        }
        String[] sizes = opts.getOrDefault("n",profile ? "100" : "25").split(",",-1);
        if (sizes.length > 2) throw new IOException("Use one or two integers for --n");
        int nx = positive(sizes[0],"--n"), ny = positive(sizes[sizes.length-1],"--n");
        double[] h = numbers(opts,"h"), limits = numbers(opts,"lims");
        var fields = new ArrayList<>(List.of(xc,yc));
        if (gc != null) fields.add(gc);
        if (ic != null) fields.add(ic);
        if (fields.stream().anyMatch(String::isBlank) || new HashSet<>(fields).size() != fields.size())
            throw new IOException("Choose distinct named columns for coordinates, group and ID");
        var pin = input(opts,"input");
        var groups = new LinkedHashMap<String,List<Point>>();
        var points = new ArrayList<Point>();
        var ids = new HashSet<String>();
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var table = open(pin.path(),format,fields.toArray(String[]::new))) {
            for (var record : table) {
                int index = points.size();
                String id = ic == null ? Integer.toString(index+1) : field(record,ic);
                String group = gc == null ? "all" : field(record,gc);
                if (ic != null && !ids.add(id)) throw new IOException("Duplicate ID at row "+(index+1));
                if (group.chars().anyMatch(Character::isISOControl) || id.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Remove control characters from group and ID at row "+(index+1));
                var p = new Point(index,id,group,number(field(record,xc),xc+" at row "+(index+1)),
                        number(field(record,yc),yc+" at row "+(index+1)));
                groups.computeIfAbsent(group,k -> new ArrayList<>()).add(p);
                points.add(p);
            }
        }
        pin.check();
        if (points.isEmpty()) throw new IOException("Provide at least one data row");
        manifest.put("input_sha256",pin.sha256());
        manifest.put("groups",groups.size());
        manifest.put("points",points.size());
        if (profile) warnings.add("P051 does not specify the grid-to-point assignment. This run uses "+method+
                ". Compare both methods before interpreting selections. Display includes ties at q15. Core excludes ties at q80.");
        if (plot && (nx < 2 || ny < 2))
            throw new IOException("Plotting requires at least two grid values per axis");
        double[] density = new double[points.size()];
        boolean[] keep = new boolean[points.size()];
        try (var grid = output(dir,"grid.tsv","group","ix","iy","x","y","density");
             var summary = output(dir,"summary.tsv","group","points","nx","ny","hx","hy",
                     "sigma_x","sigma_y","xmin","xmax","ymin","ymax","cutoff","selected");
             var plots = plot ? output(dir,"plots.tsv","group","file") : null) {
            int number = 0;
            for (var entry : groups.entrySet()) {
                String label = entry.getKey();
                var rows = entry.getValue();
                double[] x = rows.stream().mapToDouble(Point::x).toArray();
                double[] y = rows.stream().mapToDouble(Point::y).toArray();
                MassKde2d.Grid g;
                try {
                    g = MassKde2d.estimate(x,y,nx,ny,h,limits);
                } catch (IllegalArgumentException ex) {
                    throw new IOException("Group "+label+". "+ex.getMessage(),ex);
                }
                for (int j=0; j<ny; j++) for (int i=0; i<nx; i++)
                    grid.printRecord(label,i+1,j+1,g.x()[i],g.y()[j],g.z()[i][j]);
                double cutoff = Double.NaN;
                int count = 0;
                boolean[] selected = null;
                if (profile) {
                    boolean core = mode.equals("core");
                    selected = new boolean[x.length];
                    double[] samples = new double[x.length];
                    var assignment = MassKde2d.Assignment.valueOf(method.toUpperCase(Locale.ROOT));
                    for (int i=0; i<x.length; i++) samples[i] = g.sample(x[i],y[i],assignment);
                    cutoff = MassKde2d.quantile(samples,core ? .8 : .15);
                    for (int i=0; i<x.length; i++) {
                        int index = rows.get(i).index();
                        density[index] = samples[i];
                        selected[i] = core ? samples[i] > cutoff : samples[i] >= cutoff;
                        keep[index] = selected[i];
                        if (selected[i]) count++;
                    }
                    if (count == 0) warnings.add("Group "+label+" has no points passing the cutoff. Inspect ties in points.tsv.");
                }
                summary.printRecord(label,x.length,nx,ny,g.hx(),g.hy(),g.hx()/4,g.hy()/4,
                        g.x()[0],g.x()[nx-1],g.y()[0],g.y()[ny-1],profile ? cutoff : "",profile ? count : "");
                if (plot) {
                    String file = "plot-"+(++number)+".svg";
                    MassKdePlot.write(dir.resolve(file),label,g.x(),g.y(),g.z(),x,y,selected,mode,method,cutoff);
                    plots.printRecord(label,file);
                }
            }
        }
        if (profile) {
            try (var table = output(dir,"points.tsv","row","id","group","x","y","density","selected")) {
                for (Point p : points)
                    table.printRecord(p.index()+1,p.id(),p.group(),p.x(),p.y(),density[p.index()],keep[p.index()]);
            }
        }
    }
}
