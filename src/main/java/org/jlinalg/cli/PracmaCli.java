/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Ordered polygon vertices from the PanGIAtlas quantification notebook. */
final class PracmaCli {
    private PracmaCli() {}
    static final String HELP = """
            pracma lsqnonneg --basis TSV --observations TSV --out NEW
              Use feature as the first column in both tables and identical row order.
              One column per component or sample. Review coefficients.tsv, fit.tsv and residuals.tsv.
              Fits with cosine below 0.90 or undefined are flagged for review as in the P042 workflow.
            pracma polyarea --regions TSV --um-per-pixel NUMBER --out NEW
              One row per ROI. Supply a Points column of space-separated x,y pixel pairs.
              Keep the original columns and append signed_area_um2 and area_um2.
              Enter the image calibration explicitly. R046 used 0.4983437248734626.
              Order matters. The closing edge is implicit. Self-intersections cancel algebraically.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args[0].equals("lsqnonneg")) {
                var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                        Set.of("basis","observations","out"));
                return VariantScoreAnalysis.execute("pracma","lsqnonneg",opts,out,err,
                        (dir,manifest,warnings) -> PracmaNnls.run(opts,dir,manifest,warnings));
            }
            if (!args[0].equals("polyarea")) throw new IllegalArgumentException("Expected polyarea or lsqnonneg");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("regions","um-per-pixel","out"));
            return VariantScoreAnalysis.execute("pracma","polyarea",opts,out,err,
                    (dir,manifest,warnings) -> calculate(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pracma --help.");
            return 2;
        }
    }

    static double area(String points, double scale) throws IOException {
        String[] vertices = points.strip().split("\\s+");
        if (vertices.length < 3) throw new IOException("Expected at least three polygon vertices");
        // Sum the two product sequences separately, in the same orientation as pracma.
        var forward = new DoubleSummaryStatistics();
        var reverse = new DoubleSummaryStatistics();
        double x0 = 0, y0 = 0, lastX = 0, lastY = 0;
        for (int i = 0; i < vertices.length; i++) {
            String[] xy = vertices[i].split(",",-1);
            if (xy.length != 2) throw new IOException("Expected x,y vertex " + (i+1));
            double x = AnalysisFileSupport.number(xy[0],"x") * scale;
            double y = AnalysisFileSupport.number(xy[1],"y") * scale;
            if (i == 0) {
                x0 = x;
                y0 = y;
            } else {
                forward.accept(lastX*y);
                reverse.accept(lastY*x);
            }
            lastX = x;
            lastY = y;
        }
        double sum = (forward.getSum() + lastX*y0) - (reverse.getSum() + lastY*x0);
        if (!Double.isFinite(sum)) throw new IOException("Polygon area overflow. Check calibration");
        return sum * 0.5;
    }

    private static void calculate(Map<String,String> opts, Path dir, Map<String,Object> manifest,
            List<String> warnings) throws Exception {
        var input = AnalysisFileSupport.input(opts,"regions");
        double scale = AnalysisFileSupport.number(FollowupSupport.required(opts,"um-per-pixel"),"um-per-pixel");
        if (!(scale > 0)) throw new IOException("Supply a positive --um-per-pixel");
        long count = 0, zero = 0;
        try (var regions = AnalysisFileSupport.open(input.path(),"Points")) {
            var headers = new ArrayList<>(regions.getHeaderNames());
            if (headers.contains("signed_area_um2") || headers.contains("area_um2"))
                throw new IOException("Remove existing area columns before recalculating");
            headers.add("signed_area_um2");
            headers.add("area_um2");
            try (var result = VariantScoreAnalysis.output(dir,"regions.tsv",headers.toArray(String[]::new))) {
                for (var row : regions) {
                    double signed;
                    try {
                        signed = area(AnalysisFileSupport.field(row,"Points"),scale);
                    } catch (IOException ex) {
                        throw new IOException("Polygon row " + row.getRecordNumber() + ". " + ex.getMessage(),ex);
                    }
                    var values = new ArrayList<Object>(row.toList());
                    values.add(signed);
                    values.add(Math.abs(signed));
                    result.printRecord(values.toArray());
                    if (signed == 0) ++zero;
                    ++count;
                }
            }
        }
        input.check();
        if (count == 0) throw new IOException("Supply at least one polygon");
        if (zero != 0) warnings.add(zero + " zero-area polygons. Check vertex order, degeneracy and intersections.");
        manifest.put("regions_sha256",input.sha256());
        manifest.put("regions",count);
        manifest.put("um_per_pixel",scale);
    }
}
