/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native P040 unit-cofactor calls and the rrscale 1.0 asinh transformation family. */
final class RrscaleCli {
    private RrscaleCli() {}
    private static final String HELP = """
            rrscale asinh --input COUNTS.tsv [--images CELLS.tsv] [--lambda 1] --out NEW
              Start with marker, then one column per cell. Use raw counts for the P040 notebook.
              The optional cell and sample_id mapping also produces asinh of raw image means.
            rrscale inverse|derivative --input MATRIX.tsv [--lambda 1] --out NEW
              Use the same matrix layout. Lambda is the rrscale parameter. Zero gives identity
              or derivative one. P040's unqualified asinh(counts/1) agrees with lambda one.
              Review transformed.tsv and WARNINGS.md, including nonfinite input and result counts.
              SKIP3. Restore files. FAIL2. Check headers, IDs, values and options. Use new output.
              See docs/literature/rrscale.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            if (!Set.of("asinh","inverse","derivative").contains(op))
                throw new IllegalArgumentException("Choose asinh, inverse or derivative");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),op.equals("asinh")
                    ? Set.of("input","lambda","images","out") : Set.of("input","lambda","out"));
            return VariantScoreAnalysis.execute("rrscale",op,opts,out,err,(dir,m,w) -> {
                Pin data = input(opts,"input");
                Pin images = opts.containsKey("images") ? input(opts,"images") : null;
                double lambda = FollowupSupport.number(opts,"lambda",1);
                m.put("input_sha256",data.sha256());
                m.put("lambda",lambda);
                if (images!=null) m.put("images_sha256",images.sha256());
                if (op.equals("asinh") && lambda==1)
                    w.add("P040 uses unqualified asinh. Its notebook does not establish that rrscale was called.");
                else w.add("This is a parameterized rrscale calculation. Use asinh with lambda 1 for the P040 notebook.");
                transform(data.path(),images,dir,op,lambda,m,w);
                data.check();
                if (images!=null) images.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See rrscale --help.");
            return 2;
        }
    }

    private static double asinh(double x) {
        double a = Math.abs(x);
        // Avoid cancellation around zero and avoid squaring the largest finite inputs.
        double y = a>0x1p28 ? Math.log(a)+Math.log(2)
                : Math.log1p(a+a*a/(1+Math.sqrt(1+a*a)));
        return Math.copySign(y,x);
    }

    private static double apply(String op, double y, double lambda) {
        if (lambda==0) return op.equals("derivative") ? 1 : y;
        return switch (op) {
            case "asinh" -> asinh(lambda*y)/lambda;
            case "inverse" -> Math.sinh(lambda*y)/lambda;
            // Keep the package's separate squares, including their overflow behavior.
            case "derivative" -> 1/Math.sqrt(1+(lambda*lambda)*(y*y));
            default -> throw new IllegalArgumentException("Unknown operation");
        };
    }

    private static double parse(String text, String name) throws IOException {
        return switch (text) {
            case "NA","NaN" -> Double.NaN;
            case "Inf","+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> number(text,name);
        };
    }

    private static String format(double x, boolean missing) {
        if (missing) return "NA";
        if (Double.isInfinite(x)) return x<0 ? "-Inf" : "Inf";
        return Double.toString(x);
    }

    private record Groups(String[] header, int[] group, int[] counts) {}

    private static Groups grouping(Pin image, List<String> header, Path dir) throws IOException {
        Map<String,String> names = new HashMap<>();
        try (var rows = open(image.path(),"cell","sample_id")) {
            for (var row : rows) {
                String cell = field(row,"cell"), id = field(row,"sample_id");
                if (id.equals("marker") || id.equals("NA")) throw new IOException("Supply a distinct, nonmissing sample_id");
                if (names.put(cell,id)!=null) throw new IOException("Duplicate mapped cell " + cell);
            }
        }
        if (!names.keySet().equals(new HashSet<>(header.subList(1,header.size()))))
            throw new IOException("Provide exactly one image assignment per input cell");
        var index = new LinkedHashMap<String,Integer>();
        int[] group = new int[header.size()];
        for (int j=1; j<header.size(); j++)
            group[j] = index.computeIfAbsent(names.get(header.get(j)),k -> index.size()+1);
        String[] cols = new String[index.size()+1];
        cols[0] = "marker";
        int[] counts = new int[cols.length];
        for (int j=1; j<group.length; j++) counts[group[j]]++;
        try (var info = output(dir,"images.tsv","sample_id","cells")) {
            for (var item : index.entrySet()) {
                cols[item.getValue()] = item.getKey();
                info.printRecord(item.getKey(),counts[item.getValue()]);
            }
        }
        return new Groups(cols,group,counts);
    }

    private static void transform(Path file, Pin images, Path dir, String op, double lambda,
                                  Map<String,Object> manifest, List<String> warnings) throws Exception {
        long inputFlags=0, outputFlags=0, imageFlags=0;
        Set<String> ids = new HashSet<>();
        try (var records = open(file,"marker")) {
            var header = records.getHeaderNames();
            if (header.size()<2 || !header.get(0).equals("marker"))
                throw new IOException("Start with marker followed by cell columns");
            manifest.put("columns",header.size()-1);
            Groups g = images==null ? null : grouping(images,header,dir);
            int n = g==null ? 0 : g.header.length;
            manifest.put("images",Math.max(n-1,0));
            try (var result = output(dir,"transformed.tsv",header.toArray(String[]::new));
                 var means = g==null ? null : output(dir,"image-means.tsv",g.header);
                 var aggregated = g==null ? null : output(dir,"image-transformed.tsv",g.header)) {
                for (var row : records) {
                    String id = field(row,"marker");
                    if (!ids.add(id)) throw new IOException("Duplicate marker " + id);
                    Object[] line = new Object[header.size()];
                    line[0] = id;
                    double[] sums = new double[n];
                    boolean[] missing = new boolean[n];
                    for (int j=1; j<header.size(); j++) {
                        String key = header.get(j), s = field(row,key);
                        double value = parse(s,key), y = apply(op,value,lambda);
                        if (!Double.isFinite(value)) inputFlags++;
                        if (!Double.isFinite(y)) outputFlags++;
                        line[j] = format(y,s.equals("NA") && !(lambda==0 && op.equals("derivative")));
                        if (g!=null) {
                            int i = g.group[j];
                            missing[i] |= s.equals("NA");
                            sums[i] += value / g.counts[i];
                        }
                    }
                    result.printRecord(line);
                    if (g!=null) {
                        Object[] raw = new Object[n], scaled = new Object[n];
                        raw[0] = scaled[0] = id;
                        for (int i=1; i<n; i++) {
                            raw[i] = format(sums[i],missing[i]);
                            double y = apply(op,sums[i],lambda);
                            scaled[i] = format(y,missing[i]);
                            if (!Double.isFinite(y)) imageFlags++;
                        }
                        means.printRecord(raw);
                        aggregated.printRecord(scaled);
                    }
                }
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply at least one marker");
        manifest.put("markers",ids.size());
        manifest.put("nonfinite_input",inputFlags);
        manifest.put("nonfinite_result",outputFlags);
        manifest.put("nonfinite_image_result",imageFlags);
        if (inputFlags+outputFlags+imageFlags>0)
            warnings.add("Review nonfinite values and possible overflow before using results. Input " + inputFlags
                    + ", transformed " + outputFlags + ", transformed images " + imageFlags + ". No cells were omitted.");
    }
}
