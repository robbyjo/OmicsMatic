/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cytometry.CytometryIntensitySummary;

/** Quantile factors and assay scaling for a complete GeoMx feature-by-segment matrix. */
final class GeomxQ3 {
    private GeomxQ3() {}
    static final String HELP = """
            geomxtools q3 --counts FILE[.gz] --out NEW [--quantile P] [--assay FILE[.gz]]
            Counts are the exprs matrix, with feature IDs in column one and exact segment IDs across the header.
            Every supplied feature contributes to its segment's type-7 quantile (default 0.75).
            --assay supplies an alternative fromElt with the identical ordered features and segments.
            Writes normalized.tsv and factors.tsv. Zero normalization factors can give NaN or Inf.
            NA/NaN in the raw counts prevents a quantile calculation. See docs/literature/geomxtools/NATIVE.md.
            """;
    private record Matrix(String key, List<String> segments, List<String> features, List<double[]> rows) {}
    // An R NA and an arithmetically undefined NaN are distinguishable in an exported assay.
    private static final double NA = Double.longBitsToDouble(0x7ff00000000007a2L);
    private static boolean missing(double x) {
        return Double.doubleToRawLongBits(x)==Double.doubleToRawLongBits(NA);
    }
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return 0;
        }
        try {
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("counts","assay","quantile","out"));
            return VariantScoreAnalysis.execute("GeomxTools","q3",opt,out,err,(work,manifest,warnings)->normalize(opt,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See geomxtools q3 --help."); return 2;
        }
    }
    private static double numeric(String x, boolean raw, String location) throws IOException {
        double value;
        try {
            value=switch(x.trim()) {
                case "", "NA" -> NA;
                case "Inf","+Inf" -> Double.POSITIVE_INFINITY;
                case "-Inf" -> Double.NEGATIVE_INFINITY;
                default -> Double.parseDouble(x.trim());
            };
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid numeric value in " + location + ": " + x, ex);
        }
        if (raw && Double.isNaN(value)) throw new IOException("Missing raw exprs value in "+location+"; stats::quantile requires a complete segment");
        return value;
    }
    private static Matrix read(Path file, boolean raw) throws IOException {
        try (var in=FollowupSupport.textReader(file)) {
            String line=in.readLine();
            if (line==null) throw new IOException("Empty matrix "+file);
            String[] h=line.split("\\t",-1);
            List<String> segments=List.copyOf(Arrays.asList(h).subList(1,h.length));
            if (segments.isEmpty() || segments.stream().anyMatch(String::isBlank) || new HashSet<>(segments).size()!=segments.size()) {
                throw new IOException("Supply distinct nonblank segment IDs across the matrix header");
            }
            var features=new LinkedHashSet<String>();
            var rows=new ArrayList<double[]>();
            while ((line=in.readLine())!=null) {
                String[] row=line.split("\\t",-1);
                if (row.length!=h.length || row[0].isBlank() || !features.add(row[0])) throw new IOException("Invalid width, blank or duplicate feature at row "+(rows.size()+2)+" of "+file);
                double[] counts=new double[segments.size()];
                for (int j=0;j<counts.length;j++) counts[j]=numeric(row[j+1],raw,row[0]+"/"+segments.get(j));
                rows.add(counts);
            }
            if (rows.isEmpty()) throw new IOException("No feature rows in "+file);
            return new Matrix(h[0],segments,List.copyOf(features),rows);
        }
    }
    private static double quantile(double[] column,double p) {
        if (Arrays.stream(column).allMatch(Double::isFinite)) return CytometryIntensitySummary.quantileType7(column,p);
        // R quantile accepts infinities. At exact ranks or equal ends it returns that order statistic.
        Arrays.sort(column);
        double index=1+(column.length-1)*p;
        int low=(int)Math.floor(index)-1, high=(int)Math.ceil(index)-1;
        if (low==high || column[low]==column[high]) return column[low];
        double share=index-Math.floor(index);
        return (1-share)*column[low]+share*column[high];
    }
    private static String rNumber(double value) {
        if (missing(value)) return "NA";
        if (value==Double.POSITIVE_INFINITY) return "Inf";
        if (value==Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(value);
    }
    private static void normalize(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        double p=FollowupSupport.number(opt,"quantile",.75);
        if (p<0 || p>1) throw new IOException("--quantile must be between zero and one");
        Path input=Path.of(FollowupSupport.required(opt,"counts"));
        Matrix raw=read(input,true);
        Matrix assay=opt.containsKey("assay") ? read(Path.of(opt.get("assay")),false) : raw;
        if (!raw.features.equals(assay.features) || !raw.segments.equals(assay.segments)) {
            throw new IOException("The assay must have the identical features and segments in the same order as --counts");
        }
        int n=raw.segments.size();double[] qs=new double[n];double[] column=new double[raw.rows.size()];
        for (int j=0;j<n;j++) {
            for (int i=0;i<column.length;i++) column[i]=raw.rows.get(i)[j];
            qs[j]=quantile(column,p);
        }
        boolean shift=Arrays.stream(qs).anyMatch(q->q<.5);
        double[] means=Arrays.stream(qs).filter(q->!Double.isNaN(q)).map(q->q+(shift?.5:0)).toArray();
        double reference=Arrays.stream(means).anyMatch(q->q<=0) ? NA :
                Math.exp(Arrays.stream(means).map(Math::log).average().orElse(Double.NaN));
        double[] factors=new double[n];int affected=0;
        try (var output=VariantScoreAnalysis.output(work,"factors.tsv","segment","quantile","reference_geomean","norm_factor")) {
            for (int j=0;j<n;j++) {
                factors[j]=missing(reference)?NA:qs[j]/reference;
                if (factors[j]==0 || !Double.isFinite(factors[j])) affected++;
                output.printRecord(raw.segments.get(j),rNumber(qs[j]),rNumber(reference),rNumber(factors[j]));
            }
        }
        String[] header=new String[n+1];header[0]=assay.key.isEmpty()?"feature":assay.key;
        for (int j=0;j<n;j++) header[j+1]=assay.segments.get(j);
        long nonfinite=0;
        try (var output=VariantScoreAnalysis.output(work,"normalized.tsv",header)) {
            for (int i=0;i<assay.rows.size();i++) {
                var line=new ArrayList<String>(n+1);line.add(assay.features.get(i));
                for (int j=0;j<n;j++) {
                    double v=assay.rows.get(i)[j];
                    double norm=missing(v)||missing(factors[j])?NA:v/factors[j];
                    if (!Double.isFinite(norm)) nonfinite++;
                    line.add(rNumber(norm));
                }
                output.printRecord(line.toArray());
            }
        }
        if (shift) warnings.add("The minimum segment quantile was below 0.5. GeomxTools adds 0.5 to every quantile for the reference geometric mean.");
        if (affected>0 || nonfinite>0) warnings.add(affected+" zero or nonfinite segment factors; normalized.tsv preserves "+nonfinite+" nonfinite values. Inspect factors.tsv before downstream analysis.");
        manifest.put("quantile",p);manifest.put("features",raw.features.size());manifest.put("segments",n);
        manifest.put("raw_q_reference_shift",shift);manifest.put("source_method","GeomxTools 3.10.0 quantileNorm");
        manifest.put("reference_geomean",rNumber(reference));manifest.put("nonfinite_normalized_values",nonfinite);
    }
}
