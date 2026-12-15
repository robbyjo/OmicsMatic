/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class ComplexHeatmapNative {
    static final String HELP="""
            complexheatmap draw --matrix MATRIX.tsv[.gz] --out NEW [--title TEXT]
              --cluster-rows true|false --cluster-columns true|false (default true)
              --row-order FILE --column-order FILE (one exact ID per line, disables clustering)
              --row-split FILE --column-split FILE (id, group; keep slice order)
              --colors FILE (value, color; sorted numeric knots and opaque #RRGGBB)
              --row-annotations FILE --column-annotations FILE (ID then named annotation columns)
              --row-categorical a,b --column-categorical a,b --annotation-colors FILE (annotation, value, color)
              All tables are tab-separated. Numeric matrix has a row-ID column and named columns.
              Emits heatmap.svg, matrix.tsv, colors.tsv, row-order.tsv, column-order.tsv and annotations.tsv.
            """;
    private static final Set<String> OPTIONS=Set.of("matrix","out","title","cluster-rows","cluster-columns",
        "row-order","column-order","row-split","column-split","colors","row-annotations","column-annotations",
        "row-categorical","column-categorical","annotation-colors");
    record Frame(String corner,List<String> names,List<String> ids,List<String[]> rows) {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ComplexHeatmap","draw",opts,out,err,
                    (work,manifest,warnings)->draw(opts,work,manifest));
        } catch(Exception e){err.println("FAIL2. "+e.getMessage()+". See complexheatmap --help.");return 2;}
    }
    static Frame frame(Path path) throws IOException {
        try(var in=FollowupSupport.textReader(path)) {
            String header=in.readLine();
            if(header==null) throw new IOException("Missing matrix header in "+path.getFileName());
            String[] h=header.split("\t",-1);
            if(h.length<2) throw new IOException("Supply a row ID column and named data columns");
            List<String> names=List.of(Arrays.copyOfRange(h,1,h.length));
            if(names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size()!=names.size())
                throw new IOException("Column names must be unique and nonblank");
            List<String> ids=new ArrayList<>();
            Set<String> seen=new HashSet<>();
            List<String[]> rows=new ArrayList<>();
            for(String line;(line=in.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                if(fields.length!=h.length || fields[0].isBlank() || !seen.add(fields[0]))
                    throw new IOException("Check field count and unique nonblank ID at line "+(ids.size()+2));
                rows.add(fields); ids.add(fields[0]);
            }
            if(rows.isEmpty()) throw new IOException("Supply at least one data row");
            return new Frame(h[0],names,ids,rows);
        }
    }
    static boolean flag(Map<String,String> options,String name,boolean fallback) throws IOException {
        return switch(options.getOrDefault(name,Boolean.toString(fallback))) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("--"+name+" must be true or false");
        };
    }
    static ComplexHeatmapPalette scale(SortedMap<Double,String> stops) throws IOException {
        return new ComplexHeatmapPalette(stops.keySet().stream().mapToDouble(v->v).toArray(),stops.values().toArray(String[]::new));
    }
    private static ComplexHeatmapPalette bodyPalette(Map<String,String> opts) throws IOException {
        if(!opts.containsKey("colors")) return new ComplexHeatmapPalette(new double[]{-3,0,3},new String[]{"#005F73","#FFFFFF","#AE2012"});
        try(var in=FollowupSupport.textReader(Path.of(opts.get("colors")))) {
            if(!"value\tcolor".equals(in.readLine())) throw new IOException("Color header must be value and color");
            List<Double> breaks=new ArrayList<>(); List<String> colors=new ArrayList<>();
            for(String line;(line=in.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                if(fields.length!=2) throw new IOException("Color rows require a numeric value and a #RRGGBB color");
                breaks.add(Double.parseDouble(fields[0])); colors.add(fields[1]);
            }
            return new ComplexHeatmapPalette(breaks.stream().mapToDouble(v->v).toArray(),colors.toArray(String[]::new));
        }
    }
    private static void draw(Map<String,String> opts,Path work,Map<String,Object> manifest) throws Exception {
        Path source=Path.of(FollowupSupport.required(opts,"matrix"));
        Frame matrix=frame(source);
        double[][] x=new double[matrix.ids.size()][matrix.names.size()];
        double[][] transposed=new double[matrix.names.size()][matrix.ids.size()];
        int missing=0;
        for(int i=0;i<x.length;i++) for(int j=0;j<transposed.length;j++) {
            String raw=matrix.rows.get(i)[j+1];
            double v=ComplexHeatmapAnnotations.missing(raw)?Double.NaN:Double.parseDouble(raw);
            if(Double.isInfinite(v)) throw new IOException("Nonfinite value at "+matrix.ids.get(i)+", "+matrix.names.get(j));
            if(Double.isNaN(v)) missing++;
            x[i][j]=v; transposed[j][i]=v;
        }
        var rows=ComplexHeatmapOrder.axis(matrix.ids,x,opts,"row");
        var columns=ComplexHeatmapOrder.axis(matrix.names,transposed,opts,"column");
        var palette=bodyPalette(opts);
        var annotationColors=ComplexHeatmapAnnotations.palette(opts);
        var ra=ComplexHeatmapAnnotations.read("row",matrix.ids,opts,annotationColors);
        var ca=ComplexHeatmapAnnotations.read("column",matrix.names,opts,annotationColors);
        var used=new HashSet<String>();
        ra.forEach(t->used.add(t.name())); ca.forEach(t->used.add(t.name()));
        if(!used.containsAll(annotationColors.keySet())) throw new IOException("Annotation color table contains fields missing from both axes");
        try(var a=Files.newBufferedWriter(work.resolve("annotations.tsv"))) {
            a.write("axis\tid\tannotation\tvalue\tcolor\n");
            exportAxis(work,"row",matrix.ids,rows,ra,a); exportAxis(work,"column",matrix.names,columns,ca,a);
        }
        String[] h=new String[columns.order().size()+1]; h[0]=matrix.corner;
        for(int j=1;j<h.length;j++) h[j]=matrix.names.get(columns.order().get(j-1));
        try(var m=Files.newBufferedWriter(work.resolve("matrix.tsv")); var c=Files.newBufferedWriter(work.resolve("colors.tsv"))) {
            String header=String.join("\t",h)+"\n"; m.write(header); c.write(header);
            for(int i:rows.order()) {
                m.write(matrix.ids.get(i)); c.write(matrix.ids.get(i));
                for(int j:columns.order()) {
                    m.write("\t"+(Double.isNaN(x[i][j])?"NA":matrix.rows.get(i)[j+1]));
                    c.write("\t"+palette.color(x[i][j]));
                }
                m.write('\n'); c.write('\n');
            }
        }
        ComplexHeatmapSvg.write(work.resolve("heatmap.svg"),opts.getOrDefault("title",""),matrix,x,rows,columns,palette,ra,ca);
        manifest.put("rows",x.length); manifest.put("columns",transposed.length);
        manifest.put("missing_cells",missing); manifest.put("matrix_sha256",FollowupSupport.hash(source));
        manifest.put("color_breaks",palette.breaks); manifest.put("palette",palette.colors);
        manifest.put("split_order","first encountered in requested axis order");
    }
    private static void exportAxis(Path path,String axis,List<String> ids,ComplexHeatmapOrder.Axis order,
            List<ComplexHeatmapAnnotations.Strip> strips,java.io.BufferedWriter annotations) throws IOException {
        try(var out=Files.newBufferedWriter(path.resolve(axis+"-order.tsv"))) {
            out.write("position\tid\tgroup\n");
            int n=0;
            for(var slice:order.slices()) for(int idx:slice.indices()) {
                out.write(++n+"\t"+ids.get(idx)+"\t"+slice.group()+"\n");
                for(var strip:strips) annotations.write(String.join("\t",axis,ids.get(idx),strip.name(),strip.values()[idx],strip.fills()[idx])+"\n");
            }
        }
    }
    private ComplexHeatmapNative() {}
}
