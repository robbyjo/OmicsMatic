/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Validates Matplotlib's named-column options and reads the artist geometry back against the input. */
final class MatplotlibArtistTable {
    private MatplotlibArtistTable() {}
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
            .setIgnoreEmptyLines(false).setHeader().setSkipHeaderRecord(true).get();
    private static final Set<String> HEAT = Set.of("value","cmap","vmin","vmax","square","colorbar");
    private static final Set<String> LABEL = Set.of("label","label-x","label-y");

    static void settings(String kind, Map<String,String> opts, Map<String,Object> req) throws IOException {
        if (kind.equals("heatmap")) {
            if (opts.containsKey("series") || opts.containsKey("colors") || FollowupSupport.bool(opts,"legend",false))
                throw new IOException("Heatmap colors encode --value. Use --cmap and --colorbar.");
            req.put("value",FollowupSupport.required(opts,"value"));
            req.put("cmap",opts.containsKey("cmap") ? FollowupSupport.required(opts,"cmap") : "viridis");
            req.put("square",FollowupSupport.bool(opts,"square",false));
            req.put("colorbar",FollowupSupport.bool(opts,"colorbar",true));
            for (String key : List.of("vmin","vmax"))
                if (opts.containsKey(key)) req.put(key,AnalysisFileSupport.number(opts.get(key),"--"+key));
            if (req.containsKey("vmin") && req.containsKey("vmax") && (double)req.get("vmin") > (double)req.get("vmax"))
                throw new IOException("--vmin must be less than or equal to --vmax");
        } else if (!java.util.Collections.disjoint(HEAT,opts.keySet())) {
            throw new IOException("Use --value, --cmap, --vmin, --vmax, --square and --colorbar with a heatmap");
        }
        if (!java.util.Collections.disjoint(LABEL,opts.keySet())) {
            if (!kind.equals("scatter")) throw new IOException("Use annotation columns with --kind scatter");
            req.put("label",FollowupSupport.required(opts,"label"));
            if (opts.containsKey("label-x") != opts.containsKey("label-y"))
                throw new IOException("Supply both --label-x and --label-y for explicit annotation coordinates");
            if (opts.containsKey("label-x")) {
                req.put("label-x",FollowupSupport.required(opts,"label-x"));
                req.put("label-y",FollowupSupport.required(opts,"label-y"));
            }
        }
        for (String axis : List.of("x","y")) {
            String lower=axis+"min", upper=axis+"max";
            if (!opts.containsKey(lower) && !opts.containsKey(upper)) continue;
            if (!"numeric".equals(req.get(axis+"-type")) || !opts.containsKey(lower) || !opts.containsKey(upper))
                throw new IOException("Supply both --"+lower+" and --"+upper+" on a numeric "+axis+" axis");
            double lo=AnalysisFileSupport.number(opts.get(lower),"--"+lower), hi=AnalysisFileSupport.number(opts.get(upper),"--"+upper);
            if (!(lo<hi)) throw new IOException("--"+lower+" must be smaller than --"+upper);
            req.put(lower,lo); req.put(upper,hi);
        }
    }

    static void check(Path out, Map<String,Object> req, JsonObject metadata, List<String> base, int count) throws IOException {
        Path artists=out.resolve("artists.tsv");
        if (!FollowupSupport.hash(artists).equals(metadata.get("artists_sha256").getAsString()))
            throw new IOException("Original artist table failed its SHA-256 readback");
        boolean heat=req.get("kind").equals("heatmap"), annotated=req.containsKey("label");
        var header=new ArrayList<>(base);
        if (heat) header.add("value");
        if (annotated) header.addAll(List.of("label","label_x","label_y"));
        checkLimits(req,metadata);
        var x=indices(metadata,"x");
        var y=indices(metadata,"y");
        if (heat) {
            if ((long)x.size()*y.size()!=count) throw new IOException("Expected a complete x-by-y heatmap");
            var style=metadata.getAsJsonObject("heatmap");
            if (!style.get("cmap").getAsString().equals(req.get("cmap"))
                    || style.get("square").getAsBoolean()!=(boolean)req.get("square")
                    || style.get("colorbar").getAsBoolean()!=(boolean)req.get("colorbar"))
                throw new IOException("Returned heatmap style differs from the request");
            double low=style.get("vmin").getAsDouble(), high=style.get("vmax").getAsDouble();
            if (!Double.isFinite(low) || !Double.isFinite(high) || low>high) throw new IOException("Invalid heatmap color limits");
        }
        try (var table=TSV.parse(Files.newBufferedReader(artists));
             var source=heat || annotated ? input(Path.of((String)req.get("input"))) : null) {
            if (!table.getHeaderNames().equals(header)) throw new IOException("Invalid original artist table header");
            var rows=table.iterator(); var originals=source==null ? null : source.iterator();
            var occupied=new BitSet();
            for (int i=1;i<=count;i++) {
                if (!rows.hasNext() || originals!=null && !originals.hasNext())
                    throw new IOException("Missing input or original artist coordinates at row "+i);
                var row=rows.next();
                if (!row.isConsistent() || !row.get("row").equals(Integer.toString(i)))
                    throw new IOException("Misaligned original artist coordinates at row "+i);
                double px=number(row,"x"), py=number(row,"y");
                if (originals==null) continue;
                var orig=originals.next();
                if (!orig.isConsistent()) throw new IOException("Inconsistent input record "+i);
                if (heat) {
                    String xl=orig.get((String)req.get("x")), yl=orig.get((String)req.get("y"));
                    Integer xi=x.get(xl), yi=y.get(yl);
                    if (xi==null || yi==null || !row.get("x_label").equals(xl) || !row.get("y_label").equals(yl)
                            || !row.get("artist").equals("QuadMesh") || !row.get("color").matches("#[0-9a-fA-F]{8}")
                            || px!=xi+0.5 || py!=yi+0.5 || number(row,"value")!=number(orig,(String)req.get("value")))
                        throw new IOException("Original mesh label, center, color or value differs at row "+i);
                    int cell=yi*x.size()+xi;
                    if (occupied.get(cell)) throw new IOException("Duplicate original heatmap coordinate at row "+i);
                    occupied.set(cell);
                } else {
                    checkAnnotation(req,orig,row,px,py,x,y);
                }
            }
            if (rows.hasNext() || originals!=null && originals.hasNext())
                throw new IOException("Unexpected extra input or original artist rows");
        }
    }
    private static void checkAnnotation(Map<String,Object> req, CSVRecord orig, CSVRecord row,
                                        double px, double py, Map<String,Integer> x, Map<String,Integer> y) throws IOException {
        if (px!=coordinate(req,orig,"x",x) || py!=coordinate(req,orig,"y",y))
            throw new IOException("Scatter coordinates disagree with the input at row "+row.getRecordNumber());
        String label=orig.get((String)req.get("label"));
        if (label.isBlank()) label="";
        if (!row.get("label").equals(label)) throw new IOException("Scatter label differs at row "+row.getRecordNumber());
        if (label.isEmpty()) {
            if (!row.get("label_x").isEmpty() || !row.get("label_y").isEmpty())
                throw new IOException("Unexpected coordinates for an empty label");
            return;
        }
        double lx=req.containsKey("label-x") ? number(orig,(String)req.get("label-x")) : px;
        double ly=req.containsKey("label-y") ? number(orig,(String)req.get("label-y")) : py;
        if (lx!=number(row,"label_x") || ly!=number(row,"label_y"))
            throw new IOException("Scatter annotation coordinates differ at row "+row.getRecordNumber());
    }

    private static double coordinate(Map<String,Object> req, CSVRecord row, String axis,
                                     Map<String,Integer> indices) throws IOException {
        String column=(String)req.get(axis);
        if (req.get(axis+"-type").equals("numeric")) return number(row,column);
        Integer index=indices.get(row.get(column));
        if (index==null) throw new IOException("Missing category in original "+axis+" axis");
        return index;
    }

    private static void checkLimits(Map<String,Object> req,JsonObject meta) throws IOException {
        for (String axis:List.of("x","y")) {
            var lim=meta.getAsJsonArray(axis+"lim");
            if (lim.size()!=2 || !Double.isFinite(lim.get(0).getAsDouble()) || !Double.isFinite(lim.get(1).getAsDouble()))
                throw new IOException("Invalid original "+axis+" axis limits");
            if (req.containsKey(axis+"min")) {
                boolean inverted=(boolean)req.get("invert-"+axis);
                if (lim.get(inverted ? 1 : 0).getAsDouble()!=(double)req.get(axis+"min")
                        || lim.get(inverted ? 0 : 1).getAsDouble()!=(double)req.get(axis+"max"))
                    throw new IOException("Original "+axis+" axis limits differ from requested bounds");
            }
        }
    }

    private static Map<String,Integer> indices(JsonObject metadata,String axis) throws IOException {
        var result=new LinkedHashMap<String,Integer>();
        for (var value:metadata.getAsJsonObject("categories").getAsJsonArray(axis)) {
            if (result.put(value.getAsString(),result.size())!=null) throw new IOException("Duplicate "+axis+" category");
        }
        return result;
    }

    private static double number(CSVRecord row,String column) throws IOException {
        return AnalysisFileSupport.number(row.get(column),column+" at row "+row.getRecordNumber());
    }

    private static CSVParser input(Path file) throws IOException {
        var raw=Files.newInputStream(file);
        try {
            var stream=file.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".gz") ? new GZIPInputStream(raw) : raw;
            var reader=new BufferedReader(new InputStreamReader(stream,StandardCharsets.UTF_8));
            reader.mark(1);
            if (reader.read()!='\uFEFF') reader.reset();
            return TSV.parse(reader);
        } catch (IOException | RuntimeException ex) { raw.close(); throw ex; }
    }
}
