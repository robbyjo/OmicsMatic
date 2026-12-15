/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;

final class PheatmapOriginal {
    private PheatmapOriginal() {}

    static final Set<String> OPTIONS = Set.of("matrix","out","scale","cluster-rows","cluster-columns","row-distance",
            "column-distance","clustering-method","colors","breaks","palette","na-color","title","width","height",
            "show-rownames","show-colnames","display-numbers","row-annotations","column-annotations","row-numeric",
            "column-numeric","annotation-colors","angle-col","expected-version","rscript","timeout");
    static final String HELP = """
            pheatmap render-original --matrix MATRIX.tsv[.gz] --out NEW [--scale none|row|column]
              [--cluster-rows true|false --cluster-columns true|false --row-distance euclidean|correlation|...
               --column-distance euclidean|correlation|... --clustering-method complete|average|single|...]
              [--palette default|p040 | --colors FILE] [--breaks FILE --na-color COLOR]
              [--row-annotations FILE --column-annotations FILE --row-numeric F1,F2 --column-numeric F1,F2]
              [--annotation-colors FILE --show-rownames true|false --show-colnames true|false --display-numbers true|false]
              [--angle-col 270|0|45|90|315 --title TEXT --width INCHES --height INCHES --rscript PATH --expected-version 1.0.12 --timeout SECONDS]
              Palette and break files have one value per line. Annotation colors use annotation,value,color.
              Returns heatmap.pdf, matrix.tsv, colors.tsv and both display orders.
            """;
    private static final List<String> INPUTS = List.of("matrix","colors","breaks","row-annotations","column-annotations","annotation-colors");
    private static final List<String> DISTANCES = List.of("euclidean","correlation","maximum","manhattan","canberra","binary","minkowski");
    private static final Pattern COLOR = Pattern.compile("#[0-9A-F]{6}([0-9A-F]{2})?");

    private static String choice(Map<String,String> opts,String key,List<String> values) throws IOException {
        String v=opts.getOrDefault(key,values.get(0));
        if (!values.contains(v)) throw new IOException("Choose --" + key + " " + String.join("|",values));
        return v;
    }

    static Map<String,Object> settings(Map<String,String> opts) throws IOException {
        var request=new LinkedHashMap<String,Object>();
        if (opts.containsKey("palette") && opts.containsKey("colors")) throw new IOException("Choose --palette or --colors.");
        request.put("palette",choice(opts,"palette",List.of("default","p040")));
        request.put("scale",choice(opts,"scale",List.of("none","row","column")));
        request.put("angle-col",choice(opts,"angle-col",List.of("270","0","45","90","315")));
        request.put("clustering-method",choice(opts,"clustering-method",List.of("complete","single","average","mcquitty",
                "median","centroid","ward.D","ward.D2")));
        for (String axis:List.of("row","column")) {
            request.put("cluster-"+axis+"s",FollowupSupport.bool(opts,"cluster-"+axis+"s",true));
            request.put(axis+"-distance",choice(opts,axis+"-distance",DISTANCES));
            var numeric=RStatsOriginal.names(opts.getOrDefault(axis+"-numeric",""));
            if (!numeric.isEmpty() && !opts.containsKey(axis+"-annotations"))
                throw new IOException("Supply --"+axis+"-annotations for numeric annotation fields.");
            request.put(axis+"-numeric",numeric);
        }
        if (opts.containsKey("annotation-colors") && !opts.containsKey("row-annotations") && !opts.containsKey("column-annotations"))
            throw new IOException("Supply an annotation table with --annotation-colors.");
        for (String key:List.of("width","height")) if (opts.containsKey(key)) {
            double value=FollowupSupport.number(opts,key,7);
            if (!(value>0 && value<=200)) throw new IOException("PDF "+key+" must be positive and at most 200 inches.");
            request.put(key,value);
        }
        for (String key:List.of("title","expected-version","na-color"))
            if (opts.containsKey(key)) request.put(key,FollowupSupport.required(opts,key));
        for (String key:List.of("show-rownames","show-colnames","display-numbers"))
            request.put(key,FollowupSupport.bool(opts,key,!key.equals("display-numbers")));
        return request;
    }

    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var request=settings(opts);
        var pins=new LinkedHashMap<String,Impute5Original.Pin>();
        for (String key:INPUTS) if (key.equals("matrix") || opts.containsKey(key)) {
            Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
            pins.put(key,Impute5Original.Pin.read(path));
            request.put(key,path.toString());
        }
        Path work=Files.createTempDirectory(out,"original-work-"), log=out.resolve("original.log");
        try {
            Path script=work.resolve("render.R");
            try (var s=PheatmapOriginal.class.getResourceAsStream("/org/jlinalg/pheatmap/render.R")) {
                if (s==null) throw new IOException("Restore the project package containing the pheatmap worker.");
                Files.copy(s,script);
            }
            Path config=Files.writeString(work.resolve("request.json"),new Gson().toJson(request));
            int status=Impute5Original.process(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),
                    "--vanilla",script.toAbsolutePath().toString(),config.toAbsolutePath().toString(),out.toAbsolutePath().toString()),
                    log,work,FollowupSupport.integer(opts,"timeout",1800,1,604800));
            if (status==3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if (status!=0) throw new IOException("Original pheatmap failed. "+Impute5Original.diagnostic(log));
            try (var r=Files.newBufferedReader(out.resolve("runtime.json"))) {
                var info=JsonParser.parseReader(r).getAsJsonObject();
                String version=info.get("pheatmap_version").getAsString();
                if (opts.containsKey("expected-version") && !opts.get("expected-version").equals(version))
                    throw new IOException("Returned pheatmap version differs from requested release.");
                var rows=order(out.resolve("row-order.tsv"),info.get("rows").getAsInt());
                var cols=order(out.resolve("column-order.tsv"),info.get("columns").getAsInt());
                matrix(out.resolve("matrix.tsv"),rows,cols,false);
                matrix(out.resolve("colors.tsv"),rows,cols,true);
                try(var pdf=new RandomAccessFile(out.resolve("heatmap.pdf").toFile(),"r")) {
                    if (pdf.length()<100 || !pdf.readLine().startsWith("%PDF-")) throw new IOException("Missing original PDF header.");
                    var tail=new byte[64]; pdf.seek(pdf.length()-tail.length); pdf.readFully(tail);
                    if (!new String(tail,StandardCharsets.US_ASCII).stripTrailing().endsWith("%%EOF")) throw new IOException("Truncated original PDF.");
                }
                manifest.put("pheatmap_version",version);
                for (var w:info.getAsJsonArray("warnings")) warnings.add(w.getAsString());
            }
            for (var pin:pins.entrySet()) {
                pin.getValue().check(); manifest.put(pin.getKey()+"_sha256",pin.getValue().sha256());
            }
        } finally { FollowupSupport.removeTree(work); }
    }

    private static List<String> order(Path path,int expected) throws IOException {
        var ids=new ArrayList<String>();
        try (var r=Files.newBufferedReader(path); var csv=CSVFormat.TDF.parse(r)) {
            var it=csv.iterator();
            if (!it.hasNext() || !it.next().toList().equals(List.of("position","id"))) throw new IOException("Invalid pheatmap order header.");
            while (it.hasNext()) {
                var entry=it.next();
                if (entry.size()!=2 || !entry.get(0).equals(Integer.toString(ids.size()+1)) || entry.get(1).isBlank())
                    throw new IOException("Invalid returned axis position or label.");
                ids.add(entry.get(1));
            }
        }
        if (expected<1 || ids.size()!=expected || new HashSet<>(ids).size()!=expected) throw new IOException("Pheatmap axis has missing or duplicate IDs.");
        return ids;
    }

    private static void matrix(Path path,List<String> rows,List<String> columns,boolean colors) throws IOException {
        try (var r=Files.newBufferedReader(path); var csv=CSVFormat.TDF.parse(r)) {
            var it=csv.iterator();
            if (!it.hasNext()) throw new IOException("Empty pheatmap matrix.");
            var header=it.next().toList();
            if (header.size()!=columns.size()+1 || !header.get(0).equals("id") || !columns.equals(header.subList(1,header.size())))
                throw new IOException("Pheatmap column identities differ from the displayed order.");
            for (String row:rows) {
                if (!it.hasNext()) throw new IOException("Truncated returned matrix.");
                var line=it.next();
                if (line.size()!=header.size() || !line.get(0).equals(row)) throw new IOException("Pheatmap row identities differ from the displayed order.");
                for (int i=1;i<line.size();i++) {
                    String v=line.get(i);
                    if (colors && !COLOR.matcher(v).matches()) throw new IOException("Invalid PDF fill color.");
                    if (!colors && !v.equals("NA") && !Double.isFinite(Double.parseDouble(v))) throw new IOException("Invalid displayed matrix value.");
                }
            }
            if (it.hasNext()) throw new IOException("Unexpected additional pheatmap matrix row.");
        }
    }
}
