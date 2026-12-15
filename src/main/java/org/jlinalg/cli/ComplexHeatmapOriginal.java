/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.InputStream;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;

final class ComplexHeatmapOriginal {
    private ComplexHeatmapOriginal() {}

    static final String HELP = """
            complexheatmap render-original --matrix TABLE.tsv[.gz] --out NEW
              [--row-annotations FILE --column-annotations FILE --annotation-colors FILE]
              [--row-split FILE --column-split FILE --row-order FILE --column-order FILE]
              [--row-categorical F1,F2 --column-categorical F1,F2]
              [--row-bars F1,F2 --column-bars F1,F2 --row-stack NAME=F1,F2 --column-stack NAME=F1,F2]
              [--cluster-rows true|false --cluster-columns true|false --scale none|row|column]
              [--show-row-names true|false --show-column-names true|false --colors FILE]
              [--name LEGEND --title TEXT --column-title TEXT --width INCHES --height INCHES --seed N]
              [--expected-version 2.2.0|2.6.2|2.18.0 --r-library DIR --rscript PATH --timeout SEC]
            Calls the selected original R release (default 2.6.2). Matrix rows and columns need unique IDs.
            Split tables: id/group; body colors: value/color; annotation colors: annotation/value/color.
            Plain explicit-order files contain one ID per line. Explicit order disables clustering on that axis.
            """;
    static final Set<String> OPTIONS = Set.of("matrix","out","row-annotations","column-annotations","annotation-colors",
            "row-split","column-split","row-order","column-order","row-categorical","column-categorical",
            "row-bars","column-bars","row-stack","column-stack","cluster-rows","cluster-columns","scale","colors",
            "show-row-names","show-column-names","name","title","column-title","width","height","seed",
            "expected-version","r-library","rscript","timeout");
    private static final List<String> INPUTS = List.of("matrix","row-annotations","column-annotations",
            "annotation-colors","row-split","column-split","row-order","column-order","colors");

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var request=new LinkedHashMap<String,Object>();
        var pins=new LinkedHashMap<String,Impute5Original.Pin>();
        for (String key : INPUTS) {
            if (!key.equals("matrix") && !opts.containsKey(key)) continue;
            Path input=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
            pins.put(key,Impute5Original.Pin.read(input));
            request.put(key,input.toString());
        }
        for (String key : List.of("row-categorical","column-categorical","row-bars","column-bars","row-stack","column-stack","title","column-title")) {
            if(opts.containsKey(key)) request.put(key,opts.get(key));
        }
        if(opts.containsKey("title") && opts.containsKey("column-title")) throw new IOException("Select one of --title and --column-title.");
        request.put("name",opts.getOrDefault("name","value"));
        request.put("scale", opts.getOrDefault("scale","none"));
        if(!Set.of("none","row","column").contains(request.get("scale")))throw new IOException("--scale accepts none, row or column.");
        String version=opts.getOrDefault("expected-version","2.6.2");
        if(!Set.of("2.2.0","2.6.2","2.18.0").contains(version))throw new IOException("--expected-version accepts 2.2.0, 2.6.2 or 2.18.0.");
        request.put("expected-version",version);
        request.put("seed",FollowupSupport.integer(opts,"seed",1,0,Integer.MAX_VALUE));
        for(String axis:List.of("row","column")){
            String key="cluster-"+axis+"s";
            boolean explicit=opts.containsKey(axis+"-order");
            boolean cluster=FollowupSupport.bool(opts,key,!explicit);
            if(explicit && cluster)throw new IOException("Select --"+axis+"-order or --"+key+" true.");
            request.put(key,cluster);
            request.put("show-"+axis+"-names",FollowupSupport.bool(opts,"show-"+axis+"-names",true));
        }
        for(String size:List.of("width","height")){
            double v=FollowupSupport.number(opts,size,7);
            if(!(v>0 && v<=200)) throw new IOException("PDF dimensions must be positive and at most 200 inches.");
            request.put(size,v);
        }
        String library="";
        if(opts.containsKey("r-library")){
            Path lib=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if(!Files.isDirectory(lib))throw new VariantScoreAnalysis.Unavailable("Restore --r-library containing ComplexHeatmap "+version+" and its dependencies.");
            library=lib.toString();
        }
        String runner=FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
        int timeout=FollowupSupport.integer(opts,"timeout",1800,1,604800);
        Path work=Files.createTempDirectory(out,"original-work-");
        try{
            Path script=work.resolve("render.R");
            try(InputStream resource=ComplexHeatmapOriginal.class.getResourceAsStream("/org/jlinalg/complexheatmap/render.R")){
                if(resource==null)throw new IOException("Bundled ComplexHeatmap render.R is unavailable; restore the complete project package.");
                Files.copy(resource,script);
            }
            Path req=Files.writeString(work.resolve("request.json"),new Gson().toJson(request));
            Path log=out.resolve("original.log");
            int code=Impute5Original.process(List.of(runner,"--vanilla",script.toAbsolutePath().toString(),req.toAbsolutePath().toString(),
                    out.toAbsolutePath().toString(),library),log,work,timeout);
            if(code==3)throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if(code!=0)throw new IOException("ComplexHeatmap failed. Check the matrix, axis identifiers, annotations and palette. "+Impute5Original.diagnostic(log));
            var runtime=new LinkedHashMap<String,String>();
            for(String line:Files.readAllLines(out.resolve("runtime.tsv"))){
                String[] fields=line.split("\t",-1);
                if(fields.length!=2||runtime.put(fields[0],fields[1])!=null)throw new IOException("Malformed ComplexHeatmap runtime metadata.");
            }
            if(!version.equals(runtime.get("ComplexHeatmap")))throw new IOException("Returned ComplexHeatmap version differs from requested release.");
            int nr=Integer.parseInt(runtime.get("rows")),nc=Integer.parseInt(runtime.get("columns"));
            validateOutputs(out,nr,nc);
            if(Files.exists(out.resolve("original-warnings.txt")))warnings.addAll(Files.readAllLines(out.resolve("original-warnings.txt")));
            manifest.put("upstream_runtime",runtime);
            for(var entry:pins.entrySet()){
                entry.getValue().check();
                manifest.put(entry.getKey()+"_sha256",entry.getValue().sha256());
            }
        }finally{FollowupSupport.removeTree(work);}
    }
    private static List<String> order(Path p,int expected) throws IOException {
        var ids=new java.util.ArrayList<String>();var seen=new HashSet<String>();
        try(var r=Files.newBufferedReader(p);var csv=CSVFormat.TDF.parse(r)){
            var it=csv.iterator();
            if(!it.hasNext()||!it.next().toList().equals(List.of("position","id","group")))throw new IOException("Unexpected order table header.");
            while(it.hasNext()){
                var row=it.next();
                if(row.size()!=3||!(Integer.toString(ids.size()+1)).equals(row.get(0))||row.get(1).isBlank()||!seen.add(row.get(1)))
                    throw new IOException("Invalid returned axis order or duplicate identifier.");
                ids.add(row.get(1));
            }
        }
        if(expected<=0||ids.size()!=expected)throw new IOException("Returned order has an inconsistent axis length.");
        return ids;
    }
    static void validateOutputs(Path dir,int nr,int nc) throws IOException {
        var rows=order(dir.resolve("row-order.tsv"),nr);var cols=order(dir.resolve("column-order.tsv"),nc);
        try(var r=Files.newBufferedReader(dir.resolve("matrix.tsv"));var csv=CSVFormat.TDF.parse(r)){
            var it=csv.iterator();
            if(!it.hasNext())throw new IOException("Empty ordered matrix.");
            var head=it.next().toList();
            if(head.size()!=nc+1||!head.subList(1,head.size()).equals(cols))throw new IOException("Ordered matrix columns differ from the drawing order.");
            int n=0;
            while(it.hasNext()){
                var row=it.next();
                if(row.size()!=nc+1||n>=nr||!row.get(0).equals(rows.get(n++)))throw new IOException("Ordered matrix rows differ from the drawing order.");
                for(int j=1;j<=nc;j++){
                    if(!row.get(j).equals("NA")&&!Double.isFinite(Double.parseDouble(row.get(j))))throw new IOException("Invalid ordered matrix value.");
                }
            }
            if(n!=nr)throw new IOException("Truncated ordered matrix.");
        }
        try(var pdf=new RandomAccessFile(dir.resolve("heatmap.pdf").toFile(),"r")){
            long len=pdf.length();
            if(len<40||!pdf.readLine().startsWith("%PDF-"))throw new IOException("Missing original PDF header.");
            int tail=(int)Math.min(128,len);
            byte[] last=new byte[tail];pdf.seek(len-tail);pdf.readFully(last);
            if(!new String(last,StandardCharsets.US_ASCII).stripTrailing().endsWith("%%EOF"))throw new IOException("Incomplete original PDF.");
        }
    }
}
