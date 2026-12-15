/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Typed transport to the original Matplotlib artist and file backends. */
final class MatplotlibOriginal {
    private MatplotlibOriginal() {}

    static final Set<String> OPTIONS = Set.of("input", "out", "kind", "x", "y", "series",
            "x-type", "y-type", "end", "lower", "upper", "error-axis", "orientation", "bar-mode",
            "format", "xlabel", "ylabel", "title", "width", "height", "dpi", "legend", "invert-x",
            "invert-y", "colors", "svg-fonttype", "python", "expected-version", "timeout",
            "value", "cmap", "vmin", "vmax", "square", "colorbar", "label", "label-x", "label-y",
            "xmin", "xmax", "ymin", "ymax");
    static final String HELP = """
            matplotlib render-original --input TABLE.tsv[.gz] --kind scatter|line|bar|interval|errorbar|heatmap
              --x COLUMN --y COLUMN --out NEW [--series COLUMN --x-type numeric|category
              --y-type numeric|category --format svg|png|pdf --title TEXT --xlabel TEXT --ylabel TEXT]
              [--end COLUMN (interval) | --lower COLUMN --upper COLUMN --error-axis x|y (errorbar)]
              [--orientation vertical|horizontal --bar-mode grouped|stacked (bar)]
              [--colors SERIES_COLOR.tsv --legend true|false --invert-x true|false --invert-y true|false
               --width INCHES --height INCHES --dpi INTEGER --svg-fonttype path|none]
              [--value COLUMN --cmap NAME --vmin NUMBER --vmax NUMBER --square true|false --colorbar true|false (heatmap)]
              [--label COLUMN --label-x COLUMN --label-y COLUMN (scatter)] [--xmin N --xmax N --ymin N --ymax N]
              [--python EXECUTABLE --expected-version RELEASE --timeout SECONDS]
              Error bounds are absolute. Categories and series retain first appearance; lines retain input order.
              Outputs plot.svg, plot.pdf or plot.png, artists.tsv and runtime.json.
            """;
    private static final List<String> COLUMNS = List.of("row", "series", "x_label", "y_label", "x", "y",
            "lower", "upper", "end", "base", "artist", "color");

    static Map<String,Object> settings(Map<String,String> opts) throws IOException {
        Map<String,Object> req = new HashMap<>();
        String kind = FollowupSupport.required(opts, "kind");
        if (!Set.of("scatter","line","bar","interval","errorbar","heatmap").contains(kind))
            throw new IOException("Choose --kind scatter, line, bar, interval, errorbar or heatmap.");
        req.put("kind", kind);
        for (String key : List.of("x", "y")) req.put(key, FollowupSupport.required(opts,key));
        for (String key : List.of("series","title","xlabel","ylabel","expected-version"))
            if (opts.containsKey(key)) req.put(key, FollowupSupport.required(opts,key));
        for (String key : List.of("x-type","y-type"))
            if (kind.equals("heatmap")) choice(opts,req,key,"category");
            else choice(opts,req,key,"numeric","category");
        MatplotlibArtistTable.settings(kind,opts,req);
        choice(opts,req,"format","svg","png","pdf");
        choice(opts,req,"svg-fonttype","path","none");
        if (opts.containsKey("svg-fonttype") && !req.get("format").equals("svg"))
            throw new IOException("Use --svg-fonttype with --format svg.");
        if ((opts.containsKey("orientation") || opts.containsKey("bar-mode")) && !kind.equals("bar"))
            throw new IOException("Use --orientation and --bar-mode with --kind bar.");
        if (kind.equals("bar")) {
            choice(opts,req,"orientation","vertical","horizontal");
            choice(opts,req,"bar-mode","grouped","stacked");
            String valueAxis = req.get("orientation").equals("vertical") ? "y" : "x";
            if (!req.get(valueAxis + "-type").equals("numeric"))
                throw new IOException("Use a numeric " + valueAxis + " axis for bar values.");
        }
        if (opts.containsKey("end") && !kind.equals("interval")) throw new IOException("Use --end with --kind interval.");
        if (kind.equals("interval")) {
            req.put("end", FollowupSupport.required(opts,"end"));
            if (!req.get("x-type").equals("numeric")) throw new IOException("Intervals require a numeric x axis.");
        }
        if (!kind.equals("errorbar") && (opts.containsKey("lower") || opts.containsKey("upper") || opts.containsKey("error-axis")))
            throw new IOException("Use --lower, --upper and --error-axis with --kind errorbar.");
        if (kind.equals("errorbar")) {
            for (String key : List.of("lower","upper")) req.put(key, FollowupSupport.required(opts,key));
            choice(opts,req,"error-axis","y","x");
            if (!req.get(req.get("error-axis")+"-type").equals("numeric"))
                throw new IOException("The error-bar axis must be numeric.");
        }
        for (String key : List.of("legend","invert-x","invert-y"))
            req.put(key, FollowupSupport.bool(opts,key,key.equals("legend") && opts.containsKey("series")));
        for (String key : List.of("width","height")) {
            double value = FollowupSupport.number(opts,key,key.equals("width") ? 6.4 : 4.8);
            if (!(value > 0 && value <= 100)) throw new IOException("--"+key+" must be within (0,100] inches.");
            req.put(key,value);
        }
        int dpi = FollowupSupport.integer(opts,"dpi",100,1,1200);
        req.put("dpi",dpi);
        double w=(double)req.get("width")*dpi, h=(double)req.get("height")*dpi;
        if (w<1 || h<1 || w*h>100_000_000 || w>32767 || h>32767)
            throw new IOException("Choose page dimensions and DPI giving at least one pixel per axis, at most 32,767 per axis and 100 million total.");
        return req;
    }

    private static void choice(Map<String,String> opts,Map<String,Object> request,String key,String... values) throws IOException {
        String v=opts.getOrDefault(key,values[0]);
        if (!List.of(values).contains(v)) throw new IOException("Choose --"+key+" "+String.join("|",values)+".");
        request.put(key,v);
    }

    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var request = settings(opts);
        var pins = new HashMap<String,AnalysisFileSupport.Pin>();
        for (String key : List.of("input","colors")) {
            if (key.equals("colors") && !opts.containsKey(key)) continue;
            Path p=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
            pins.put(key,AnalysisFileSupport.Pin.read(p));
            request.put(key,p.toString());
        }
        Path work=Files.createTempDirectory(out,"original-work-"), log=out.resolve("original.log");
        try {
            Path worker=work.resolve("render.py");
            try (var src=MatplotlibOriginal.class.getResourceAsStream("/org/jlinalg/matplotlib/render.py")) {
                if (src==null) throw new IOException("Restore the project package containing the matplotlib worker.");
                Files.copy(src,worker);
            }
            Path config=Files.writeString(work.resolve("request.json"),new Gson().toJson(request)).toAbsolutePath();
            int status=AnalysisFileSupport.process(List.of(FollowupSupport.executable(opts.getOrDefault("python","python")),
                    "-B",worker.toAbsolutePath().toString(),config.toString(),out.toAbsolutePath().toString()),
                    log,work,FollowupSupport.integer(opts,"timeout",1800,1,604800));
            if (status==3) throw new VariantScoreAnalysis.Unavailable(AnalysisFileSupport.diagnostic(log));
            if (status!=0) throw new IOException("Original matplotlib failed. "+AnalysisFileSupport.diagnostic(log));
            try (var reader=Files.newBufferedReader(out.resolve("runtime.json"))) {
                var runtime=JsonParser.parseReader(reader).getAsJsonObject();
                var version=runtime.get("matplotlib_version").getAsString();
                if (opts.containsKey("expected-version") && !version.equals(opts.get("expected-version")))
                    throw new IOException("Returned matplotlib version differs from requested release.");
                int n=runtime.get("rows").getAsInt();
                if (n<1 || !runtime.get("backend").getAsString().equalsIgnoreCase("Agg") ||
                        !runtime.get("kind").getAsString().equals(request.get("kind")))
                    throw new IOException("Unexpected matplotlib provider or plot dimensions.");
                MatplotlibArtistTable.check(out,request,runtime,COLUMNS,n);
                var output=out.resolve("plot."+request.get("format"));
                if (Files.size(output)<50 || !FollowupSupport.hash(output).equals(runtime.get("plot_sha256").getAsString()))
                    throw new IOException("Rendered graphic failed its SHA-256 readback.");
                manifest.put("matplotlib_version",version);
                for (var warning:runtime.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
            }
            for (var input:pins.entrySet()) {
                input.getValue().check(); manifest.put(input.getKey()+"_sha256",input.getValue().sha256());
            }
        } finally { FollowupSupport.removeTree(work); }
    }
}

