/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Render original ggplot2 layers with fixed geometries and explicit input-column mappings. */
final class Ggplot2Original {
    private Ggplot2Original() {}
    static final String HELP = """
        ggplot2 render-original (--input DATA.tsv --geom GEOMETRY --x COLUMN [--y COLUMN] | --layers SPEC.tsv) --out NEW
          Geometries: point, line, step, bar, col, tile, boxplot, violin, density, density2d, smooth.
          Supply y except for bar and density. Map optional --colour, --fill, --group and --facet columns.
          For points, add paired --xmin/--xmax and --ymin/--ymax columns for uncapped intervals.
          For bar or col, set --position stack|fill|identity. For smooth, set --smooth-method lm|loess.
          SPEC.tsv columns: geom, input, x, y, colour, fill, group, position (tab-separated).
          Use empty fields for unused mappings. Relative inputs are resolved against SPEC.tsv.
          --x-type, --y-type, --colour-type and --fill-type accept auto, numeric or factor.
          --x-levels, --y-levels, --colour-levels, --fill-levels and --facet-levels take ordered,
          comma-separated factor labels. Numeric axes support --x-transform / --y-transform
          identity|log1p|log10|log2|sqrt|reverse and --x-limits / --y-limits LOW,HIGH before statistics.
          --fill-low / --fill-high set a continuous Lab gradient; --tile-border sets a fixed tile stroke.
          --fill-values/--colour-values give comma-separated colours paired with explicit factor levels.
          --secondary-y-factor K maps the primary y to K*y. Optionally set --secondary-y-label TEXT
          and --secondary-y-breaks b1,b2,... in secondary units. Actual ticks appear in secondary-axis.tsv.
          --title TEXT, --x-label TEXT, --y-label TEXT, --format png|pdf.
          --width 960 and --height 640 are pixels; --dpi 96 determines physical dimensions.
          --rscript PATH, --library DIR, --require-version VERSION, --timeout-seconds 600.
          See docs/literature/ggplot2/ORIGINAL.md for the output tables and setup.
        """;
    private static final Set<String> GEOMS = Set.of("point","line","step","bar","col","tile","boxplot","violin","density","density2d","smooth");
    private static final Set<String> MAPPINGS = Set.of("geom","input","x","y","fill","colour","group","position");
    private static final Set<String> OPTIONS = Set.of("out","input","geom","layers","x","y","group","facet","colour","fill","position","xmin","xmax","ymin","ymax",
            "fill-low","fill-high","tile-border","fill-values","colour-values","x-type","y-type","fill-type","colour-type","x-levels","y-levels","fill-levels","colour-levels","facet-levels",
            "x-transform","y-transform","x-limits","y-limits","x-label","y-label","title","format","width","height","dpi",
            "secondary-y-factor","secondary-y-label","secondary-y-breaks","smooth-method","rscript","library","timeout-seconds","require-version");
    private static final String SETUP = "Install an original release using tools/literature/ggplot2/install_original.py --release 3.4.2 --library NEW --rscript PATH, or supply an existing --rscript PATH and --library DIR. See docs/literature/ggplot2/ORIGINAL.md";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ggplot2","render-original",opts,out,err,
                    (dir,manifest,warnings) -> render(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". Use ggplot2 render-original --help.");
            return 2;
        }
    }

    static void validate(Map<String,String> opts) {
        if (opts.containsKey("layers")) {
            if (!Collections.disjoint(opts.keySet(),MAPPINGS) || !Collections.disjoint(opts.keySet(),Set.of("xmin","xmax","ymin","ymax"))) throw new IllegalArgumentException("Use layer-table mappings with --layers");
        } else {
            String geom = FollowupSupport.required(opts,"geom");
            for (String axis : List.of("x","y")) {
                boolean lo = opts.containsKey(axis+"min"), hi = opts.containsKey(axis+"max");
                if (lo!=hi || (lo && !geom.equals("point"))) throw new IllegalArgumentException("Supply both "+axis+" bounds on a point layer");
            }
            if (!GEOMS.contains(geom)) throw new IllegalArgumentException("Unknown geometry "+geom);
            FollowupSupport.required(opts,"input");
            FollowupSupport.required(opts,"x");
            if (Set.of("bar","density").contains(geom)) {
                if (opts.containsKey("y")) throw new IllegalArgumentException(geom+" computes its own y");
            } else FollowupSupport.required(opts,"y");
            if (opts.containsKey("position") && !Set.of("bar","col").contains(geom)) throw new IllegalArgumentException("--position applies to bar and col");
            if (opts.containsKey("smooth-method") && !geom.equals("smooth")) throw new IllegalArgumentException("--smooth-method applies to smooth");
        }
        if (opts.containsKey("position") && !Set.of("stack","fill","identity").contains(opts.get("position"))) throw new IllegalArgumentException("Invalid --position");
        if (opts.containsKey("smooth-method") && !Set.of("lm","loess").contains(opts.get("smooth-method"))) throw new IllegalArgumentException("Invalid --smooth-method");
        if (opts.containsKey("fill-low")!=opts.containsKey("fill-high")) throw new IllegalArgumentException("Supply both ends of the fill gradient");
        if (opts.containsKey("fill-low") && opts.containsKey("fill-values")) throw new IllegalArgumentException("Select one fill scale");
        for (String aest:List.of("fill","colour")) {
            if (opts.containsKey(aest+"-values") && !opts.containsKey(aest+"-levels")) throw new IllegalArgumentException("Manual colours require --"+aest+"-levels");
        }
        for (String aes:List.of("x","y","colour","fill")) {
            String type=opts.getOrDefault(aes+"-type","auto");
            if (!Set.of("auto","factor","numeric").contains(type)) throw new IllegalArgumentException("Invalid --"+aes+"-type");
            if (opts.containsKey(aes+"-levels") && type.equals("numeric")) throw new IllegalArgumentException("Ordered levels require a factor for "+aes);
        }
        if ((opts.containsKey("secondary-y-label") || opts.containsKey("secondary-y-breaks")) && !opts.containsKey("secondary-y-factor"))
            throw new IllegalArgumentException("Secondary y settings require --secondary-y-factor");
        if (opts.containsKey("secondary-y-factor")) {
            double factor=FollowupSupport.finite(opts.get("secondary-y-factor"),"secondary y factor");
            if (!(factor>0) || "factor".equals(opts.get("y-type")) || opts.containsKey("y-levels"))
                throw new IllegalArgumentException("The secondary y axis requires a positive factor and a numeric primary y");
            if (opts.containsKey("secondary-y-breaks")) {
                double prior=Double.NEGATIVE_INFINITY;
                for (String text:opts.get("secondary-y-breaks").split(",",-1)) {
                    double current=FollowupSupport.finite(text,"secondary y break");
                    if (current<=prior) throw new IllegalArgumentException("Secondary y breaks must be increasing and distinct");
                    prior=current;
                }
            }
        }
        for (String axis:List.of("x","y")) {
            if (!Set.of("identity","log1p","log10","log2","sqrt","reverse").contains(opts.getOrDefault(axis+"-transform","identity")))
                throw new IllegalArgumentException("Invalid --"+axis+"-transform");
            if (opts.containsKey(axis+"-limits")) {
                String[] ends=opts.get(axis+"-limits").split(",",-1);
                if (ends.length!=2 || !(FollowupSupport.finite(ends[0],"lower limit")<FollowupSupport.finite(ends[1],"upper limit")))
                    throw new IllegalArgumentException("--"+axis+"-limits requires two increasing finite values");
            }
        }
        if (!Set.of("png","pdf").contains(opts.getOrDefault("format","png"))) throw new IllegalArgumentException("--format must be png or pdf");
        int width=FollowupSupport.integer(opts,"width",960,32,16000), height=FollowupSupport.integer(opts,"height",640,32,16000);
        if ((long)width*height>64000000) throw new IllegalArgumentException("Figure exceeds 64 million pixels");
        FollowupSupport.integer(opts,"dpi",96,24,1200);
        FollowupSupport.integer(opts,"timeout-seconds",600,1,86400);
    }

    private static void render(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        validate(opts);
        String mode=opts.containsKey("layers")?"layers":"input";
        Path input=Path.of(opts.get(mode)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Input TSV unavailable at "+input);
        Map<String,String> hashes=new LinkedHashMap<>();
        hashes.put(input.toString(),FollowupSupport.hash(input));
        if (mode.equals("layers")) {
            try (var reader=Files.newBufferedReader(input)) {
                if (!"geom\tinput\tx\ty\tcolour\tfill\tgroup\tposition".equals(reader.readLine()))
                    throw new IOException("Layer header must be geom, input, x, y, colour, fill, group, position (tab-separated)");
                int rows=0;
                for (String line;(line=reader.readLine())!=null;) {
                    String[] cells=line.split("\t",-1);
                    if (cells.length!=8 || !GEOMS.contains(cells[0]) || cells[1].isBlank() || cells[2].isBlank())
                        throw new IOException("Invalid layer definition on row "+(rows+2));
                    Path file=input.resolveSibling(cells[1]).normalize();
                    if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Layer input unavailable at "+file);
                    if (!hashes.containsKey(file.toString())) hashes.put(file.toString(),FollowupSupport.hash(file));
                    rows++;
                }
                if (rows==0) throw new IOException("The layer specification is empty");
            }
        }
        String exe=opts.getOrDefault("rscript",System.getenv().getOrDefault("GGPLOT2_RSCRIPT","Rscript"));
        if (exe.contains("/") || exe.contains("\\")) exe=Path.of(exe).toAbsolutePath().normalize().toString();
        String library=opts.getOrDefault("library",System.getenv().getOrDefault("GGPLOT2_R_LIBRARY",""));
        if (!library.isEmpty()) {
            Path p=Path.of(library).toAbsolutePath().normalize();
            if (!Files.isDirectory(p)) throw new VariantScoreAnalysis.Unavailable("Missing R library "+p+". "+SETUP);
            library=p.toString();
        }
        Path worker=dir.resolve("ggplot2-worker.R");
        try (var source=Ggplot2Original.class.getResourceAsStream("/org/jlinalg/cli/ggplot2/original.R")) {
            if (source==null) throw new IOException("Packaged ggplot2 R worker is missing");
            Files.copy(source,worker);
        }
        List<String> command=new ArrayList<>(List.of(exe,"--vanilla",worker.toAbsolutePath().toString(),
                mode,input.toString(),dir.toAbsolutePath().toString(),library));
        for (var entry:opts.entrySet()) {
            if (!Set.of("input","layers","out","rscript","library","timeout-seconds").contains(entry.getKey())) {
                command.add(entry.getKey());
                command.add(entry.getValue());
            }
        }
        Path log=dir.resolve("original.log");
        Process proc;
        try { proc=new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Rscript could not start. "+SETUP); }
        try {
            proc.getOutputStream().close();
            if (!proc.waitFor(FollowupSupport.integer(opts,"timeout-seconds",600,1,86400),TimeUnit.SECONDS))
                throw new IOException("Original ggplot2 timed out; increase --timeout-seconds or reduce the input");
        } finally {
            if (proc.isAlive()) { OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly(); }
            Files.deleteIfExists(worker);
        }
        if (proc.exitValue()!=0) {
            String message;
            try (var lines=Files.lines(log)) { message=String.join(" ",lines.limit(25).toList()); }
            if (proc.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(message+". "+SETUP);
            throw new IOException("ggplot2 could not render this layer. "+message);
        }
        Path notices=dir.resolve("upstream-warnings.txt");
        if (Files.isRegularFile(notices)) {
            try (var lines=Files.lines(notices)) { lines.distinct().forEach(w -> warnings.add("ggplot2: "+w)); }
        }
        for (String product:List.of("figure."+opts.getOrDefault("format","png"),"layer.tsv","outliers.tsv","panels.tsv","scales.tsv","runtime.tsv","layers.tsv")) {
            if (!Files.isRegularFile(dir.resolve(product)) || Files.size(dir.resolve(product))==0) throw new IOException("Missing original output "+product);
        }
        if (opts.containsKey("secondary-y-factor") && !Files.isRegularFile(dir.resolve("secondary-axis.tsv")))
            throw new IOException("Missing original secondary-axis ticks");
        for (var entry:hashes.entrySet())
            if (!entry.getValue().equals(FollowupSupport.hash(Path.of(entry.getKey())))) throw new IOException("Input changed during rendering: "+entry.getKey());
        manifest.put("plot_input_sha256",hashes);
        manifest.put("original_runtime",Files.readAllLines(dir.resolve("runtime.tsv")));
    }
}
