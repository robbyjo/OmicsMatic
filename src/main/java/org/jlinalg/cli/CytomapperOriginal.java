/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Upstream plotPixels/plotCells on one original ROI. */
final class CytomapperOriginal {
    private CytomapperOriginal() { }
    private static final Set<String> OPTIONS=Set.of("images","masks","cells","roi","roi-mode","image-key","mask-key","cells-key","cell-key",
            "phenotype-key","outline-key","palette-metadata","pixel-style","channels","rscript","r-library","timeout-seconds","out");

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("help","--help","-h").contains(args[0])) {
            out.println("cytomapper "+op+(op.equals("plot-pixels")?
                " --images IMAGE_LIST.rds --channels MARKER[,MARKER...] [--image-key KEY] [--masks MASKS.rds --cells CELLS.rds --cell-key KEY --phenotype-key KEY]":
                " --masks MASKS.rds --cells CELLS.rds --cell-key KEY --phenotype-key KEY")+
                " --roi ID[,ID...] --out NEW\n"+
                "Use --roi-mode joint (default) or separate for independent per-field plotting and scaling.\n"+
                "List ROI lookup uses names by default. --image-key and --mask-key choose image metadata columns.\n"+
                "For labels, --cells-key names the ROI column in cell metadata (default image_id).\n"+
                "Pixel style TSV via --pixel-style: marker, brightness, contrast, gamma, low_colour, high_colour.\n"+
                "Optional --palette-metadata KEY[:VAR[,VAR]] takes named colour vectors from cell-object metadata. --outline-key KEY adds a plot-cells outline.\n"+
                "Optional --rscript FILE, --r-library DIRECTORY, --timeout-seconds N. Single ROI: image.png, image.rds. Multiple ROIs: numbered images/ and runtime.tsv.");
            return 0;
        }
        try {
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("cytomapper",op,o,out,err,(dir,m,w) -> plot(op,o,dir,m,w));
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See cytomapper "+op+" --help."); return 2; }
    }

    private static String input(Map<String,String> o,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(o,key)).toRealPath();
        if (!Files.isRegularFile(path)) throw new IOException("Supply a readable RDS for --"+key);
        return path.toString();
    }
    private static void plot(String op, Map<String,String> o, Path dir, Map<String,Object> m,List<String> warnings) throws Exception {
        boolean pixels=op.equals("plot-pixels"), annotated=!pixels || o.containsKey("masks") || o.containsKey("cells") || o.containsKey("phenotype-key") || o.containsKey("cell-key");
        if (!pixels && (o.containsKey("images") || o.containsKey("image-key") || o.containsKey("channels") || o.containsKey("pixel-style"))) throw new IOException("Image channels apply to plot-pixels");
        if (pixels && o.containsKey("outline-key")) throw new IOException("For plot-pixels use --phenotype-key to outline cells");
        if (!annotated && (o.containsKey("mask-key") || o.containsKey("cells-key") || o.containsKey("palette-metadata"))) throw new IOException("Supply mask and cell inputs for an annotated plot");
        String images=pixels?input(o,"images"):"", channels=pixels?FollowupSupport.required(o,"channels"):"";
        String masks=annotated?input(o,"masks"):"", cells=annotated?input(o,"cells"):"";
        String cellKey=annotated?FollowupSupport.required(o,"cell-key"):"", phenotype=annotated?FollowupSupport.required(o,"phenotype-key"):"";
        String roi=FollowupSupport.required(o,"roi");
        var rois=Arrays.stream(roi.split(",",-1)).map(String::trim).toList();
        if (rois.stream().anyMatch(String::isBlank) || new HashSet<>(rois).size()!=rois.size()) throw new IOException("Supply distinct nonempty ROI identifiers");
        String style=o.containsKey("pixel-style")?input(o,"pixel-style"):"";
        String roiMode=o.getOrDefault("roi-mode","joint");
        if (!Set.of("joint","separate").contains(roiMode)) throw new IOException("Select a joint or separate ROI mode");
        int timeout=FollowupSupport.integer(o,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        Path script=dir.resolve("render.R");
        try (var stream=CytomapperOriginal.class.getResourceAsStream("/org/jlinalg/cytomapper/render.R")) {
            if (stream==null) throw new IOException("Missing packaged cytomapper R driver");
            Files.copy(stream,script);
        }
        var cmd=List.of(FollowupSupport.executable(o.getOrDefault("rscript","Rscript")),"--vanilla",script.toAbsolutePath().toString(),
                op,roi,images,masks,cells,channels,o.getOrDefault("image-key","@names"),o.getOrDefault("mask-key","@names"),
                o.getOrDefault("cells-key","image_id"),cellKey,phenotype,style,o.getOrDefault("palette-metadata",""),o.getOrDefault("outline-key",""),roiMode);
        var hashes=new LinkedHashMap<String,String>();
        for (String key:List.of("images","masks","cells","pixel-style")) {
            if (o.containsKey(key)) hashes.put(key,FollowupSupport.hash(Path.of(o.get(key))));
        }
        m.put("source_file_sha256",hashes);
        m.put("driver_sha256",FollowupSupport.hash(script));
        m.put("arguments",cmd);
        invoke(cmd,o,dir,m,timeout);
        var products=new ArrayList<>(List.of("panel.pdf","runtime.tsv"));
        for (int i=0;i<rois.size();i++) {
            String prefix=rois.size()==1 ? "image" : "images/"+String.format(Locale.ROOT,"%04d",i+1);
            products.add(prefix+".png"); products.add(prefix+".rds");
        }
        for (String f:products) if (!Files.isRegularFile(dir.resolve(f)) || Files.size(dir.resolve(f))==0)
            throw new IOException("Original cytomapper did not generate "+f+". Inspect original.log");
        Files.delete(script);
        if (Files.exists(dir.resolve("upstream-warnings.txt"))) warnings.addAll(Files.readAllLines(dir.resolve("upstream-warnings.txt")));
    }
    static void invoke(List<String> cmd,Map<String,String> o,Path dir,Map<String,Object> m,int timeout) throws Exception {
        var pb=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(dir.getParent().resolve("original.log").toFile());
        if (o.containsKey("r-library")) {
            Path lib=Path.of(o.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore the R package library at "+lib);
            pb.environment().put("R_LIBS_USER",lib.toString());
        }
        Process p;
        try { p=pb.start(); }
        catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Install R with cytomapper and set --rscript to Rscript ("+e.getMessage()+")"); }
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original cytomapper exceeded "+timeout+" seconds. Inspect original.log");
        } finally {
            if (p.isAlive()) {
                var children=OwnedProcesses.descendants(p).toList(); children.forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
                for (var child:children) if (child.isAlive()) child.onExit().get(10,TimeUnit.SECONDS);
            }
        }
        m.put("upstream_exit_code",p.exitValue());
        if (p.exitValue()==3) {
            String message=Files.isRegularFile(dir.resolve("missing.txt"))?Files.readString(dir.resolve("missing.txt")).trim():"Missing R packages. Inspect original.log";
            throw new VariantScoreAnalysis.Unavailable(message);
        }
        if (p.exitValue()!=0) throw new IOException("Original cytomapper exited "+p.exitValue()+". Inspect original.log and check RDS classes, ROI and feature names");
    }
}
