/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class Bin2CellCli {
    private Bin2CellCli() {}
    private static final Set<String> OPTIONS=Set.of("profile","input","visium-dir","spatial-images","image","sample-map",
            "he-labels","gex-labels","array-shape","block-size","overlap","context","python","models","timeout","out");
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    bin2cell --profile adrenal|lung --image FULL_RES_HE --out NEW_DIRECTORY
                      Select --input BINS.h5ad or --visium-dir SQUARE_002UM [--spatial-images DIRECTORY].
                      Adrenal requires --sample-map TSV (barcode, sample, x, y). Raw counts are summed per sample.
                      Lung uses H&E and expression segmentation, volume-ratio expansion and secondary-cell rescue.
                      Optional --he-labels NPZ and (lung only) --gex-labels NPZ reuse masks in the generated image frame.
                      --array-shape ROWS,COLS sets the lung array extent for a registered crop. Default 3350,3350.
                      --python PYTHON [--models DIRECTORY] [--block-size N --overlap N --context N]
                      Inspect WARNINGS.md and docs/bin2cell.md for study-specific count and coordinate requirements.
                    """);
            return 0;
        }
        try {
            var opts=options(args,OPTIONS);
            int[] exit={0};
            externalTransaction(opts,"bin2cell",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                String warning="";
                try {
                    var cfg=config(opts);
                    manifest.put("settings",cfg);
                    for (var entry:cfg.entrySet()) {
                        if (Set.of("input","image","sample-map","he-labels","gex-labels").contains(entry.getKey()))
                            manifest.put(entry.getKey()+"_sha256",hash(Path.of(entry.getValue())));
                    }
                    if (cfg.containsKey("visium-dir")) manifest.put("visium_sha256",visiumHashes(cfg));
                    exit[0]=execute(opts,cfg,work,dir.resolve("runtime.log"));
                    Path notice=work.resolve("notice.txt");
                    if (Files.isRegularFile(notice)) warning=Files.readString(notice);
                    if (exit[0]==0) {
                        Path candidate=work.resolve("candidate");
                        if (cfg.get("profile").equals("adrenal")) {
                            int n=Bin2CellCounts.aggregate(work.resolve("raw"),candidate.resolve("cells-mex"));
                            if (n>0) warning+="\n"+n+" sample-map rows had no segmentation label after filtering. The archived R paste operation retains them in sample-specific Cell_NA groups. Review them before biological interpretation.\n";
                        }
                        Files.move(candidate,dir.resolve("results"));
                    }
                } catch (Exception ex) {
                    exit[0]=2;
                    warning=Objects.toString(ex.getMessage(),ex.toString());
                } finally {
                    if (exit[0]==3) warning+="\nInstall the private CPU runtime with tools/literature/stardist/install.py on a permitted Linux x86_64 CPython 3.12 host, then set --python. If unavailable, skip this analysis.\n";
                    if (exit[0]==2) warning+="\nCheck sample identities, sparse counts, image scale, array extent, masks and runtime.log. Rerun in a new directory.\n";
                    String state=exit[0]==0?"completed":exit[0]==3?"skipped-dependency-unavailable":"failed";
                    manifest.put("analysis_status",state);
                    Files.writeString(dir.resolve("WARNINGS.md"),"# bin2cell "+state+"\n\n"+warning+"\n");
                    Files.writeString(dir.resolve("analysis-status.json"),FastpJson.json(Map.of("status",state,"exit",exit[0])));
                    try (var entries=Files.walk(work)) {
                        for (Path p:entries.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            Path dest=Path.of(required(opts,"out")).toAbsolutePath();
            err.println("BIN2CELL "+(exit[0]==3?"SKIPPED. ":exit[0]==2?"FAILED. ":"")+"Read "+dest.resolve("WARNINGS.md"));
            if (exit[0]==0) out.println("Results in "+dest.resolve("results"));
            return exit[0];
        } catch (Exception ex) { err.println("BIN2CELL FAILED. "+ex.getMessage()); return 2; }
    }

    private static Map<String,String> config(Map<String,String> opts) throws IOException {
        String profile=required(opts,"profile");
        if (!Set.of("adrenal","lung").contains(profile)) throw new IllegalArgumentException("Select adrenal or lung");
        if (opts.containsKey("input")==opts.containsKey("visium-dir")) throw new IllegalArgumentException("Select one --input or --visium-dir");
        if (opts.containsKey("spatial-images") && !opts.containsKey("visium-dir")) throw new IllegalArgumentException("--spatial-images requires --visium-dir");
        boolean adrenal=profile.equals("adrenal");
        if (adrenal!=opts.containsKey("sample-map")) throw new IllegalArgumentException("--sample-map applies to and is required for the adrenal study");
        if (adrenal && (opts.containsKey("gex-labels") || opts.containsKey("array-shape"))) throw new IllegalArgumentException("Expression-image settings apply to lung");
        var cfg=new LinkedHashMap<String,String>(); cfg.put("profile",profile);
        required(opts,"image");
        for (String k:List.of("input","image","sample-map","he-labels","gex-labels","visium-dir","spatial-images","models")) {
            if (!opts.containsKey(k)) continue;
            Path path=Path.of(required(opts,k)).toAbsolutePath().normalize();
            if (!k.equals("models")) {
                boolean dir=k.equals("visium-dir") || k.equals("spatial-images");
                if (dir?!Files.isDirectory(path):!Files.isRegularFile(path)) throw new IOException("Invalid --"+k+" path: "+path);
            }
            cfg.put(k,path.toString());
        }
        for (String k:List.of("block-size","overlap","context")) if (opts.containsKey(k))
            cfg.put(k,Integer.toString(integer(opts,k,0,k.equals("block-size")?1:0,Integer.MAX_VALUE)));
        if (opts.containsKey("array-shape")) {
            String shape=required(opts,"array-shape");
            if (!shape.matches("[1-9][0-9]*,[1-9][0-9]*")) throw new IllegalArgumentException("Expected --array-shape ROWS,COLS");
            cfg.put("array-shape",shape);
        }
        return cfg;
    }

    private static Map<String,String> visiumHashes(Map<String,String> cfg) throws IOException {
        Path root=Path.of(cfg.get("visium-dir")), spatial=root.resolve("spatial");
        Path images=cfg.containsKey("spatial-images")?Path.of(cfg.get("spatial-images")):spatial;
        Path positions=List.of("tissue_positions.csv","tissue_positions.parquet","tissue_positions_list.csv").stream()
                .map(spatial::resolve).filter(Files::isRegularFile).findFirst().orElseThrow(()->new IOException("Missing 2-micron tissue positions"));
        var files=List.of(root.resolve("filtered_feature_bc_matrix.h5"),positions,spatial.resolve("scalefactors_json.json"),
                images.resolve("tissue_hires_image.png"),images.resolve("tissue_lowres_image.png"));
        var result=new LinkedHashMap<String,String>();
        for (Path file:files) result.put(file.toString(),hash(file));
        return result;
    }

    private static int execute(Map<String,String> opts,Map<String,String> cfg,Path work,Path log) throws Exception {
        for (String name:List.of("bin2cell_driver.py","stardist_driver.py")) {
            try (var in=Bin2CellCli.class.getResourceAsStream("/org/jlinalg/omics/"+name)) {
                if (in==null) throw new IOException("Missing packaged resource "+name);
                Files.copy(in,work.resolve(name));
            }
        }
        var cmd=new ArrayList<>(List.of(executable(opts.getOrDefault("python","python3")),"-I","-B","bin2cell_driver.py"));
        cfg.forEach((k,v)->{cmd.add("--"+k);cmd.add(v);});
        var pb=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for (String k:List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","TF_NUM_INTRAOP_THREADS","TF_NUM_INTEROP_THREADS")) pb.environment().put(k,"1");
        for (String k:List.of("KERAS_HOME","NUMBA_CACHE_DIR","MPLCONFIGDIR")) pb.environment().put(k,work.resolve(k).toString());
        pb.environment().put("CUDA_VISIBLE_DEVICES","-1");
        int deadline=integer(opts,"timeout",86400,1,604800);
        Process p;
        try { p=pb.start(); }
        catch (IOException ex) { Files.writeString(work.resolve("notice.txt"),"Python could not start. "+ex.getMessage()); return 3; }
        try { if (!p.waitFor(deadline,TimeUnit.SECONDS)) throw new IOException("bin2cell exceeded "+deadline+" seconds"); }
        finally { if (p.isAlive()) { OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly); p.destroyForcibly(); p.waitFor(); } }
        return p.exitValue()==0?0:p.exitValue()==3?3:2;
    }
}
