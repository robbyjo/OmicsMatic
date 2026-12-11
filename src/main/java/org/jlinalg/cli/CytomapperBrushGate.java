/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

/** Replays an explicit rectangular Shiny brush selection in the original package. */
final class CytomapperBrushGate {
    private CytomapperBrushGate() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("help","--help","-h").contains(args[0])) {
            out.println("""
                cytomapper brush-gate --cells OBJECT.rds --cells-key ROI_COLUMN --roi ID --assay NAME
                  --x-marker X --y-marker Y --xmin N --xmax N --ymin N --ymax N --out NEW
                  [--rscript Rscript] [--r-library DIRECTORY] [--timeout-seconds N]
                Uses the original cytomapperShiny brush helper on the supplied expression assay.
                Supply bounds for both axes. Outputs gate.tsv, selected.tsv, bounds.tsv and gate-metadata.tsv.""");
            return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("cells","cells-key","roi","assay","x-marker","y-marker","xmin","xmax","ymin","ymax",
                    "out","rscript","r-library","timeout-seconds"));
            return VariantScoreAnalysis.execute("cytomapper","brush-gate",opts,out,err,(dir,m,w)->gate(opts,dir,m));
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See cytomapper brush-gate --help."); return 2; }
    }

    private static void gate(Map<String,String> o, Path dir, Map<String,Object> manifest) throws Exception {
        Path cells=Path.of(FollowupSupport.required(o,"cells")).toRealPath();
        if (!Files.isRegularFile(cells)) throw new IOException("Supply a cell object RDS");
        Path driver=dir.getParent().resolve("brush-driver.R");
        var cmd=new ArrayList<>(List.of(FollowupSupport.executable(o.getOrDefault("rscript","Rscript")),"--vanilla",driver.toString(),cells.toString()));
        for (String key:List.of("cells-key","roi","assay","x-marker","y-marker","xmin","xmax","ymin","ymax")) cmd.add(FollowupSupport.required(o,key));
        cmd.add(dir.toAbsolutePath().toString());
        if (o.get("x-marker").equals(o.get("y-marker"))) throw new IOException("Specify two distinct expression axes");
        for (String axis:List.of("x","y")) {
            double min=FollowupSupport.number(o,axis+"min",0),max=FollowupSupport.number(o,axis+"max",0);
            if (min>max) throw new IOException(axis+"min is greater than "+axis+"max");
        }
        try (var source=CytomapperBrushGate.class.getResourceAsStream("/org/jlinalg/cytomapper/brush.R")) {
            if (source==null) throw new IOException("Missing packaged cytomapper brush driver");
            Files.copy(source,driver);
        }
        try {
            manifest.put("cells_sha256",FollowupSupport.hash(cells)); manifest.put("driver_sha256",FollowupSupport.hash(driver));
            manifest.put("arguments",cmd);
            CytomapperOriginal.invoke(cmd,o,dir,manifest,FollowupSupport.integer(o,"timeout-seconds",3600,1,Integer.MAX_VALUE));
            for (String file:List.of("gate.tsv","selected.tsv","bounds.tsv","gate-metadata.tsv"))
                if (!Files.isRegularFile(dir.resolve(file)) || Files.size(dir.resolve(file))==0) throw new IOException("Original brush did not produce "+file);
            var expected=new HashSet<String>(); var all=new HashSet<String>();
            try (var table=new GwasE2gTsv(dir.resolve("gate.tsv"),"cell_id","selected")) {
                while (table.next()) {
                    String id=table.get("cell_id"), value=table.get("selected");
                    if (id.isBlank() || !all.add(id) || !Set.of("TRUE","FALSE").contains(value)) throw new IOException("Invalid or duplicate gate row "+table.line());
                    if (value.equals("TRUE")) expected.add(id);
                }
            }
            int n=expected.size();
            try (var selected=new GwasE2gTsv(dir.resolve("selected.tsv"),"cell_id")) {
                while (selected.next()) if (!expected.remove(selected.get("cell_id"))) throw new IOException("Unexpected or duplicated selected cell");
            }
            if (!expected.isEmpty()) throw new IOException("Selected cell identifiers missing from selected.tsv");
            manifest.put("evaluated_cells",all.size()); manifest.put("selected_cells",n);
        } finally { Files.deleteIfExists(driver); }
    }
}
