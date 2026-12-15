/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

final class ComplexHeatmapPseudotime {
    private ComplexHeatmapPseudotime() {}
    static final Set<String> OPTIONS=Set.of("matrix","pseudotime","df","points","row-seriation","seed","rscript","r-library","timeout","out");
    static final String HELP="""
            complexheatmap prepare-pseudotime --matrix GENES_BY_CELL.tsv[.gz] --pseudotime TIMES.tsv[.gz] --out NEW
              Times: id, pseudotime. Provide one preselected lineage. Uses R stats::smooth.spline with --df 12.
              Default grid: distinct observed times. Use --points N for an equally spaced grid.
              Optional --row-seriation METHOD [--seed 1] uses R seriation and Euclidean gene distances.
              Use --rscript PATH and --r-library DIR when needed. Outputs matrix.tsv, times.tsv and row-order.txt.
            """;
    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path matrix=Path.of(FollowupSupport.required(opts,"matrix")).toAbsolutePath();
        Path timeFile=Path.of(FollowupSupport.required(opts,"pseudotime")).toAbsolutePath();
        var expr=Impute5Original.Pin.read(matrix);var times=Impute5Original.Pin.read(timeFile);
        double df=FollowupSupport.number(opts,"df",12.0);
        if(!Double.isFinite(df) || df<=1) throw new IOException("Require finite --df greater than one");
        int points=opts.containsKey("points")?FollowupSupport.integer(opts,"points",100,2,100000):0;
        int seed=FollowupSupport.integer(opts,"seed",1,0,Integer.MAX_VALUE);
        if(opts.containsKey("seed") && !opts.containsKey("row-seriation")) throw new IOException("--seed requires --row-seriation");
        String method=opts.getOrDefault("row-seriation",""),lib="";
        if(opts.containsKey("row-seriation") && method.isBlank()) throw new IOException("Supply a seriation method name");
        if(opts.containsKey("r-library")) {
            Path p=Path.of(opts.get("r-library")).toAbsolutePath();
            if(!Files.isDirectory(p)) throw new VariantScoreAnalysis.Unavailable("Restore the supplied R library directory");
            lib=p.toString();
        }
        Path tmp=Files.createTempDirectory(out,"spline-worker-");
        try {
            Path script=tmp.resolve("smooth.R");
            try(var in=ComplexHeatmapPseudotime.class.getResourceAsStream("/org/jlinalg/complexheatmap/smooth.R")) {
                if(in==null) throw new IOException("Missing packaged smooth.R worker");
                Files.copy(in,script);
            }
            Path log=out.resolve("smoothing.log");
            var cmd=List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),"--vanilla",
                    script.toAbsolutePath().toString(),matrix.toString(),timeFile.toString(),Double.toString(df),
                    Integer.toString(points),method,lib,out.toAbsolutePath().toString(),Integer.toString(seed));
            int status=Impute5Original.process(cmd,log,tmp,FollowupSupport.integer(opts,"timeout",3600,1,604800));
            if(status==3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if(status!=0) throw new IOException("Pseudotime smoothing failed. "+Impute5Original.diagnostic(log));
            for(String file:List.of("matrix.tsv","times.tsv","spline-fits.tsv","row-order.txt","runtime.tsv"))
                if(!Files.isRegularFile(out.resolve(file)) || Files.size(out.resolve(file))==0) throw new IOException("Missing smoothing result "+file);
            if(Files.isRegularFile(out.resolve("r-warnings.txt"))) warnings.addAll(Files.readAllLines(out.resolve("r-warnings.txt")));
            expr.check();times.check();
            manifest.put("matrix_sha256",expr.sha256());manifest.put("pseudotime_sha256",times.sha256());
            manifest.put("target_df",df);manifest.put("prediction_grid",points==0?"distinct observed times":points+" equally spaced times");
            if(!method.isEmpty()) manifest.put("seriation_seed",seed);
            manifest.put("row_seriation",method.isEmpty()?"input feature order":method);
        } finally { FollowupSupport.removeTree(tmp); }
    }
}
