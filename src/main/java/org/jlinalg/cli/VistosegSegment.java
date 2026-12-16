/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

final class VistosegSegment {
    static final Set<String> OPTIONS=Set.of("out","image","clusters","seed","max-iterations","previews");
    static final String HELP="""
            vistoseg segment --image RGB --clusters N --out NEW [--seed 0 --max-iterations 100 --previews true]
              Three chromaticity k-means attempts produce one-based clusters.tif and masked RGB cluster previews.
              Inspect cluster-N.tif to choose the nucleus color class for refine.
            """;
    private VistosegSegment() {}
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,"image"));
        FollowupSupport.required(opts,"clusters");
        int n=FollowupSupport.integer(opts,"clusters",5,1,255);
        int it=FollowupSupport.integer(opts,"max-iterations",100,1,10000);
        long seed=Long.parseLong(opts.getOrDefault("seed","0"));
        boolean previews=FollowupSupport.bool(opts,"previews",true);
        VistosegColors.RGB raw=VistosegColors.rgb(path);
        int w=raw.width(),h=raw.height();
        int[] adjusted=VistosegColors.enhance(raw);raw=null;
        var fitted=new VistosegCluster(adjusted).fit(adjusted,n,seed,it);
        VistosegColors.writeGray(dir.resolve("clusters.tif"),w,h,fitted.labels());
        var rgb=new VistosegColors.RGB(w,h,adjusted);
        try(var out=VariantScoreAnalysis.output(dir,"clusters.tsv","label","pixels","mean_a_star","mean_b_star","preview")) {
            for(int i=0;i<n;i++) {
                String name=previews?"cluster-"+(i+1)+".tif":"";
                if(previews) VistosegColors.writeMasked(dir.resolve(name),rgb,fitted.labels(),i+1);
                out.printRecord(i+1,fitted.counts()[i],fitted.meanA()[i],fitted.meanB()[i],name);
            }
        }
        manifest.put("rgb_sha256",FollowupSupport.hash(path));manifest.put("width",w);manifest.put("height",h);
        manifest.put("attempts",3);manifest.put("seed",seed);manifest.put("winning_iterations",fitted.iterations());
        manifest.put("standardized_chromaticity_sse",fitted.sse());
        if(!fitted.converged()) warnings.add("The selected k-means attempt reached the iteration limit. Inspect the previews or raise --max-iterations.");
    }
}
