/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class ImcRtoolsRuntime {
    private ImcRtoolsRuntime() {}

    static void run(String op,Map<String,String> opts,Path cells,Path edges,Path work,Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String requested=opts.getOrDefault("rscript",System.getenv().getOrDefault("OMICS_RSCRIPT","Rscript"));
        String rscript=FollowupSupport.executable(requested);
        double distance=FollowupSupport.finite(opts.getOrDefault("max-distance","20"),"max-distance");
        double p=FollowupSupport.finite(opts.getOrDefault("p-threshold","0.05"),"p-threshold");
        if (distance<=0 || p<=0 || p>=1) throw new IllegalArgumentException("Require positive max-distance and 0<p-threshold<1");
        int it=FollowupSupport.integer(opts,"iterations",1000,1,Integer.MAX_VALUE);
        int seed=FollowupSupport.integer(opts,"seed",op.equals("neighborhoods") ? 220705 : 221029,0,Integer.MAX_VALUE);
        int centers=FollowupSupport.integer(opts,"centers",10,1,Integer.MAX_VALUE);
        Path runner=work.resolve("imcrtools.R");
        try (InputStream source=ImcRtoolsRuntime.class.getResourceAsStream("/org/jlinalg/imcrtools/run.R")) {
            if (source==null) throw new IOException("Missing packaged imcRtools runner");
            Files.copy(source,runner);
        }
        List<String> args=List.of(rscript,"--vanilla",runner.toString(),op,cells.toString(),edges==null ? "" : edges.toString(),
            opts.getOrDefault("type-column","cell_type"),opts.getOrDefault("group-column","image"),Double.toString(distance),
            Integer.toString(it),Integer.toString(seed),Double.toString(p),Integer.toString(centers));
        manifest.put("runner_sha256",FollowupSupport.hash(runner));
        manifest.put("arguments",args);
        Path log=work.getParent().resolve("original.log");
        Process process;
        try {
            process=new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start "+rscript+". Install R and imcRtools, or supply --rscript. "+e.getMessage());
        }
        int code;
        try {
            code=process.waitFor();
        } catch (InterruptedException e) {
            OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
            process.destroyForcibly();
            throw e;
        }
        manifest.put("upstream_exit_code",code);
        if (code==3) throw new VariantScoreAnalysis.Unavailable("The R environment lacks required packages. See original.log and install imcRtools with BiocManager");
        if (code!=0) throw new IOException("The upstream R workflow exited "+code+". See original.log for its specific error");
        Files.delete(runner);
        String output=switch(op) {
            case "graph" -> "edges.tsv";
            case "interactions" -> "interactions.tsv";
            default -> "clusters.tsv";
        };
        if (!Files.isRegularFile(work.resolve(output)) || !Files.isRegularFile(work.resolve("versions.tsv")))
            throw new IOException("Missing upstream results. Inspect original.log");
        try (var lines=Files.lines(log)) {
            if (lines.anyMatch(l->l.startsWith("Warning") || l.contains("Warning message")))
                warnings.add("The upstream workflow emitted R warnings. Inspect original.log before interpreting "+output+".");
        }
    }
}
