/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Run the original winnerscurse bootstrap. Keep identifiers out of R's type inference. */
final class StudyWinnersCurse {
    private StudyWinnersCurse() {}

    private static final String SCRIPT = """
            if (!requireNamespace("winnerscurse",quietly=TRUE) ||
                as.character(packageVersion("winnerscurse")) != "0.1.1") quit(status=3)
            args <- commandArgs(TRUE)
            s <- read.delim("effects.tsv",colClasses=c("integer","numeric","numeric"))
            options(warn=1, digits=17)
            adjusted <- winnerscurse::BR_ss(s,seed_opt=TRUE,seed=as.integer(args[1]))
            stopifnot(nrow(adjusted)==nrow(s), all(is.finite(adjusted$beta_BR_ss)),
                      identical(sort(adjusted$rsid),s$rsid))
            writeLines(sprintf("%d\\t%.17g",adjusted$rsid,adjusted$beta_BR_ss),"corrected.tsv")
            writeLines(c(R.version.string,as.character(packageVersion("winnerscurse"))),"runtime.txt")
            """;

    private record Variant(String id, double beta, double se) {}

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        int seed=positive(opts.getOrDefault("seed","1998"),"seed");
        int timeout=positive(opts.getOrDefault("timeout-seconds","3600"),"timeout-seconds");
        var variants=new ArrayList<Variant>();
        var ids=new HashSet<String>();
        Path tmp=Files.createDirectory(dir.resolve("bootstrap"));
        try (var inputs=open(path,"variant","beta","se");
             var out=Files.newBufferedWriter(tmp.resolve("effects.tsv"))) {
            out.write("rsid\tbeta\tse\n");
            for (var row:inputs) {
                String id=field(row,"variant");
                if (!ids.add(id) || id.matches("(?s).*[\\t\\r\\n].*")) throw new IOException("Use unique single-line variant identifiers");
                double b=number(field(row,"beta"),"beta"), se=number(field(row,"se"),"se");
                if (se<=0 || !Double.isFinite(b/se)) throw new IOException("Check standard error and z score for "+id);
                variants.add(new Variant(id,b,se));
                out.write(variants.size()+"\t"+b+"\t"+se+"\n");
            }
        }
        if (variants.size()<=5) throw new IOException("BR_ss needs more than five variants. Supply the complete discovery summary");
        if (!opts.containsKey("rscript"))
            throw new VariantScoreAnalysis.Unavailable("Install R with winnerscurse 0.1.1 and supply --rscript FILE. See docs/gwas-models.md");
        Path r=Path.of(opts.get("rscript")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(r) || !Files.isExecutable(r))
            throw new VariantScoreAnalysis.Unavailable("Supply a working --rscript executable with winnerscurse 0.1.1 installed");
        Files.writeString(tmp.resolve("bootstrap.R"),SCRIPT);
        Path log=dir.resolve("runtime.log");
        int code=process(List.of(r.toString(),"--vanilla","bootstrap.R",Integer.toString(seed)),log,tmp,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install winnerscurse 0.1.1 and its R dependencies. See docs/gwas-models.md");
        if (code!=0 || !Files.isRegularFile(tmp.resolve("corrected.tsv")) || !Files.isRegularFile(tmp.resolve("runtime.txt")))
            throw new IOException("BR_ss failed. Check R, spline inputs and z-score diversity. "+diagnostic(log));
        var runtime=Files.readAllLines(tmp.resolve("runtime.txt"));
        if (runtime.size()!=2 || !runtime.get(1).equals("0.1.1")) throw new IOException("Unexpected bootstrap runtime");
        var seen=new BitSet();
        try (var reader=Files.newBufferedReader(tmp.resolve("corrected.tsv"));
             var output=Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            output.write("variant\tbeta\tse\tcorrected_beta\n");
            for (String line; (line=reader.readLine())!=null;) {
                String[] pair=line.split("\t",-1);
                if (pair.length!=2) throw new IOException("Malformed BR_ss output");
                int index=positive(pair[0],"index")-1;
                if (index>=variants.size() || seen.get(index)) throw new IOException("Unexpected BR_ss row index");
                seen.set(index);
                Variant v=variants.get(index);
                double adj=number(pair[1],"corrected_beta");
                if (adj!=0 && (Math.signum(adj)!=Math.signum(v.beta) || Math.abs(adj)>Math.abs(v.beta)))
                    throw new IOException("Invalid corrected effect for "+v.id);
                output.write(v.id+"\t"+v.beta+"\t"+v.se+"\t"+adj+"\n");
            }
        }
        if (seen.cardinality()!=variants.size()) throw new IOException("Incomplete BR_ss output");
        manifest.put("seed",seed);
        manifest.put("runtime",runtime);
        manifest.put("variants",variants.size());
        if (Files.size(log)>0) warnings.add("Inspect runtime.log for R startup or spline warnings.");
        warnings.add("Bootstrap estimates depend on the full discovery ranking and seed. Original SE is retained. Do not treat corrected linear effects as odds ratios.");
        FollowupSupport.removeTree(tmp);
    }
}
