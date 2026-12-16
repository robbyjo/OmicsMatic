/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Numeric study matrices dispatched to the original R implementations. */
final class StudyEvidenceR {
    private StudyEvidenceR() {}
    private static final Map<String,String> PACKAGES=Map.of(
            "clustimpute","ClustImpute 0.2.4", "nbclust","NbClust 3.0.1",
            "factoextra","factoextra 2.2.0", "mclust","mclust 6.1.4", "gxeprs","GxEprs 1.2");

    static void run(String op,Path path,Path dir,Map<String,String> opts,Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String dep=PACKAGES.get(op);
        int seed=positive(opts.getOrDefault("seed",op.equals("mclust")?"220224":"150519"),"seed");
        int timeout=positive(opts.getOrDefault("timeout-seconds","3600"),"timeout-seconds");
        int count=positive(opts.getOrDefault("iterations",op.equals("gxeprs")?"1000":"10"),"iterations");
        int k=positive(opts.getOrDefault("clusters",opts.getOrDefault("max-clusters","8")),"clusters");
        String family=opts.getOrDefault("family","quantitative");
        if (!Set.of("binary","quantitative").contains(family)) throw new IOException("Use quantitative or binary");
        Path tmp=Files.createDirectory(dir.resolve("runtime"));
        Set<String> ids=new HashSet<>();
        int missing=0;
        List<String> columns;
        try (var table=open(path,"id");
             var keys=Files.newBufferedWriter(tmp.resolve("ids.txt"));
             var output=Files.newBufferedWriter(tmp.resolve("matrix.tsv"))) {
            columns=table.getHeaderNames().stream().filter(x -> !x.equals("id")).toList();
            if (columns.size()<(op.equals("mclust")?1:2)) throw new IOException("Supply numeric columns after id");
            for (String col:columns) if (col.isBlank() || col.matches("(?s).*[\\r\\n\\t].*"))
                throw new IOException("Use single-line column names");
            if (op.equals("gxeprs") && (columns.size()<4 ||
                    !columns.subList(0,4).equals(List.of("outcome","environment","additive","interaction"))))
                throw new IOException("Use id, outcome, environment, additive, interaction, then numeric covariates");
            output.write(String.join("\t",columns));
            output.newLine();
            for (var row:table) {
                String id=field(row,"id");
                if (!ids.add(id) || id.matches("(?s).*[\\r\\n\\t].*")) throw new IOException("Use unique single-line IDs");
                keys.write(id);
                keys.newLine();
                boolean first=true;
                for (String col:columns) {
                    if (!first) output.write('\t');
                    first=false;
                    String text=field(row,col);
                    if (op.equals("clustimpute") && text.equals("NA")) {
                        output.write("NA");
                        missing++;
                    } else output.write(Double.toString(number(text,col)));
                }
                output.newLine();
            }
        }
        int n=ids.size();
        if (n<3 || (op.equals("clustimpute") && (k<2 || n<=k)) ||
                (op.equals("nbclust") && (k<4 || n<=k)) || (op.equals("gxeprs") && n<=columns.size()+2))
            throw new IOException("Check sample size and requested cluster range");
        manifest.put("rows",n);
        manifest.put("missing_cells",missing);
        manifest.put("variables",columns);
        manifest.put("seed",seed);
        if (op.equals("clustimpute") || op.equals("gxeprs")) manifest.put("iterations",count);
        if (op.equals("clustimpute") || op.equals("nbclust")) manifest.put("cluster_limit",k);
        Path r=Path.of(opts.getOrDefault("rscript","")).toAbsolutePath().normalize();
        String action="Install "+dep+" and dependencies if permitted and supply --rscript FILE. See docs/trait-evidence.md";
        if (!Files.isRegularFile(r) || !Files.isExecutable(r)) throw new VariantScoreAnalysis.Unavailable(action);
        try (var in=StudyEvidenceR.class.getResourceAsStream("/org/jlinalg/evidence/original.R")) {
            if (in==null) throw new IOException("Rebuild the JAR with the original R analysis resource");
            Files.copy(in,tmp.resolve("original.R"));
        }
        Path log=dir.resolve("runtime.log");
        int status=process(List.of(r.toString(),"--vanilla","original.R",op,""+seed,""+count,""+k,family),log,tmp,timeout);
        if (status==3) throw new VariantScoreAnalysis.Unavailable(action);
        if (status!=0 || !Files.isRegularFile(tmp.resolve("runtime.txt")))
            throw new IOException(dep+" failed. Verify matrix values and model settings. "+diagnostic(log));
        var receipt=Files.readAllLines(tmp.resolve("runtime.txt"));
        if (receipt.size()!=4 || !receipt.get(0).equals(op) || !dep.equals(receipt.get(2)+" "+receipt.get(3)))
            throw new IOException("Incorrect package or version. "+action);
        manifest.put("runtime",receipt.get(1));
        manifest.put("package",dep);
        var tables=new ArrayList<>(List.of("results.tsv"));
        switch (op) {
            case "mclust" -> tables.add("assignments.tsv");
            case "clustimpute" -> tables.addAll(List.of("imputed.tsv","centroids.tsv"));
            case "nbclust" -> tables.add("indices.tsv");
            case "factoextra" -> tables.addAll(List.of("variables.tsv","variance.tsv"));
            case "gxeprs" -> warnings.add("The permutation P value uses strict comparison without a +1 correction. Zero is possible.");
            default -> throw new IOException("Unknown package operation");
        }
        for (String name:tables) {
            Path file=tmp.resolve(name);
            if (!Files.isRegularFile(file) || Files.size(file)==0)
                throw new IOException("Incomplete "+dep+" output. "+diagnostic(log));
            Files.move(file,dir.resolve(name));
        }
        if (Files.exists(tmp.resolve("warnings.txt"))) warnings.addAll(Files.readAllLines(tmp.resolve("warnings.txt")));
        FollowupSupport.removeTree(tmp);
    }
}
