/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Scaled, allele-oriented effect heatmap for R034. */
final class LipidHeatmapCli {
    private LipidHeatmapCli() {}
    private static final String HELP = """
            lipid-heatmap profiles --input BETAS.tsv [--regions REGIONS.tsv] --out NEW
              Native Pearson comparison across at least three complete traits including ApoB.
              Optional SNP and region columns identify pairs in the same region with signed r > 0.5.
              Add priority (positive, smallest first) only to request representative selection.
              Review profiles.tsv and WARNINGS.md. No R installation needed for profiles.
            lipid-heatmap cluster --input BETAS.tsv --rscript EXE [--timeout 300] --out NEW
              Give a complete wide table of at least two distinct SNPs with SNP in column one,
              ApoB and other trait betas. Align all effects per SNP to the same allele first.
              Supply the selected loci. Use R with gplots for heatmap.2 and row clustering.
              SKIP3. Restore files or install gplots. FAIL2. Check IDs, ApoB signs and missing data.
              See docs/literature/lipid-heatmap.md. Retry with new output.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args[0].equals("profiles")) {
                var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), Set.of("input","regions","out"));
                return VariantScoreAnalysis.execute("lipid-heatmap","profiles",opts,out,err,(dir,m,w) ->
                        LipidProfiles.run(opts,dir,m,w));
            }
            if (!args[0].equals("cluster")) throw new IllegalArgumentException("Choose cluster or profiles");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out","rscript","timeout"));
            return VariantScoreAnalysis.execute("lipid-heatmap","cluster",opts,out,err,(dir,m,w) -> {
                Pin file = input(opts,"input");
                m.put("input_sha256",file.sha256());
                Set<String> ids = scale(file.path(),dir,m,null);
                file.check();
                String exe = FollowupSupport.executable(FollowupSupport.required(opts,"rscript"));
                Path log = dir.resolve("provider.log");
                Path script = Files.writeString(dir.resolve("heatmap.R"),HEATMAP);
                int code = process(List.of(exe,"--vanilla",script.toString()),log,dir,
                        FollowupSupport.integer(opts,"timeout",300,1,604800));
                if (code==3) throw new VariantScoreAnalysis.Unavailable("Install gplots in the selected R library");
                if (code!=0) throw new IOException("heatmap.2 exited " + code + ". " + diagnostic(log));
                for (String product : List.of("row-order.tsv", "heatmap.pdf", "versions.txt"))
                    if (!Files.isRegularFile(dir.resolve(product)))
                        throw new IOException("Incomplete heatmap.2 results. Missing " + product);
                try (var order = open(dir.resolve("row-order.tsv"),"index","SNP")) {
                    int index = 0;
                    for (var row : order) {
                        if (!ids.remove(field(row,"SNP")) || ++index!=positive(field(row,"index"),"index"))
                            throw new IOException("Invalid row permutation from heatmap.2");
                    }
                }
                if (!ids.isEmpty() || Files.size(dir.resolve("heatmap.pdf"))<500 ||
                        Files.size(dir.resolve("versions.txt"))==0) throw new IOException("Incomplete heatmap.2 results");
                if (Files.size(log)>0) w.add("Review provider.log for R rendering warnings.");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See lipid-heatmap --help.");
            return 2;
        }
    }

    static String identifier(String value, String kind) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.equals("NA")
                || value.indexOf('\uFFFD') >= 0 || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply a nonmissing " + kind + " without padding or control characters");
        return value;
    }

    static BigDecimal decimal(String value) {
        var number = new BigDecimal(value);
        return number.signum() == 0 ? BigDecimal.ZERO : number;
    }

    static Set<String> scale(Path file, Path dir, Map<String,Object> m, LipidProfiles profiles) throws Exception {
        Set<String> ids = new HashSet<>();
        int flips = 0;
        try (var table = open(file,"SNP","ApoB")) {
            List<String> cols = table.getHeaderNames();
            if (!"SNP".equals(cols.get(0)) || cols.size()<3) throw new IOException("Start with SNP and supply at least two traits");
            for (String name : cols) identifier(name, "trait");
            if (profiles != null) profiles.header(cols);
            try (var scaled = output(dir,"scaled.tsv",cols.toArray(String[]::new));
                 var peaks = output(dir,"maxima.tsv","SNP","trait","absolute_max","flipped")) {
                for (var row : table) {
                    String snp = identifier(field(row,"SNP"), "SNP");
                    if (!ids.add(snp)) throw new IOException("Duplicate SNP " + snp);
                    double sign = Math.signum(number(field(row,"ApoB"),"ApoB"));
                    if (sign==0) throw new IOException("ApoB cannot orient " + snp + " with zero effect");
                    if (sign<0) flips++;
                    double max = 0;
                    double[] values = new double[cols.size()];
                    for (int i=1; i<values.length; i++) {
                        String token = field(row,cols.get(i));
                        values[i] = sign * number(token,cols.get(i));
                        if (values[i] == 0 && decimal(token).signum() != 0)
                            throw new IOException("Effect underflow for " + snp + " in " + cols.get(i));
                        max = Math.max(max,Math.abs(values[i]));
                    }
                    Object[] result = new Object[cols.size()];
                    result[0] = snp;
                    for (int i=1; i<values.length; i++) {
                        double scaledEffect = values[i]/max;
                        if (scaledEffect == 0 && values[i] != 0)
                            throw new IOException("Scaling underflow for " + snp + " in " + cols.get(i));
                        result[i] = scaledEffect;
                        if (Math.abs(values[i])==max) peaks.printRecord(snp,cols.get(i),max,sign<0);
                    }
                    if (profiles != null) profiles.add(row, sign);
                    scaled.printRecord(result);
                }
            }
            m.put("traits",cols.size()-1);
        }
        if (ids.size()<2) throw new IOException("Supply at least two SNPs");
        m.put("snps",ids.size());
        m.put("flipped",flips);
        return ids;
    }

    private static final String HEATMAP = """
            if (!requireNamespace("gplots",quietly=TRUE)) quit(status=3)
            writeLines(c(R.version.string,paste("gplots",packageVersion("gplots"))),"versions.txt")
            dat <- read.delim("scaled.tsv",check.names=FALSE,colClasses="character",na.strings=NULL)
            x <- as.matrix(dat[,-1,drop=FALSE])
            storage.mode(x) <- "double"
            rownames(x) <- dat[[1]]
            stopifnot(all(is.finite(x)))
            cols <- colorRampPalette(c("#2166AC","white","#B2182B"))(100)
            pdf("heatmap.pdf",width=max(8,ncol(x)*.45+4),height=max(7,nrow(x)*.16+3))
            fit <- gplots::heatmap.2(x,Rowv=TRUE,Colv=FALSE,dendrogram="row",scale="none",
              trace="none",density.info="none",breaks=seq(-1,1,length.out=101),col=cols,
              cellnote=ifelse(abs(x)==1,"*",""),notecol="black",margins=c(9,11))
            invisible(dev.off())
            write.table(data.frame(index=seq_len(nrow(x)),SNP=rownames(x)[fit$rowInd]),
                        "row-order.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
            """;
}
