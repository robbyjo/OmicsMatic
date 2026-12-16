/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R045. Channel-level mixed models for a prepared human cell-type contrast. */
final class NebulaCli {
    private NebulaCli() {}

    private static final String HELP = """
            nebula prepare|fit --counts genes.tsv --cells cells.tsv --condition PTSD|MDD
              [--ratio 0.8] --out NEW [fit requires --rscript EXE, optional --timeout 3600]
              Supply one cell type, protein-coding counts and matching metadata sorted by Channel.
              prepare applies detection and sample filters and computes offsets in Java.
              fit additionally runs nebula 1.5.3 in R and reports BH-adjusted contrasts vs CON.
              SKIP3. Restore inputs or install the pinned R package. FAIL2. Check data and model.
              Retry with fresh output. See docs/literature/nebula.md for exact columns and limits.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            boolean fit = op.equals("fit");
            if (!fit && !op.equals("prepare")) throw new IllegalArgumentException("Choose prepare or fit");
            var keys = new HashSet<>(Set.of("counts","cells","condition","ratio","out"));
            if (fit) keys.addAll(List.of("rscript","timeout"));
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("nebula",op,opts,out,err,(dir,m,w) -> {
                String contrast = FollowupSupport.required(opts,"condition");
                if (!Set.of("PTSD","MDD").contains(contrast)) throw new IOException("Use PTSD or MDD against CON");
                double ratio = number(opts.getOrDefault("ratio","0.8"),"ratio");
                if (ratio < 0 || ratio > 1) throw new IOException("Choose an offset ratio from 0 to 1");
                Pin counts = input(opts,"counts"), cells = input(opts,"cells");
                m.put("condition",contrast);
                m.put("ratio",ratio);
                m.put("counts_sha256",counts.sha256());
                m.put("cells_sha256",cells.sha256());
                var design = prepareCells(cells.path(),contrast,ratio,dir,m);
                var genes = prepareCounts(counts.path(),design,dir,m);
                if (fit) analyze(dir,opts,contrast,genes,m,w);
                counts.check();
                cells.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See nebula --help.");
            return 2;
        }
    }

    private record Cell(String key, String channel, double age, String sex, String race, double pmi,
                        double rin, String condition, double offset) {}
    private record Design(List<Cell> cells, int[] index, String contrast, int controls, int cases) {}

    private static String label(String value) throws IOException {
        if (value.isBlank() || value.equals("NA") || value.matches("(?s).*[\\p{Cntrl}\"].*"))
            throw new IOException("Use nonmissing, single-line labels without double quotes");
        return value;
    }

    private static Design prepareCells(Path file, String contrast, double ratio, Path dir,
                                       Map<String,Object> m) throws IOException {
        var cells = new ArrayList<Cell>();
        var barcodes = new HashSet<String>();
        var sizes = new LinkedHashMap<String,Integer>();
        int controls = 0;
        Cell last = null;
        try (var t = open(file,"barcodekey","Channel","AgeDeath","Sex","Race","PMI","RIN",
                          "Condition","nCount_RNA","nFeature_RNA")) {
            for (var r : t) {
                String key = label(field(r,"barcodekey")), channel = label(field(r,"Channel"));
                if (!barcodes.add(key)) throw new IOException("Duplicate barcodekey at row " + r.getRecordNumber());
                String condition = field(r,"Condition");
                if (condition.equals("CON")) controls++;
                else if (!condition.equals(contrast)) throw new IOException("Include only CON and " + contrast);
                int depth = positive(field(r,"nCount_RNA"),"nCount_RNA");
                int detected = positive(field(r,"nFeature_RNA"),"nFeature_RNA");
                if (detected > depth) throw new IOException("nFeature_RNA cannot exceed nCount_RNA");
                Cell c = new Cell(key,channel,number(field(r,"AgeDeath"),"AgeDeath"),label(field(r,"Sex")),
                        label(field(r,"Race")),number(field(r,"PMI"),"PMI"),number(field(r,"RIN"),"RIN"),
                        condition,ratio*depth+(1-ratio)*detected);
                if (last != null && last.channel.compareTo(channel) > 0)
                    throw new IOException("Sort cell rows and matching count columns by Channel as text");
                if (last != null && last.channel.equals(channel) && (!last.condition.equals(condition)
                        || last.age != c.age || last.pmi != c.pmi || last.rin != c.rin
                        || !last.sex.equals(c.sex) || !last.race.equals(c.race)))
                    throw new IOException("Inconsistent subject covariates within Channel " + channel);
                cells.add(c);
                sizes.merge(channel,1,Integer::sum);
                last = c;
            }
        }
        int[] index = new int[cells.size()];
        int kept = 0, keptControls = 0;
        try (var out = output(dir,"cells.tsv","barcodekey","Channel","AgeDeath","Sex","Race","PMI","RIN","Condition","offset");
             var coverage = output(dir,"channels.tsv","Channel","n_cells","retained")) {
            for (var e : sizes.entrySet()) coverage.printRecord(e.getKey(),e.getValue(),e.getValue() >= 30);
            for (int i=0; i<cells.size(); i++) {
                Cell c = cells.get(i);
                if (sizes.get(c.channel) < 30) continue;
                index[i] = ++kept;
                if (c.condition.equals("CON")) keptControls++;
                out.printRecord(c.key,c.channel,c.age,c.sex,c.race,c.pmi,c.rin,c.condition,c.offset);
            }
        }
        if (keptControls == 0 || kept == keptControls)
            throw new IOException("Both groups need retained Channels with at least 30 cells each");
        m.put("cells",cells.size());
        m.put("retained_cells",kept);
        return new Design(cells,index,contrast,controls,cells.size()-controls);
    }

    private static List<String> prepareCounts(Path file, Design design, Path dir, Map<String,Object> m)
            throws IOException {
        var seen = new HashSet<String>();
        var genes = new ArrayList<String>();
        int[] values = new int[design.cells.size()];
        try (var t = open(file,"gene");
             var report = output(dir,"detection.tsv","gene","CON",design.contrast,"retained");
             var nonzero = output(dir,"counts.tsv","gene_index","cell_index","count")) {
            var header = t.getHeaderNames();
            if (header.size() != values.length + 1 || !header.get(0).equals("gene"))
                throw new IOException("Supply gene followed by one column per barcodekey");
            for (int i=0; i<values.length; i++)
                if (!header.get(i+1).equals(design.cells.get(i).key))
                    throw new IOException("Match the exact order of count columns to barcodekey");
            for (var r : t) {
                String gene = label(field(r,"gene"));
                if (!seen.add(gene)) throw new IOException("Duplicate gene " + gene);
                int con = 0, cases = 0;
                for (int i=0; i<values.length; i++) {
                    String value = r.get(i+1);
                    if (value.equals("0")) values[i] = 0;
                    else {
                        values[i] = positive(value,"count for " + gene);
                        if (design.cells.get(i).condition.equals("CON")) con++;
                        else cases++;
                    }
                }
                // Detection is measured before dropping small channels, as in NEBULA_DEG.R.
                boolean keep = con >= design.controls/5 || cases >= design.cases/5;
                report.printRecord(gene,con,cases,keep);
                if (!keep) continue;
                genes.add(gene);
                for (int i=0; i<values.length; i++)
                    if (values[i] > 0 && design.index[i] != 0)
                        nonzero.printRecord(genes.size(),design.index[i],values[i]);
            }
        }
        if (genes.isEmpty()) throw new IOException("No genes passed the group detection thresholds");
        m.put("genes",seen.size());
        m.put("retained_genes",genes.size());
        return genes;
    }

    private static final String RUN = """
            options(warn=1)
            if (!requireNamespace("nebula", quietly=TRUE) ||
                as.character(packageVersion("nebula")) != "1.5.3") quit(status=3)
            suppressPackageStartupMessages(library(Matrix))
            invisible(Sys.setlocale("LC_COLLATE", "C"))
            contrast <- commandArgs(trailingOnly=TRUE)[1]
            read <- function(file, types) read.delim(file, colClasses=types, na.strings=NULL,
                                 check.names=FALSE, quote='"', comment.char="")
            cells <- read("cells.tsv", c("character","character","numeric","character",
                                         "character","numeric","numeric","character","numeric"))
            detection <- read("detection.tsv", c("character","integer","integer","character"))
            genes <- detection$gene[detection$retained=="true"]
            x <- read("counts.tsv", "integer")
            counts <- sparseMatrix(i=x$gene_index, j=x$cell_index, x=as.double(x$count),
                         dims=c(length(genes),nrow(cells)), dimnames=list(genes,cells$barcodekey))
            cells$Condition <- factor(cells$Condition, levels=c("CON",contrast))
            cells$Sex <- factor(cells$Sex)
            cells$Race <- factor(cells$Race)
            design <- model.matrix(~AgeDeath+Sex+Race+PMI+RIN+Condition, data=cells)
            if (qr(design)$rank < ncol(design)) stop("Use a full-rank subject design")
            set.seed(45)
            model <- nebula::nebula(counts, cells$Channel, pred=design, offset=cells$offset,
                         model="NBGMM", kappa=800, cutoff_cell=20, ncore=1)
            result <- model$summary
            if (!nrow(result) || !identical(result$gene, genes[result$gene_id]))
              stop("Check filtered gene identifiers and retained expression")
            result$padj <- p.adjust(result[[paste0("p_Condition",contrast)]], method="BH")
            effect <- result[[paste0("logFC_Condition",contrast)]]
            result$significant <- result$padj < 0.1 & abs(effect) > log2(1.2)
            result <- cbind(result, model$overdispersion, convergence=model$convergence,
                            algorithm=model$algorithm)
            write.table(result,"results.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
            writeLines(capture.output(sessionInfo()),"versions.txt")
            """;

    private static void analyze(Path dir, Map<String,String> opts, String contrast, List<String> genes,
                                Map<String,Object> m, List<String> warnings) throws Exception {
        String exe = FollowupSupport.executable(FollowupSupport.required(opts,"rscript"));
        int seconds = FollowupSupport.integer(opts,"timeout",3600,1,604800);
        Path script = Files.writeString(dir.resolve("fit.R"),RUN);
        Path log = dir.resolve("provider.log");
        int status = process(List.of(exe,"--vanilla",script.toString(),contrast),log,dir,seconds);
        if (status == 3) throw new VariantScoreAnalysis.Unavailable(
                "Install nebula 1.5.3 with its dependencies and set R_LIBS_USER for this Rscript");
        if (status != 0) throw new IOException("Nebula exited " + status + ". " + diagnostic(log));
        Path results = dir.resolve("results.tsv");
        if (!Files.isRegularFile(results) || !Files.isRegularFile(dir.resolve("versions.txt")))
            throw new IOException("Rscript did not produce the expected Nebula results and versions");
        String p = "p_Condition" + contrast;
        var reported = new HashSet<Integer>();
        int issues = 0;
        try (var t = open(results,"gene","gene_id","logFC_Condition"+contrast,"se_Condition"+contrast,
                          p,"padj","significant","Subject","Cell","convergence","algorithm")) {
            for (var r : t) {
                int id = positive(field(r,"gene_id"),"gene_id");
                if (id > genes.size() || !genes.get(id-1).equals(field(r,"gene")) || !reported.add(id))
                    throw new IOException("Unexpected gene identifier in Nebula results");
                boolean issue = false;
                for (String key : List.of(p,"padj","logFC_Condition"+contrast,"se_Condition"+contrast,"convergence")) {
                    String raw = field(r,key);
                    if (Set.of("NA","NaN","Inf","-Inf").contains(raw)) { issue = true; continue; }
                    double value = number(raw,key);
                    if ((key.equals(p) || key.equals("padj")) && (value < 0 || value > 1))
                        throw new IOException("Out-of-range " + key);
                    if (key.equals("convergence") && value <= -20) issue = true;
                }
                if (issue) issues++;
            }
        }
        if (reported.isEmpty()) throw new IOException("Nebula returned no model results");
        if (reported.size() < genes.size()) warnings.add("Nebula omitted " + (genes.size()-reported.size())
                + " retained genes. Compare detection.tsv with results.tsv and inspect provider.log.");
        if (issues > 0) warnings.add("Review " + issues
                + " genes with missing estimates or potential convergence failures before interpreting results.tsv.");
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(line -> line.contains("Warning")))
                warnings.add("Review the R warnings in provider.log before interpreting results.tsv.");
        }
        m.put("nebula_version","1.5.3");
        m.put("model","NBGMM");
        m.put("reported_genes",reported.size());
    }
}
