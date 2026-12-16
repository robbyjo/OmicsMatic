/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Three plotting cells in R046, using the paper's upstream providers. */
final class GutPlotsCli {
    private GutPlotsCli() {}
    private static final String HELP = """
            gut-plots variance --input VAR.tsv --python EXE [--seed 42] --out NEW
              cell_type sampleID overall. Supply sample counts and mean variance fractions.
            gut-plots correlations --input CORR.tsv --rscript EXE [--seed 42] --out NEW
              gene x corr highlight. Use yes/no and the ordered x positions from the notebook.
            gut-plots deg --input DEA.tsv --pairs PAIRS.tsv --python EXE --out NEW
              gene cell_type type padj log2FoldChange. Use the PSBULK file key for type.
              Supply source and target in PAIRS. Significance requires padj <= .05 and |LFC| > .5.
              Use --timeout SECONDS if needed. SKIP3. Restore inputs and install the named provider.
              FAIL2. Check fields, ranges and runtime. Retry in a new directory.
              See docs/literature/gut-plots.md for examples and plot-specific dependencies.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode = args[0];
            Set<String> keys = switch(mode) {
                case "correlations" -> Set.of("rscript","seed");
                case "deg" -> Set.of("pairs","python");
                case "variance" -> Set.of("python","seed");
                default -> throw new IllegalArgumentException("Choose variance, correlations or deg");
            };
            var allowed = new HashSet<>(List.of("input","out","timeout"));
            allowed.addAll(keys);
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("gut-plots",mode,opts,out,err,(dir,m,w) -> {
                Pin file = input(opts,"input");
                m.put("input_sha256",file.sha256());
                switch (mode) {
                    case "deg" -> {
                        Pin pairs = input(opts,"pairs");
                        m.put("pairs_sha256",pairs.sha256());
                        deg(file.path(),pairs.path(),dir,m,w);
                        pairs.check();
                    }
                    case "correlations" -> scatter(file.path(),dir,m,false);
                    case "variance" -> scatter(file.path(),dir,m,true);
                }
                file.check();
                render(mode,opts,dir,m,w);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gut-plots --help.");
            return 2;
        }
    }

    private static void scatter(Path in, Path dir, Map<String,Object> m, boolean variance) throws Exception {
        String[] keys = variance ? new String[]{"cell_type","sampleID","overall"}
                                 : new String[]{"gene","x","corr","highlight"};
        Set<String> names = new HashSet<>();
        int labels = 0;
        double max = 0;
        try (var values = open(in,keys); var table = output(dir,"points.tsv","name","x","y","highlight")) {
            for (var row : values) {
                String name = field(row,keys[0]);
                if (!names.add(name)) throw new IOException("Duplicate label " + name);
                int x = positive(field(row,keys[1]),keys[1]);
                double y = number(field(row,keys[2]),keys[2]);
                if (Math.abs(y)>1 || (variance && y<0)) throw new IOException("Check range of " + keys[2]);
                String flag = variance ? (x<400 && y>0 ? "yes" : "no") : field(row,"highlight");
                if (!Set.of("yes","no").contains(flag)) throw new IOException("Use yes or no for highlight");
                if (flag.equals("yes")) labels++;
                table.printRecord(name,x,y,flag);
                max = Math.max(y,max);
            }
        }
        if (names.isEmpty() || (variance && max==0)) throw new IOException("Supply plottable observations");
        m.put("points",names.size());
        m.put("labels_requested",labels);
    }

    private record Contrast(String cell, String type) {
        String name() { return cell + " (" + type + ")"; }
    }

    private static void deg(Path in, Path pairs, Path dir, Map<String,Object> m, List<String> warnings) throws Exception {
        var targets = new HashSet<String>();
        try (var values = open(pairs,"source","target")) {
            for (var row : values) {
                targets.add(field(row,"source"));
                targets.add(field(row,"target"));
            }
        }
        Map<Contrast,Integer> counts = new LinkedHashMap<>();
        int missing = 0, total = 0;
        try (var values = open(in,"gene","cell_type","type","padj","log2FoldChange")) {
            for (var row : values) {
                total++;
                field(row,"gene");
                var contrast = new Contrast(field(row,"cell_type"),field(row,"type").equals("All_celltypes") ? "SI" : "EXT");
                String p = field(row,"padj"), l = field(row,"log2FoldChange");
                if (p.equals("NA") || l.equals("NA")) { missing++; continue; }
                double adj = number(p,"padj"), change = number(l,"log2FoldChange");
                if (adj<0 || adj>1) throw new IOException("Check padj at row " + total);
                if (adj<=0.05 && Math.abs(change)>0.5) counts.merge(contrast,1,Integer::sum);
            }
        }
        if (counts.isEmpty()) throw new IOException("No significant rows to plot. Check padj and log2FoldChange.");
        if (missing>0) warnings.add("Excluded " + missing + " rows with NA statistics. Check the input contrasts.");
        try (var table = output(dir,"counts.tsv","contrast","cell_type","count","log10_count","target_in_ccc")) {
            var sorted = new ArrayList<>(counts.keySet());
            sorted.sort(Comparator.comparingInt((Contrast x) -> counts.get(x)).reversed().thenComparing(Contrast::name));
            for (Contrast key : sorted) {
                int n = counts.get(key);
                table.printRecord(key.name(),key.cell(),n,Math.log10(n),targets.contains(key.cell()));
            }
        }
        m.put("input_rows",total);
        m.put("contrasts",counts.size());
        m.put("missing_rows",missing);
    }

    private static void render(String mode, Map<String,String> opts, Path dir, Map<String,Object> m,
                               List<String> warnings) throws Exception {
        boolean r = mode.equals("correlations");
        String exe = FollowupSupport.executable(FollowupSupport.required(opts,r ? "rscript" : "python"));
        int seed = FollowupSupport.integer(opts,"seed",42,0,Integer.MAX_VALUE-1);
        m.put("seed",seed);
        Path log = dir.resolve("provider.log");
        Path script = Files.writeString(dir.resolve(r ? "plot.R" : "plot.py"),r ? REPEL : PLOT);
        int code = process(List.of(exe,r ? "--vanilla" : "-B",script.toString(),mode,Integer.toString(seed)),
                log,dir,FollowupSupport.integer(opts,"timeout",300,1,604800));
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install " + switch (mode) {
            case "correlations" -> "ggplot2 and ggrepel in the selected R library";
            case "variance" -> "numpy, matplotlib and adjustText in the selected Python";
            default -> "numpy, matplotlib, pandas and plotnine in the selected Python";
        });
        if (code!=0) throw new IOException("Plot provider exited " + code + ". " + diagnostic(log));
        Path pdf = dir.resolve("plot.pdf");
        try (var in = Files.newInputStream(pdf)) {
            if (!Arrays.equals(in.readNBytes(5),"%PDF-".getBytes(java.nio.charset.StandardCharsets.US_ASCII))
                    || Files.size(pdf)<500 || Files.size(dir.resolve("versions.txt"))==0)
                throw new IOException("Check the provider. Missing or invalid figure or versions.");
        }
        if (mode.equals("variance") && Files.size(dir.resolve("positions.tsv"))==0)
            throw new IOException("Check adjustText label output");
        if (Files.size(log)>0) warnings.add("Review provider.log for rendering messages and possible omitted labels.");
    }

    private static final String REPEL = """
            args <- commandArgs(TRUE)
            pkgs <- c("ggrepel","ggplot2")
            for (pkg in pkgs) if (!requireNamespace(pkg,quietly=TRUE)) quit(status=3)
            library(ggplot2)
            library(ggrepel)
            writeLines(c(R.version.string,sapply(pkgs,function(p) paste(p,packageVersion(p)))),"versions.txt")
            set.seed(as.integer(args[2]))
            ll <- read.delim("points.tsv",colClasses=c("character","integer","numeric","character"),na.strings=NULL)
            names(ll) <- c("gene","x","corr","highlight")
            p <- ggplot(ll[order(ll$highlight),],aes(x=x,y=corr,color=highlight,size=highlight,shape=highlight)) +
              geom_point() + scale_color_manual(values=c(no="grey50",yes="black")) +
              scale_size_manual(values=c(no=2,yes=4)) + scale_shape_manual(values=c(no=1,yes=20)) +
              geom_text_repel(data=subset(ll,highlight=="yes"),aes(x=x,y=corr,label=gene),
                box.padding=.5,nudge_x=.2,nudge_y=.2,segment.curvature=-.1,segment.ncp=3,
                segment.angle=10,direction="x",hjust="right",force=5,point.padding=1) + theme_bw()
            ggsave("plot.pdf",plot=p,width=6.2,height=6)
            """;

    private static final String PLOT = """
            import csv, sys
            from importlib.metadata import version
            mode, seed = sys.argv[1:]
            variance = mode == "variance"
            try:
                import numpy as np, matplotlib
                matplotlib.use("Agg")
                import matplotlib.pyplot as plt
                if variance:
                    from adjustText import adjust_text
                    packages = ["adjustText"]
                else:
                    import pandas as pd, plotnine as p9
                    packages = ["pandas","plotnine"]
            except ImportError as e:
                print(e, file=sys.stderr)
                sys.exit(3)
            with open("versions.txt","w",encoding="utf8") as f:
                print(sys.version,file=f)
                for p in packages + ["matplotlib","numpy"]:
                    print(p,version(p),file=f)
            np.random.seed(int(seed))
            if variance:
                with open("points.tsv",encoding="utf8",newline="") as f:
                    rows = list(csv.DictReader(f,delimiter="\\t"))
                x = [int(r["x"]) for r in rows]
                y = [float(r["y"]) for r in rows]
                with plt.rc_context({"figure.figsize":(5,5),"xtick.labelsize":10,"ytick.labelsize":10,
                        "axes.labelsize":10,"font.size":10,"axes.spines.right":False,"axes.spines.top":False}):
                    fig, ax = plt.subplots()
                    ax.scatter(x,y)
                    ax.set_ylim((0,1.1*max(y)))
                    texts = [ax.text(x[i],y[i],r["name"]) for i,r in enumerate(rows) if r["highlight"]=="yes"]
                    if texts:
                        adjust_text(texts)
                    ax.set_xlabel("n samples")
                    ax.set_ylabel("Fraction of variance explained")
                    ax.set_title("Celltype mean variance explained per covariate\\nvs. n samples in celltype")
                    with open("positions.tsv","w",newline="",encoding="utf8") as f:
                        t = csv.writer(f,delimiter="\\t")
                        t.writerow(["name","label_x","label_y"])
                        for label in texts:
                            t.writerow([label.get_text(),*label.get_position()])
                    fig.savefig("plot.pdf")
            else:
                d = pd.read_csv("counts.tsv",sep="\\t",keep_default_na=False)
                plot = (p9.ggplot(d,p9.aes(x="contrast",y="log10_count"))
                        + p9.geom_bar(p9.aes(fill="target_in_ccc"),stat="identity")
                        + p9.coord_flip() + p9.theme_bw()
                        + p9.theme(axis_text_x=p9.element_text(angle=90,hjust=1),figure_size=(6,7))
                        + p9.labs(x="Contrast",y="log10(DEGs)")
                        + p9.geom_hline(yintercept=np.log10(10),linetype="dashed",color="red"))
                plot.save("plot.pdf",verbose=False)
            """;
}
