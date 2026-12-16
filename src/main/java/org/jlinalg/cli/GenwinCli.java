/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;


/** GenWin 1.0 windows on a single ordered track of summary statistics. */
final class GenwinCli {
    private GenwinCli() {}
    private static final String HELP = """
            genwin fit --input TRACK.tsv --rscript EXE [--smoothness 100] [--method 3] [--timeout 600] --out NEW
            genwin summarize --input TRACK.tsv --breaks BREAKS.tsv --out NEW
              Track columns are position and score. Supply one ordered chromosome, with finite scores.
              Use position in the break table. Both modes accept --mean and --variance (positive).
              GenWin counts positions on an internal boundary in both neighboring windows.
              SKIP3. Restore inputs or install GenWin 1.0 and pspline in the selected R library.
              FAIL2. Check grid spacing, inflections and score variation. Retry with new output.
              See docs/literature/genwin.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            boolean fit = args[0].equals("fit");
            if (!fit && !args[0].equals("summarize")) throw new IllegalArgumentException("Choose fit or summarize");
            Set<String> allowed = new HashSet<>(List.of("input","out","mean","variance"));
            allowed.addAll(fit ? List.of("smoothness","rscript","method","timeout") : List.of("breaks"));
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("genwin",args[0],opts,out,err,(dir,m,w) -> {
                Pin track = input(opts,"input");
                m.put("input_sha256",track.sha256());
                var x = new ArrayList<Double>();
                var y = new ArrayList<Double>();
                try (var raw = open(track.path(),"position","score");
                     var clean = output(dir,"track.tsv","position","score")) {
                    for (var r : raw) {
                        double pos = number(field(r,"position"),"position");
                        double score = number(field(r,"score"),"score");
                        if (pos<0 || (!x.isEmpty() && pos<=x.get(x.size()-1)))
                            throw new IOException("Use nonnegative, strictly increasing coordinates on one chromosome");
                        x.add(pos);
                        y.add(score);
                        clean.printRecord(pos,score);
                    }
                }
                track.check();
                if (x.size()<2) throw new IOException("Supply at least two observations");
                double average = y.stream().mapToDouble(Double::doubleValue).average().orElseThrow();
                double variance = y.stream().mapToDouble(val -> (val-average)*(val-average)).sum()/(y.size()-1);
                double mu = FollowupSupport.number(opts,"mean",average);
                double s2 = FollowupSupport.number(opts,"variance",variance);
                if (!Double.isFinite(mu) || !Double.isFinite(s2) || s2<=0)
                    throw new IOException("Check mean and supply nonconstant scores or positive --variance");
                m.put("mean",mu);
                m.put("variance",s2);
                m.put("observations",x.size());
                Pin bp;
                if (fit) {
                    int step = FollowupSupport.integer(opts,"smoothness",100,1,Integer.MAX_VALUE);
                    int method = FollowupSupport.integer(opts,"method",3,3,4);
                    if (x.get(x.size()-1)/step>10000000)
                        throw new IOException("Increase --smoothness to use at most ten million grid intervals");
                    m.put("smoothness",step);
                    m.put("method",method);
                    String r = FollowupSupport.executable(FollowupSupport.required(opts,"rscript"));
                    Path log = dir.resolve("provider.log");
                    Path script = Files.writeString(dir.resolve("fit.R"),SCRIPT);
                    int rc = process(List.of(r,"--vanilla",script.toString(),Integer.toString(step),
                                    Integer.toString(method),Double.toString(mu),Double.toString(s2)),log,dir,
                            FollowupSupport.integer(opts,"timeout",600,1,604800));
                    if (rc==3) throw new VariantScoreAnalysis.Unavailable("Install GenWin 1.0 and pspline in R_LIBS_USER");
                    if (rc!=0) throw new IOException("GenWin failed. Check spline grid and inflections. " + diagnostic(log));
                    if (Files.size(dir.resolve("versions.txt"))==0 || Files.size(dir.resolve("provider.tsv"))==0)
                        throw new IOException("GenWin did not return complete results");
                    if (Files.size(dir.resolve("warnings.txt"))>0) w.add("Check warnings.txt for spline fit warnings.");
                    bp = Pin.read(dir.resolve("breaks.tsv"));
                } else bp = input(opts,"breaks");
                m.put("breaks_sha256",bp.sha256());
                var breaks = new ArrayList<Double>();
                try (var rows = open(bp.path(),"position")) {
                    for (var row : rows) {
                        double b = number(field(row,"position"),"position");
                        if (b<0 || (!breaks.isEmpty() && b<=breaks.get(breaks.size()-1)))
                            throw new IOException("Check for unordered or duplicate break positions");
                        breaks.add(b);
                    }
                }
                bp.check();
                if (breaks.size()<2) throw new IOException("GenWin 1.0 requires two or more inflections. Review the grid.");
                if (breaks.get(0)<x.get(0) || breaks.get(breaks.size()-1)>x.get(x.size()-1))
                    w.add("Grid inflections outside the track were preserved. Check terminal coordinates.");
                m.put("windows",breaks.size()+1);
                compute(dir,x,y,breaks,mu,s2,w);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See genwin --help.");
            return 2;
        }
    }

    private static void compute(Path dir, List<Double> x, List<Double> y, List<Double> bp, double mean,
                                double variance, List<String> warnings) throws Exception {
        int lo=0, hi=0, empty=0, shared=0;
        try (var table=output(dir,"windows.tsv","WindowStart","WindowStop","SNPcount","MeanY","Wstat")) {
            for (int i=0; i<=bp.size(); i++) {
                double start = i==0 ? x.get(0) : bp.get(i-1);
                double stop = i==bp.size() ? x.get(x.size()-1) : bp.get(i);
                while (lo<x.size() && x.get(lo)<start) lo++;
                if (i>0 && lo<x.size() && x.get(lo)==start) shared++;
                while (hi<x.size() && x.get(hi)<=stop) hi++;
                int n = hi-lo;
                if (n==0) {
                    empty++;
                    table.printRecord(start,stop,0,"NaN","NaN");
                } else {
                    double avg = y.subList(lo,hi).stream().mapToDouble(Double::doubleValue).average().orElseThrow();
                    double statistic = (avg-mean)/Math.sqrt(variance/n);
                    if (!Double.isFinite(statistic)) throw new IOException("Nonfinite score. Check input scale.");
                    table.printRecord(start,stop,n,avg,statistic);
                }
            }
        }
        if (empty>0) warnings.add("Preserved NaN in " + empty + " empty windows. Review the grid spacing.");
        if (shared>0) warnings.add("GenWin includes " + shared + " boundary observations twice. Do not sum window counts.");
    }

    private static final String SCRIPT = """
            if (!requireNamespace("GenWin",quietly=TRUE) || packageVersion("GenWin")!="1.0" ||
                !requireNamespace("pspline",quietly=TRUE)) quit(status=3)
            a <- commandArgs(TRUE)
            options(digits=17)
            v <- read.delim("track.tsv",colClasses="numeric")
            writeLines(c(R.version.string,paste("GenWin",packageVersion("GenWin")),
                         paste("pspline",packageVersion("pspline"))),"versions.txt")
            notes <- character()
            fit <- withCallingHandlers(GenWin::splineAnalyze(v$score,v$position,
              smoothness=as.integer(a[1]),method=as.integer(a[2]),mean=as.numeric(a[3]),s2=as.numeric(a[4])),
              warning=function(w) notes <<- c(notes,conditionMessage(w)))
            writeLines(notes,"warnings.txt")
            stopifnot(length(fit$breaks)>=2,all(is.finite(fit$breaks)),nrow(fit$windowData)==length(fit$breaks)+1)
            write.table(data.frame(position=fit$breaks),"breaks.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
            write.table(fit$windowData,"provider.tsv",sep="\\t",quote=FALSE,row.names=FALSE,na="NaN")
            """;
}
