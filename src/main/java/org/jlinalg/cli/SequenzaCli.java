/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.FollowupSupport.required;

/** Single-specimen, paired tumour-normal copy number. No patient classification. */
final class SequenzaCli {
    private SequenzaCli() {}

    private static final String HELP="""
            sequenza fit --segments input.tsv --version 3.0.0 --average-depth-ratio R --sex female|male --out NEW
            sequenza fit --segments input.tsv --version 2.1.2 --sex female|male --out NEW
            sequenza extract --seqz example.seqz.txt.gz --rscript PATH --assembly hg19 --sex female|male --out NEW
            sequenza her2 --input measurements.tsv --out NEW
            sequenza timing (--segments segments.tsv | --calls calls.tsv) --mutations variants.tsv --signatures weights.tsv --out NEW
              [--purity samples.tsv] [--centromeres bounds.tsv] [--hrd hrd.tsv]
            sequenza trajectory --input df_trajectory.tsv [--hrd hrd.tsv] --out NEW
            sequenza peaks --input df_amp.tsv [--signatures weights.tsv] [--descriptors peaks.tsv]
              [--centromeres bounds.tsv] --out NEW
            sequenza focal (--input df_focal.tsv | --segments calls.tsv --tiles tiles.tsv)
              [--cohort samples.tsv] [--centromeres bounds.tsv] --out NEW
            These P042 commands use existing research tables. See docs/literature/cna-timing.md.
            Java BAF grid, purity, ploidy and allele-specific calls from one specimen.
            extract requires bgzip plus .tbi and installed R Sequenza 3.0.0 with copynumber 1.38.0.
            Use the extracted average depth ratio for 3.0.0. Release 2.1.2 fixes the ratio at one.
            her2 checks processed research measurements from P042. Keep all sample data private.
            Inspect WARNINGS.md and analysis-status.json. See docs/literature/sequenza.md.
            SKIP3 restore prerequisites. FAIL2 check options and measurements. NO_RESULT review segments.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var opts=options(Arrays.copyOfRange(args,1,args.length),switch (mode) {
                case "fit" -> Set.of("out","version","average-depth-ratio","sex","segments");
                case "extract" -> Set.of("out","assembly","sex","seqz","rscript");
                case "timing" -> Set.of("out","segments","calls","mutations","purity","signatures","centromeres","hrd");
                case "trajectory" -> Set.of("out","input","hrd");
                case "peaks" -> Set.of("out","input","signatures","centromeres","descriptors");
                case "focal" -> Set.of("out","input","segments","tiles","centromeres","cohort");
                case "her2" -> Set.of("out","input");
                default -> throw new IllegalArgumentException("Unknown sequenza command");
            });
            return VariantScoreAnalysis.execute("sequenza",mode,Map.of("out",required(opts,"out")),out,err,
                    (dir,meta,warnings)->{
                meta.put("options",opts);
                switch (mode) {
                    case "timing" -> { SequenzaTiming.run(opts,dir,meta,warnings); return; }
                    case "trajectory" -> { SequenzaTrajectory.run(opts,dir,meta,warnings); return; }
                    case "peaks" -> { SequenzaPeaks.run(opts,dir,meta,warnings); return; }
                    case "focal" -> { SequenzaFocal.run(opts,dir,meta,warnings); return; }
                }
                if (mode.equals("her2")) {
                    Pin input=input(opts,"input");
                    meta.put("input_sha256",input.sha256());
                    SequenzaHer2.run(input.path(),dir,meta,warnings);
                    input.check();
                    return;
                }
                boolean female=switch (required(opts,"sex")) {
                    case "female" -> true;
                    case "male" -> false;
                    default -> throw new IOException("Specify the Sequenza sex-chromosome model female or male");
                };
                boolean extract=mode.equals("extract");
                String version=extract ? "3.0.0" : required(opts,"version");
                boolean legacy=version.equals("2.1.2");
                if (!legacy && !version.equals("3.0.0")) throw new IOException("Use 3.0.0 or 2.1.2");
                if (legacy && opts.containsKey("average-depth-ratio"))
                    throw new IOException("Omit --average-depth-ratio for 2.1.2");
                Pin segments;
                double average;
                if (extract) {
                    average=extract(opts,dir,meta,warnings);
                    segments=Pin.read(dir.resolve("segments.tsv"));
                } else {
                    average=legacy ? 1 : number(required(opts,"average-depth-ratio"),"average depth ratio");
                    segments=input(opts,"segments");
                }
                if (!(average>0)) throw new IOException("Supply a positive Sequenza average depth ratio");
                meta.put("segments_sha256",segments.sha256());
                meta.put("average_depth_ratio",average);
                meta.put("model_version",version);
                warnings.add("Research only. Check the sex model, assembly and alternative posterior peaks. "
                        +"CancerVision, LOHHLA and clinical interpretation are skipped.");
                if (legacy && !female) warnings.add("2.1.2 sex chromosome calls are withheld. Use autosomal calls only.");
                new SequenzaModel(legacy,female,average).run(read(segments),dir,meta,warnings);
                segments.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check sequenza --help and use a fresh directory.");
            return 2;
        }
    }

    private static double optional(CSVRecord row,String key) throws IOException {
        String value=field(row,key);
        if (value.equals("NA")) return Double.NaN;
        double x=number(value,key);
        if (x<0) throw new IOException("Negative "+key);
        return x;
    }

    private static List<SequenzaModel.Segment> read(Pin input) throws IOException {
        var rows=new ArrayList<SequenzaModel.Segment>();
        Map<String,Long> last=new HashMap<>();
        try (var data=open(input.path(),"chromosome","start.pos","end.pos","Bf","N.BAF","sd.BAF",
                           "depth.ratio","N.ratio","sd.ratio")) {
            for (var r:data) {
                String chr=field(r,"chromosome");
                long start=Long.parseLong(field(r,"start.pos")),end=Long.parseLong(field(r,"end.pos"));
                if (!chr.matches("[1-9]|1[0-9]|2[0-2]|X|Y") || start<1 || end<=start
                        || start<=last.getOrDefault(chr,0L))
                    throw new IOException("Use ordered, non-overlapping intervals on chromosomes 1-22, X, Y at row "
                            +r.getRecordNumber());
                last.put(chr,end);
                double baf=optional(r,"Bf"),ratio=number(field(r,"depth.ratio"),"depth.ratio");
                int nb=Integer.parseInt(field(r,"N.BAF")),nr=positive(field(r,"N.ratio"),"N.ratio");
                if (baf>.5 || ratio<=0 || nb<0)
                    throw new IOException("Check Bf, depth.ratio and N.BAF at row "+r.getRecordNumber());
                rows.add(new SequenzaModel.Segment(chr,start,end,baf,nb,optional(r,"sd.BAF"),ratio,nr,
                                                    optional(r,"sd.ratio")));
            }
        }
        return rows;
    }

    // The documented gc.stats input bypasses the obsolete iotools parallel argument.
    private static final String EXTRACT="""
            options(warn=1, mc.cores=1L)
            if (!requireNamespace("sequenza",quietly=TRUE) ||
                packageVersion("sequenza")!="3.0.0" ||
                !requireNamespace("copynumber",quietly=TRUE) ||
                packageVersion("copynumber")!="1.38.0") quit(status=3)
            input <- commandArgs(TRUE)[1]
            tab <- sequenza::read.seqz(input)
            if (!nrow(tab) || anyNA(tab[,c("chromosome","GC.percent","depth.normal","depth.tumor","position")]) ||
                anyDuplicated(rle(tab$chromosome)$values) ||
                !all(tab$chromosome %in% c(as.character(1:22),"X","Y")) ||
                any(vapply(split(tab$position,tab$chromosome), is.unsorted, logical(1), strictly=FALSE)))
                stop("Check the chromosome order, positions and GC and depth columns")
            duplicates <- sum(vapply(split(tab$position,tab$chromosome),function(z) sum(duplicated(z)),integer(1)))
            writeLines(as.character(duplicates),"repeated-positions.txt")
            raw <- c(list(unique=unique(tab$chromosome), lines=table(tab$chromosome)),
                     sequenza:::depths_gc(tab$depth.normal,tab$depth.tumor,tab$GC.percent))
            gc <- sequenza:::unfold_gc(do.call(rbind,list(raw)),stats=TRUE)
            rm(tab,raw)
            obj <- sequenza::sequenza.extract(input, gc.stats=gc, parallel=1L, verbose=FALSE, assembly="hg19")
            seg <- do.call(rbind,obj$segments)
            if (!nrow(seg)) stop("No segments returned")
            write.table(seg,"segments.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
            writeLines(sprintf("%.17g",obj$avg.depth.ratio),"average-depth-ratio.txt")
            print(sessionInfo())
            """;

    private static double extract(Map<String,String> opts,Path dir,Map<String,Object> meta,List<String> warnings)
            throws Exception {
        if (!required(opts,"assembly").equals("hg19"))
            throw new IOException("Only the upstream hg19 extraction profile is validated. For other builds use fit on matching segments");
        Pin data=input(opts,"seqz"),index=Pin.read(Path.of(data.path()+".tbi")),r=input(opts,"rscript");
        meta.put("seqz_sha256",data.sha256());
        meta.put("index_sha256",index.sha256());
        meta.put("rscript_sha256",r.sha256());
        Path script=Files.writeString(dir.resolve("extract.R"),EXTRACT);
        int code=process(List.of(r.path().toString(),"--vanilla",script.toAbsolutePath().toString(),
                                 data.path().toString()),dir.resolve("extract.log"),dir,7200);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(
                "Install R Sequenza 3.0.0 and copynumber 1.38.0 with dependencies if permitted, or supply segments to fit");
        if (code!=0) throw new IOException("R extraction failed. Check paired input, index and libraries. "
                +diagnostic(dir.resolve("extract.log")));
        data.check();
        index.check();
        r.check();
        int repeats=Integer.parseInt(Files.readString(dir.resolve("repeated-positions.txt")).strip());
        if (repeats>0) warnings.add(repeats+" repeated positions retained as supplied. Check the original specimen.");
        meta.put("repeated_positions",repeats);
        warnings.add("Read extract.log for R warnings, including density bandwidth selection without weights. "
                +"Check segments.tsv before using the estimates. Retain the matching average-depth-ratio.txt.");
        return number(Files.readString(dir.resolve("average-depth-ratio.txt")).strip(),"extracted depth ratio");
    }
}
