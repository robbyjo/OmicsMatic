/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R007. Human allele-specific copy number from prepared, binned allele counts. */
final class SignalsCli {
    private SignalsCli() {}
    private static final String VERSION = "73f877382562b0a981e9418f3371163f6bf46a9f";
    private static final String[] COLUMNS = {
        "cell_id","chr","start","end","state","copy","alleleA","alleleB","totalcounts"
    };

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                signals phased --input phased.tsv --out NEW [--loh-error 0.02] [--self 0.95]
                signals call --bins bins.tsv --haplotypes counts.tsv --cell ID --source DIR
                             --rscript FILE --out NEW [--seed 1729] [--timeout 3600]
                Phased runs the binomial HMM in Java on sorted cell_id chr start end state copy
                alleleA alleleB totalcounts TSV. It does no phasing or postprocessing.
                Call runs SIGNALS 0.10.0 in R with mincells=4 and plots one cell (human hg19).
                See docs/literature/signals.md for schemas and dependencies.
                SKIP3 restore missing runtime or inputs. FAIL2 check input, pins and R diagnostics.""");
            return 0;
        }
        try {
            var keys = switch (args[0]) {
                case "phased" -> Set.of("input","out","loh-error","self");
                case "call" -> Set.of("bins","haplotypes","cell","source","rscript","out","seed","timeout");
                default -> throw new IOException("Select phased or call");
            };
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("signals",args[0],o,out,err,(dir,m,w) -> {
                m.put("signals_revision",VERSION);
                if (args[0].equals("phased")) phased(o,dir,m);
                else call(o,dir,m,w);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See signals --help.");
            return 2;
        }
    }

    private record Key(String cell, String chr) {}
    private record Bin(Key key, int start, int end, int state, double copy, int a, int b, int n) {}

    private static int count(CSVRecord row, String name) throws IOException {
        String value = field(row,name);
        return value.equals("0") ? 0 : positive(value,name);
    }

    private static Bin readBin(CSVRecord row) throws IOException {
        String cell = field(row,"cell_id"), chr = field(row,"chr");
        int start = positive(field(row,"start"),"start"), end = positive(field(row,"end"),"end");
        int state = count(row,"state");
        double copy = number(field(row,"copy"),"copy");
        int a = count(row,"alleleA"), b = count(row,"alleleB");
        int n = positive(field(row,"totalcounts"),"totalcounts");
        if (!cell.matches("[A-Za-z0-9_.-]+") || !chr.matches("[1-9]|1[0-9]|2[0-2]|X|Y")
                || start > end || state > 100 || copy < 0 || (long)a + b != n) {
            throw new IOException("Check cell_id, human chr, inclusive coordinates, state (0..100), "
                    + "copy and count sum at row " + row.getRecordNumber());
        }
        return new Bin(new Key(cell,chr),start,end,state,copy,a,b,n);
    }

    private static void phased(Map<String,String> o, Path dir, Map<String,Object> m) throws Exception {
        Pin source = input(o,"input");
        double error = FollowupSupport.number(o,"loh-error",0.02);
        double self = FollowupSupport.number(o,"self",0.95);
        if (!(error >= 0 && error < 0.5 && self >= 0 && self < 1))
            throw new IOException("Use 0 <= --loh-error < 0.5 and 0 <= --self < 1");
        // SIGNALS uses a common state space across all cells and chromosomes.
        int max = 0;
        long rows = 0;
        try (var table = open(source.path(),COLUMNS)) {
            for (var row : table) {
                max = Math.max(max,readBin(row).state());
                rows++;
            }
        }
        if (max == 0) throw new IOException("Provide bins including at least one positive copy state");
        source.check();
        var seen = new HashSet<Key>();
        var group = new ArrayList<Bin>();
        try (var table = open(source.path(),COLUMNS);
             var out = Files.newBufferedWriter(dir.resolve("calls.tsv"))) {
            out.write(String.join("\t",COLUMNS) + "\tBAF\tA\tB\tstate_min\tstate_AS_phased\tstate_AS\tLOH\tphase\tstate_phase\tstate_BAF\n");
            for (var row : table) {
                Bin bin = readBin(row);
                if (!group.isEmpty() && !group.get(0).key.equals(bin.key)) {
                    decode(group,max+1,error,self,out);
                    group.clear();
                }
                if (group.isEmpty() ? !seen.add(bin.key) : bin.start <= group.get(group.size()-1).end)
                    throw new IOException("Group by cell and chromosome with nonoverlapping bins ordered by start");
                group.add(bin);
            }
            decode(group,max+1,error,self,out);
        }
        source.check();
        m.put("phased_sha256",source.sha256());
        m.put("rows",rows);
        m.put("maxCN",max);
        m.put("loherror",error);
        m.put("selftransitionprob",self);
        m.put("model","SIGNALS HaplotypeHMM, binomial, eps=1e-12, Abias=0, viterbiR");
    }

    private static double emission(Bin bin, int b, double error) {
        int state = Math.max(1,bin.state);
        if (b > state) return Double.NEGATIVE_INFINITY;
        double p = (double)b / state + Integer.compare(state,2*b)*error;
        double logP = jdistlib.Binomial.density(bin.b,bin.n,p,true);
        double logEps = Math.log(1e-12);
        return Math.max(logP,logEps) + Math.log1p(Math.exp(-Math.abs(logP-logEps)));
    }

    private static void decode(List<Bin> bins, int k, double error, double self, Writer out) throws IOException {
        if (bins.size() < 2) throw new IOException("Supply at least two bins per cell and chromosome");
        double stay = Math.log(self == 0 ? 1.0/k : self);
        double change = Math.log(self == 0 ? 1.0/k : (1-self)/(k-1));
        double[] prev = new double[k], next = new double[k];
        int chosen = 0;
        for (int i = 0; i < k; i++) prev[i] = Math.log(1.0/k) + emission(bins.get(0),i,error);
        for (int row = 1; row < bins.size(); row++) {
            double best = Double.NEGATIVE_INFINITY;
            for (int i = 0; i < k; i++) {
                double e = emission(bins.get(row),i,error);
                next[i] = Double.NEGATIVE_INFINITY;
                int pred = 0;
                for (int s = 0; s < k; s++) {
                    double score = prev[s] + (s == i ? stay : change) + e;
                    if (score > next[i]) {
                        next[i] = score;
                        pred = s;
                    }
                }
                if (next[i] > best) {
                    best = next[i];
                    chosen = pred;
                }
            }
            // Match viterbi.R: report the predecessor of each column's winner.
            // The last two bins use the same predecessor, then clamp independently.
            write(out,bins.get(row-1),chosen);
            double[] swap = prev;
            prev = next;
            next = swap;
        }
        write(out,bins.get(bins.size()-1),chosen);
    }

    private static void write(Writer out, Bin bin, int predicted) throws IOException {
        int b = Math.min(predicted,bin.state), a = bin.state-b, minor = Math.min(a,b);
        String phase = a == b ? "Balanced" : a > b ? "A" : "B";
        String statePhase = a == b ? phase : phase + (minor == 0 ? "-Hom" : "-Gained");
        String unphased = bin.state > 4 ? Integer.toString(bin.state) : Math.max(a,b)+"|"+minor;
        double baf = bin.state == 0 ? 0.5 : Math.rint(((double)b/bin.state)/0.1)*0.1;
        out.write(bin.key.cell+"\t"+bin.key.chr+"\t"+bin.start+"\t"+bin.end+"\t"+bin.state
                +"\t"+bin.copy+"\t"+bin.a+"\t"+bin.b+"\t"+bin.n+"\t"+((double)bin.b/bin.n)
                +"\t"+a+"\t"+b+"\t"+minor+"\t"+a+"|"+b+"\t"+unphased+"\t"+(minor==0?"LOH":"NO")
                +"\t"+phase+"\t"+statePhase+"\t"+baf+"\n");
    }

    // Each source file and bundled package dataset is checked before R sees it.
    private static final String PINS = """
            R/callHSCN.R b8db73288fcf5effeaad662f415dbd485a0f1d4892f8133f4d6dea4ea40de584
            R/callASCN.R 64db78a337b655c341d186d7e82d138f839fefd85c562b64c86bbd4f2a9018fc
            R/util.R 818107eac87c2e732c59f6a63174a0c16a86543b1e3aca46abd7166ca7315b8d
            R/combinedata.R 91ca336861a73b999a87316eb26924816a6316500b873768007b3cf89eeeedd3
            R/clustering.R 8f54b2eefee9c3383b8c6d2eacf8de9f70511184fc38aa08ce7020163f70bd45
            R/col_palettes.R 413059066886687c2e207f3f9f96e0247335b8e29964761b3129f097e6bb39e1
            R/plotting.R 807e2b052877a167f11b4659921f2c38ee3f596d0ce78d38c92b37aefc28189d
            R/viterbi.R e3e99a3c5d4e42cf427873a141bc3b4d2a342b7de9df21eab2833ddb22295549
            R/print.methods.R aaa99946c5fbb1c40f4dbf5da84f0644cc6fec45eeb850fce2d1777f4127fe42
            data/cytoband_map.rda 2d53a10633963a19b250eb0b48dbc54f96bd38eecb54de8ce4caa267ec4a4a16
            data/hg19chrom_coordinates.rda 3334993938f656d39c4a0e0afc19b86aadcf2102851cddf9439bb17ec6585016
            R/sysdata.rda 59cf75501715eb2836a7b9248797e191fbbc9c1201f377f6dbcb8db3e7f32c89
            data/hg19_chrlength.rda eca3a8d853d943f1dd06214c9034801b8b6ddbd5e3c410c3527f52a6610c6f63
            """;
    private static final String DRIVER = """
            Sys.setenv(LANGUAGE="en")
            required <- c("data.table","magrittr","dplyr","gtools","tidyr","dbscan","uwot","ape","VGAM","ggplot2","cowplot","scales","forcats","GenomicRanges","GenomeInfoDb","S4Vectors","circlize","RColorBrewer")
            missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
            if (length(missing)) {
                message("Install or repair R packages in R_LIBS_USER: ", paste(missing,collapse=", "))
                quit(status=3)
            }
            args <- commandArgs(trailingOnly=TRUE)
            src <- args[1]
            suppressPackageStartupMessages({
            library(magrittr)
            library(dplyr)
            library(data.table)
            library(ggplot2)
            })
            setDTthreads(1)
            options(warn=1)
            set.seed(as.integer(args[5]))
            load(file.path(src,"R/sysdata.rda"))
            load(file.path(src,"data/cytoband_map.rda"))
            for(f in c("callHSCN","callASCN","combinedata","viterbi","util","clustering","plotting","print.methods","col_palettes")) source(file.path(src,"R",paste0(f,".R")))
            data <- function(name, envir=parent.frame()) load(file.path(src, "data", paste0(name, ".rda")), envir=envir)
            viterbi <- viterbiR
            logspace_addcpp <- logspace_add
            load(file.path(src,"data/hg19_chrlength.rda"))
            read_table <- function(file,fields,ids) {
                tab <- withCallingHandlers(fread(file=file,header=TRUE,sep="\\t",na.strings="NA",colClasses=list(character=ids)),
                    warning=function(w) stop("Check TSV fields in ",file,". ",conditionMessage(w)))
                if (!identical(names(tab),fields) || !nrow(tab) || anyNA(tab)) stop("Check nonempty TSV schema and missing values in ",file)
                if (!all(grepl("^[A-Za-z0-9_.-]+$",tab$cell_id)) ||
                    !all(tab$chr %in% c(as.character(1:22),"X","Y"))) stop("Check cell IDs and hg19 chromosome names in ",file)
                for (field in setdiff(fields,ids)) {
                    x <- tab[[field]]
                    if (!is.numeric(x) || !all(is.finite(x)) || any(x < 0) ||
                        (field!="copy" && any(x != floor(x) | x > .Machine$integer.max))) stop("Invalid ",field," in ",file)
                }
                if (any(tab$start < 1 | tab$end < tab$start)) stop("Check 1-based inclusive intervals in ",file)
                tab
            }
            key <- c("cell_id","chr","start","end")
            bins <- read_table(args[2],c(key,"state","copy"),key[1:2])
            hap <- read_table(args[3],c(key,"hap_label","allele0","allele1","totalcounts"),c(key[1:2],"hap_label"))
            if (!args[4] %in% bins$cell_id) stop("Requested --cell absent from bins")
            if (max(bins$state)>100 || !any(bins$state>0)) stop("Supply states in 0..100 including a positive state")
            if (anyDuplicated(bins,by=key) || anyDuplicated(hap,by=c(key,"hap_label"))) stop("Duplicate bin or haplotype block")
            setorderv(bins,key)
            if (any(bins[,any(start <= shift(end,fill=0)),by=.(cell_id,chr)]$V1)) stop("Overlapping copy bins")
            if (!all(grepl("^[A-Za-z0-9_.-]+$",hap$hap_label)) || any(hap$totalcounts != as.double(hap$allele0)+hap$allele1))
                stop("Check hap_label and allele0 + allele1 = totalcounts")
            if (nrow(hap[!bins,on=key]) || nrow(bins[!hap,on=key])) stop("Match cell and bin coordinates across both tables")
            res <- callHaplotypeSpecificCN(bins,hap,mincells=4,progressbar=FALSE,viterbiver="R")
            if (!inherits(res,"hscn") || !nrow(res$data) || !args[4] %in% res$data$cell_id)
                stop("No usable profile for selected cell after SIGNALS filtering")
            write_tsv <- function(x, file) fwrite(x,file,sep="\\t",na="NA",eol="\\n")
            write_tsv(res$data,"calls.tsv")
            write_tsv(res$haplotype_phasing,"phase.tsv")
            write_tsv(res$qc_per_cell,"qc.tsv")
            write_tsv(per_chrarm_cn(res$data),"arms.tsv")
            write_tsv(data.frame(loherror=res$loherror,eps=res$eps),"model.tsv")
            capture.output(res$likelihood,res$qc_summary,sessionInfo(),file="runtime.txt")
            pdf("profile.pdf",width=9,height=5)
            print(plotCNprofileBAF(res$data,cellid=args[4],tickwidth=20,maxCN=4,pointsize=2,homolog=TRUE,font_size=8,line_size=0.25))
            dev.off()
            """;

    private static void call(Map<String,String> o, Path dir, Map<String,Object> m, List<String> w) throws Exception {
        Pin bins = input(o,"bins"), hap = input(o,"haplotypes"), rscript = input(o,"rscript");
        Path src = Path.of(FollowupSupport.required(o,"source")).toAbsolutePath().normalize();
        String cell = FollowupSupport.required(o,"cell");
        if (!cell.matches("[A-Za-z0-9_.-]+")) throw new IOException("Check --cell identifier");
        int seed = FollowupSupport.integer(o,"seed",1729,1,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(o,"timeout",3600,1,86400);
        var pins = new ArrayList<>(List.of(bins,hap,rscript));
        var hashes = new LinkedHashMap<String,String>();
        for (String spec : PINS.lines().toList()) {
            String[] parts = spec.split(" ");
            Pin file = Pin.read(src.resolve(parts[0]));
            if (!file.sha256().equals(parts[1]))
                throw new IOException("Restore byte-exact SIGNALS 0.10.0 source " + parts[0] + " at " + VERSION);
            pins.add(file);
            hashes.put(parts[0],file.sha256());
        }
        Path script = Files.writeString(dir.resolve("signals.R"),DRIVER);
        Path log = dir.resolve("signals.log");
        m.put("bins_sha256",bins.sha256());
        m.put("haplotypes_sha256",hap.sha256());
        m.put("rscript_sha256",rscript.sha256());
        m.put("source_sha256",hashes);
        m.put("cell",cell);
        m.put("seed",seed);
        m.put("mincells",4);
        m.put("genome","hg19");
        m.put("viterbi","viterbiR");
        int rc = process(List.of(rscript.path().toString(),"--vanilla",script.toString(),src.toString(),
                bins.path().toString(),hap.path().toString(),cell,Integer.toString(seed)),log,dir,timeout);
        for (Pin file : pins) file.check();
        if (rc == 3) throw new VariantScoreAnalysis.Unavailable("Check R packages. " + diagnostic(log));
        if (rc != 0) throw new IOException("SIGNALS returned " + rc + ". " + diagnostic(log));
        for (String file : List.of("calls.tsv","phase.tsv","qc.tsv","arms.tsv","model.tsv","runtime.txt","profile.pdf"))
            if (!Files.isRegularFile(dir.resolve(file)) || Files.size(dir.resolve(file)) == 0)
                throw new IOException("SIGNALS did not produce " + file);
        long rows = 0;
        boolean selected = false;
        try (var table = open(dir.resolve("calls.tsv"),"cell_id","chr","start","end","state","A","B","BAF","state_phase")) {
            for (var row : table) {
                selected |= field(row,"cell_id").equals(cell);
                rows++;
            }
        }
        if (!selected) throw new IOException("No calls for selected cell. Check filtering and allele coverage");
        try (var pdf = Files.newInputStream(dir.resolve("profile.pdf"))) {
            if (!Arrays.equals(pdf.readNBytes(5),new byte[]{'%','P','D','F','-'}))
                throw new IOException("Invalid SIGNALS profile PDF");
        }
        m.put("rows",rows);
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(s -> s.contains("Warning")))
                w.add("SIGNALS reported R warnings. Review signals.log and qc.tsv before interpreting the calls.");
        }
    }
}
