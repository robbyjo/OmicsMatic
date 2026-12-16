/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

final class SelectSimFit {
    private SelectSimFit() {}
    private static final String SCRIPT = """
            a <- commandArgs(TRUE)
            if(!requireNamespace("SelectSim",quietly=TRUE) || as.character(packageVersion("SelectSim"))!=a[1]){
              message("Install SelectSim ",a[1]," in this R library")
              quit(status=3)
            }
            read <- function(path,cols) {
              x <- read.delim(path,check.names=FALSE,quote="",comment.char="",colClasses="character",na.strings=NULL,fill=FALSE,
                              row.names=NULL,stringsAsFactors=FALSE,strip.white=FALSE)
              if(anyDuplicated(names(x)) || any(names(x)=="") || !all(cols %in% names(x)) ||
                 anyNA(x) || any(x[,cols,drop=FALSE]=="")) stop("Invalid headers or missing data in ",basename(path))
              x
            }
            put <- function(x,name) write.table(x,name,append=file.exists(name),quote=FALSE,sep="\\t",
                                                row.names=FALSE,col.names=!file.exists(name))
            uniqueKeys <- function(x) {
              if(anyDuplicated(x) || any(!nzchar(trimws(x)))) stop("Blank or duplicate identifier")
              x
            }
            rows <- function(file,cols) {
              x <- read(file,c("sample",cols))
              rownames(x) <- uniqueKeys(x$sample)
              x
            }
            binary <- function(p) {
              x <- rows(p,character())
              if(names(x)[1]!="sample" || ncol(x)<3) stop("Expected sample and at least two genes")
              m <- t(as.matrix(x[,-1,drop=FALSE]))
              if(!all(m %in% c("0","1"))) stop("Matrix must contain 0 or 1")
              storage.mode(m) <- "double"
              m
            }
            scope <- a[5]
            matched <- scope=="matched"
            meta <- rows(a[2],c("subtype","tumor",if(matched) "arm"))
            if(any(meta$subtype %in% c("NA","NaN")) || any(meta$tumor %in% c("NA","NaN"))) stop("Missing tumor or subtype")
            if(!nrow(meta) || any(meta$tumor=="Pan-can")) stop("Specify individual tumor classes")
            if(matched && !all(meta$arm %in% c("P","M"))) stop("Use sample arm P or M")
            tmb <- rows(a[3],c("missense_rows","truncating_rows"))
            if(!all(meta$sample %in% tmb$sample)) stop("Missing sample in TMB table")
            index <- read("input-panels.tsv",c("panel","missense","truncating"))
            uniqueKeysCheck <- uniqueKeys(index$panel)
            mm <- tt <- list()
            for(i in seq_len(nrow(index))) {
              x <- binary(index$missense[i]); y <- binary(index$truncating[i])
              if(!identical(dimnames(x),dimnames(y))) stop("Missense and truncating axes must match exactly")
              ids <- intersect(colnames(x),meta$sample)
              if(!length(ids)) next
              mm[[index$panel[i]]] <- x[,ids,drop=FALSE]
              tt[[index$panel[i]]] <- y[,ids,drop=FALSE]
            }
            actual <- uniqueKeys(unlist(lapply(mm,colnames),use.names=FALSE))
            if(!setequal(actual,meta$sample)) stop("Sample missing from panel matrices")
            genes <- if(a[11]=="-") NULL else uniqueKeys(read(a[11],"gene")$gene)
            if(!is.null(genes) && !length(genes)) stop("Empty gene list")
            seed <- as.integer(a[7])
            minimum <- as.integer(a[9])
            cohort <- a[4]
            nperm <- as.integer(a[8])
            one <- function(x,y,ids,panel,tumor,arm="none",run=1L) {
              x <- x[,ids,drop=FALSE]; y <- y[,ids,drop=FALSE]
              sc <- setNames(meta[ids,"subtype"],ids)
              ac <- setNames(rep("MUT",nrow(x)),rownames(x))
              burden <- function(column) {
                b <- as.numeric(tmb[ids,column])
                if(any(!is.finite(b) | b<0 | b!=floor(b)) || any(tapply(b,sc,sum)==0))
                  stop("Invalid burden or zero total mutation burden in a subtype for ",column)
                data.frame(sample=ids,mutation=b,row.names=ids)
              }
              M <- list(M=list(missense=x,truncating=y),tmb=list(missense=burden("missense_rows"),truncating=burden("truncating_rows")))
              minfreq <- length(ids)*0.001
              if(cohort!="TCGA") minfreq <- round(minfreq)
              n <- sum(rowSums(x+y>0)>minfreq)
              if(n<2) stop("Too few altered genes after the frequency filter")
              params <- list(M=M,sample.class=sc,alteration.class=ac,n.cores=as.integer(a[10]),
                             min.freq=minfreq,n.permut=nperm,lambda=.3,save.object=FALSE,verbose=FALSE,
                             estimate_pairwise=FALSE,maxFDR=.25,seed=seed)
              if(a[1]=="0.0.1.3") params$tao <- 1 else params$tau <- 1
              res <- do.call(SelectSim::selectX,params)
              stats <- res$result
              if(nrow(stats)!=choose(n,2) || !all(c("SFE_1","SFE_2","wES","nFDR2","type","FDR") %in% names(stats)))
                stop("Provider returned incomplete pairs")
              if(any(!is.finite(stats$wES)) || any(!is.finite(stats$nFDR2))) stop("Non-finite SelectSim effect or FDR")
              key <- data.frame(Cohort=cohort,Panel=panel,Tumor_run=tumor,arm=arm,run=run)
              put(data.frame(key[rep(1,nrow(stats)),,drop=FALSE],stats),"pairs.tsv")
              put(data.frame(key,samples=length(ids),genes=n,pairs=nrow(stats),min_freq=minfreq,
                             requested=nperm,retained=res$obj$nSim,version=a[1],R=as.character(getRversion())),"runs.tsv")
              put(data.frame(key[rep(1,length(ids)),,drop=FALSE],sample=ids,subtype=sc),"membership.tsv")
            }
            fitPanel <- function(k) {
              panels <- if(k=="all") names(mm) else k
              g <- Reduce(intersect,lapply(mm[panels],rownames))
              if(!is.null(genes)) {
                if(!all(genes %in% g)) stop("Requested genes are absent from a selected panel")
                g <- genes
              }
              merge <- function(m) do.call(cbind,unname(lapply(m[panels],function(x) x[g,,drop=FALSE])))
              x <- merge(mm); y <- merge(tt)
              ids <- colnames(x)
              if(matched) {
                p <- ids[meta[ids,"arm"]=="P"]; m <- ids[meta[ids,"arm"]=="M"]
                np <- table(meta[p,"subtype"]); nm <- table(meta[m,"subtype"])
                common <- intersect(names(np)[np>=minimum],names(nm)[nm>=minimum])
                if(!length(common)) stop("No shared subtypes of sufficient size")
                counts <- round(.8*pmin(as.numeric(np[common]),as.numeric(nm[common])))
                draw <- function(group,n,times) replicate(times,unlist(lapply(seq_along(common),function(i)
                    sample(group[meta[group,"subtype"]==common[i]],n[i])),use.names=FALSE),simplify=FALSE)
                set.seed(seed)
                prs <- draw(p,counts,10)
                mts <- draw(m,counts,10)
                mixed <- Map(c,draw(p,counts-round(counts/2),20),draw(m,round(counts/2),20))
                roster <- list(P=prs,M=mts,null_P=mixed[1:10],null_M=mixed[11:20])
                for(arm in names(roster)) for(i in 1:10) one(x,y,roster[[arm]][[i]],k,"Pan-can",arm,i)
              } else {
                groups <- table(meta[ids,"subtype"])
                if(any(vapply(split(meta[ids,"tumor"],meta[ids,"subtype"]),function(x) length(unique(x))!=1,logical(1)))) stop("Each subtype must belong to one tumor class")
                keep <- ids[meta[ids,"subtype"] %in% names(groups)[groups>=minimum]]
                if(length(keep)<length(ids)) message("Excluded ",length(ids)-length(keep)," samples in small subtypes for ",k)
                if(!length(keep)) stop("No eligible samples for panel ",k)
                if(scope!="tumor") one(x,y,keep,k,"Pan-can")
                if(scope!="pan") for(tumor in unique(meta[keep,"tumor"]))
                  one(x,y,keep[meta[keep,"tumor"]==tumor],k,tumor)
              }
            }
            if(a[6]!="separate") fitPanel("all")
            if(a[6]!="combined") for(k in names(mm)) fitPanel(k)
            """;

    private static String choice(Map<String,String> opts,String name,String... choices) throws IOException {
        String value=opts.getOrDefault(name,choices[0]);
        if (!List.of(choices).contains(value)) throw new IOException("Expected --"+name+" "+String.join("|",choices));
        return value;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> m,List<String> w) throws Exception {
        var root=Path.of(FollowupSupport.required(opts,"matrix-dir")).toAbsolutePath().normalize();
        String cohort=FollowupSupport.required(opts,"cohort");
        if (cohort.matches("(?s).*[\t\r\n\"].*")) throw new IOException("Invalid cohort label");
        String scope=choice(opts,"scope","pan","tumor","both","matched");
        String mode=choice(opts,"panels","combined","separate","both");
        if (scope.equals("matched") && !mode.equals("combined")) throw new IOException("Matched runs require combined panels");
        String version=choice(opts,"provider-version","0.0.1.3","0.1.6");
        int seed=FollowupSupport.integer(opts,"seed",42,0,Integer.MAX_VALUE);
        int cores=FollowupSupport.integer(opts,"cores",1,1,Integer.MAX_VALUE);
        int permutations=FollowupSupport.integer(opts,"permutations",1000,2,Integer.MAX_VALUE);
        int minimum=FollowupSupport.integer(opts,"minimum",31,2,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout",86400,1,Integer.MAX_VALUE);
        var pins=new LinkedHashMap<String,Pin>();
        if (!opts.containsKey("rscript")) throw new VariantScoreAnalysis.Unavailable("Supply --rscript EXE with SelectSim "+version);
        pins.put("rscript",input(opts,"rscript"));
        pins.put("samples",input(opts,"samples"));
        pins.put("tmb",Pin.read(root.resolve("tmb.tsv")));
        pins.put("index",Pin.read(root.resolve("panels.tsv")));
        if (opts.containsKey("genes")) pins.put("genes",input(opts,"genes"));
        Set<String> seen=new HashSet<>();
        try (var index=open(pins.get("index").path(),"panel","directory");
             var dest=VariantScoreAnalysis.output(dir,"input-panels.tsv","panel","missense","truncating")) {
            for (var row:index) {
                String panel=field(row,"panel"), folder=field(row,"directory");
                if (!seen.add(panel) || panel.equals("all") || !folder.matches("[a-zA-Z0-9_-]+"))
                    throw new IOException("Use unique panel names other than all and simple directory names");
                Path base=root.resolve(folder);
                if (!Files.isDirectory(base)) throw new VariantScoreAnalysis.Unavailable("Restore "+base);
                var a=Pin.read(base.resolve("missense.tsv"));
                var b=Pin.read(base.resolve("truncating.tsv"));
                if (!a.path().toRealPath().startsWith(root.toRealPath()) || !b.path().toRealPath().startsWith(root.toRealPath()))
                    throw new IOException("Panel matrix outside matrix directory");
                if (pins.putIfAbsent(folder+"_missense",a)!=null) throw new IOException("Repeated panel directory");
                pins.put(folder+"_truncating",b);
                dest.printRecord(panel,a.path(),b.path());
            }
        }
        if (seen.isEmpty()) throw new IOException("Panel index is empty");
        for (var e:pins.entrySet()) m.put(e.getKey()+"_sha256",e.getValue().sha256());
        m.put("provider",version);m.put("seed",seed);m.put("cores",cores);m.put("permutations",permutations);
        m.put("scope",scope);m.put("panels",mode);m.put("minimum_subtype_count",minimum);
        Path log=dir.resolve("engine.log");
        Path script=Files.writeString(dir.resolve("selectsim.R"),SCRIPT);
        m.put("script_sha256",FollowupSupport.hash(script));
        int code=process(List.of(pins.get("rscript").path().toString(),"--vanilla",script.toAbsolutePath().toString(),
                version,pins.get("samples").path().toString(),pins.get("tmb").path().toString(),cohort,scope,mode,
                ""+seed,""+permutations,""+minimum,""+cores,pins.containsKey("genes")?pins.get("genes").path().toString():"-"),
                log,dir,timeout);
        for (Pin pin:pins.values()) pin.check();
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install SelectSim "+version+". "+diagnostic(log));
        if (code!=0) throw new IOException("SelectSim exited "+code+". "+diagnostic(log));
        for (var name:List.of("runs.tsv","membership.tsv","pairs.tsv")) {
            Path file=dir.resolve(name);
            if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing provider output "+name);
        }
        Files.delete(dir.resolve("input-panels.tsv"));
        long expected=0,actual=0,excluded=0;
        int runs=0;
        try (var summary=open(dir.resolve("runs.tsv"),"pairs","genes","requested","retained","version")) {
            for (var r:summary) {
                long genes=positive(field(r,"genes"),"genes");
                int n=positive(field(r,"pairs"),"pairs");
                int retained=positive(field(r,"retained"),"retained");
                if (n!=genes*(genes-1)/2 || !version.equals(field(r,"version")) ||
                        permutations!=positive(field(r,"requested"),"requested") || retained>permutations)
                    throw new IOException("Invalid summary in SelectSim output");
                expected+=n; excluded+=permutations-retained; runs++;
            }
        }
        try (var pairs=open(dir.resolve("pairs.tsv"),"SFE_1","SFE_2","wES","nFDR2","type","FDR","Panel","Cohort")) {
            for (var r:pairs) {
                if (!cohort.equals(field(r,"Cohort")) || !Set.of("ME","CO").contains(field(r,"type")))
                    throw new IOException("Invalid provider cohort or direction");
                SelectSimCli.Pair.read(r);
                number(field(r,"wES"),"wES");
                SelectSimCli.fdr(r);
                actual++;
            }
        }
        if (actual==0 || expected!=actual || (scope.equals("matched") && runs!=40))
            throw new IOException("Incomplete SelectSim output");
        m.put("pairs",actual);m.put("runs",runs);m.put("removed_null_simulations",excluded);
        if (excluded>0) w.add("SelectSim removed "+excluded+" null simulations across "+runs+" runs. Review runs.tsv.");
        if (permutations<1000) w.add("Fewer than 1000 permutations. Treat this as a diagnostic run.");
        if (!version.equals("0.0.1.3")) w.add("Using the current API instead of the historical SelectSim release. Keep version-specific results separate.");
        if (Files.size(log)>0) w.add("Inspect engine.log for provider diagnostics and any sample exclusions.");
        w.add("membership.tsv contains sample IDs. Keep the output in approved storage.");
    }
}
