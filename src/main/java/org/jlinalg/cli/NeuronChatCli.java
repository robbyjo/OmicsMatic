/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human NeuronChat inference and comparisons of two matched communication tensors. */
final class NeuronChatCli {
    private NeuronChatCli() {}
    private static final String SCRIPT = "92032463b3224708f63f49fb0f4af83c0de3aa3cb0a22335f5a43bd40cd2103e";
    private static final String DB = "95224e1e8dcec3d4e93c80f14ecb9ebbb8bb8658b1156a7238fe82cca4d233c3";
    private static final String HEADER = "interaction\tsender\treceiver\traw\tp\tweight\tstatus";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    neuronchat infer --input cells.tsv --source-file NeuronChat_source_file.R
                      --database interactionDB_human.rda --rscript PATH --out NEW
                      [--library R_LIB] [--seed 1] [--permutations 100] [--timeout-seconds 7200]
                    Input columns are cell, group and human gene symbols. Use normalized, nonnegative
                    expression from one condition. The tagged R source requires Matrix and data.table.
                    neuronchat compare --matrix first/edges.tsv --matrix-b second/edges.tsv --out NEW
                      [--interaction GABA_GABRA2]
                    Java subtracts the first network from the second after matching totals.
                    A selected interaction uses the notebook's strict fifth percentile filter.
                    SKIP3 missing runtime/input. FAIL2 invalid inputs or execution failure.
                    Review WARNINGS.md and analysis-status.json. See docs/literature/neuronchat.md.""");
            return 0;
        }
        try {
            boolean infer=args[0].equals("infer");
            if (!infer && !args[0].equals("compare")) throw new IllegalArgumentException("Choose infer or compare");
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),infer ?
                    Set.of("input","source-file","database","rscript","out","library","seed","permutations","timeout-seconds") :
                    Set.of("matrix","matrix-b","out","interaction"));
            return VariantScoreAnalysis.execute("neuronchat",args[0],o,out,err,
                    (dir,m,w)->{ if (infer) infer(o,dir,m,w); else compare(o,dir,m,w); });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See neuronchat --help.");
            return 2;
        }
    }

    private static Path path(Map<String,String> o,String key) {
        return Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
    }

    private static void pin(Path src,Path target,String expected) throws IOException {
        Files.copy(src,target);
        if (!FollowupSupport.hash(target).equals(expected))
            throw new IOException("Source or human database checksum mismatch for "+src.getFileName()
                    +". Download the exact binary bytes from the tag in docs/literature/neuronchat.md");
    }

    private static void infer(Map<String,String> o,Path dir,Map<String,Object> m,List<String> w) throws Exception {
        Path input=path(o,"input"), r=path(o,"rscript");
        int seed=FollowupSupport.integer(o,"seed",1,0,Integer.MAX_VALUE);
        int permutations=FollowupSupport.integer(o,"permutations",100,0,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",7200,1,Integer.MAX_VALUE);
        if (!Files.isRegularFile(r) || !Files.isExecutable(r))
            throw new VariantScoreAnalysis.Unavailable("Provide an executable Rscript path for --rscript");
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Provide normalized expression in "+input);
        String lib="";
        if (o.containsKey("library")) {
            Path library=path(o,"library");
            if (!Files.isDirectory(library)) throw new VariantScoreAnalysis.Unavailable("Provide an existing R library");
            lib=library.toString();
        }
        Path run=Files.createDirectory(dir.resolve("runtime"));
        try {
            pin(path(o,"source-file"),run.resolve("core.R"),SCRIPT);
            pin(path(o,"database"),run.resolve("human.rda"),DB);
            Files.writeString(run.resolve("infer.R"),INFERENCE);
            FollowupSupport.process(List.of(r.toString(),"--vanilla","infer.R",input.toString(),
                    Integer.toString(seed),Integer.toString(permutations),lib.isEmpty()?"-":lib),run,timeout);
            if (Files.exists(run.resolve("missing")))
                throw new VariantScoreAnalysis.Unavailable("Install the missing R packages if allowed or skip inference. Required "
                        +Files.readString(run.resolve("missing")).strip());
            for (String name:List.of("edges.tsv","coverage.tsv","abundance.tsv","network.tsv","runtime.tsv")) {
                Path file=run.resolve(name);
                if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing R product "+name);
                Files.move(file,dir.resolve(name));
            }
            String runtimeLog=Files.readString(run.resolve("external.log"));
            if (!runtimeLog.isBlank()) {
                Files.writeString(dir.resolve("runtime.log"),runtimeLog);
                if (runtimeLog.toLowerCase(Locale.ROOT).contains("warning"))
                    w.add("R issued warnings. Check runtime.log and runtime.tsv before interpretation.");
            }
        } finally { FollowupSupport.removeTree(run); }
        long unavailable;
        try (var rows=Files.lines(dir.resolve("coverage.tsv"))) {
            unavailable=rows.filter(s->s.endsWith("\tmissing_groups")).count();
        }
        if (unavailable>0) w.add(unavailable+" interaction definitions lack required groups. Their zero P fields are placeholders. Check coverage.tsv.");
        if (permutations==0) w.add("Permutation testing disabled. All eligible weights are unfiltered. Do not interpret them as significant.");
        if (permutations!=100) w.add("The study used 100 permutations. Record the alternative count and seed.");
        w.add("Interpret as expression-based estimates only. The tagged trimean has no trim argument. The notebook actually calls strict mode. Check coverage, seed and group sizes.");
        m.put("source_tag","v1.1.0"); m.put("human_database_sha256",DB); m.put("seed",seed); m.put("permutations",permutations);
    }

    private static final String INFERENCE = """
            a <- commandArgs(TRUE)
            if (a[4] != "-") .libPaths(c(a[4], .libPaths()))
            needed <- c("Matrix","data.table")
            missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
            if (length(missing)) {
              writeLines(paste(missing,collapse=", "),"missing")
              quit(status=0)
            }
            suppressPackageStartupMessages({library(Matrix);library(data.table)})
            setDTthreads(1L)
            source("core.R")
            load("human.rda")
            tbl <- read.delim(a[1],check.names=FALSE,colClasses="character",quote="",na.strings=NULL,
                              fill=FALSE,blank.lines.skip=FALSE,comment.char="",row.names=NULL)
            if(ncol(tbl)<4L || !identical(names(tbl)[1:2],c("cell","group")))
              stop("Supply cell, group and at least two human gene columns")
            valid <- function(x) !anyNA(x) && all(nzchar(x)) && all(x==trimws(x)) && !any(grepl("[[:cntrl:]]",x))
            if(!valid(names(tbl)) || anyDuplicated(names(tbl)) || !valid(tbl$cell) || anyDuplicated(tbl$cell))
              stop("Check unique cell and gene names. Remove empty names and surrounding whitespace")
            if(!valid(tbl$group) || length(unique(tbl$group))<2L) stop("Provide at least two nonempty groups")
            values <- t(as.matrix(tbl[,-(1:2),drop=FALSE]))
            storage.mode(values) <- "double"
            if(!all(is.finite(values)) || any(values<0)) stop("Expression must be finite and nonnegative")
            colnames(values) <- tbl$cell
            genes <- unique(unlist(lapply(interactionDB_human,function(x)c(x$lig_contributor,x$receptor_subunit))))
            overlap <- intersect(rownames(values),genes)
            if(length(overlap)<2L || max(values[overlap,,drop=FALSE])<=0)
              stop("Need positive normalized expression and matching human signaling symbols")
            x <- createNeuronChat(values,DB="human",group.by=tbl$group)
            matches <- function(g,gr) all(unique(gr) %in% gr[g %in% rownames(values)])
            eligible <- vapply(x@DB,function(d)
              matches(d$lig_contributor,d$lig_contributor_group) &&
              matches(d$receptor_subunit,d$receptor_subunit_group),logical(1))
            if (!any(eligible)) stop("No complete ligand and target groups. Verify human gene symbols")
            set.seed(as.integer(a[2]))
            M <- as.integer(a[3])
            x <- run_NeuronChat(x,M=M)
            stopifnot(length(x@net)==190L)
            status <- ifelse(!eligible,"missing_groups",
                       ifelse(vapply(x@net0,max,numeric(1))==0,"zero_network",
                       ifelse(M==0L,"unfiltered","tested")))
            save.table <- function(x,name) write.table(x,name,sep="\\t",quote=FALSE,row.names=FALSE,na="NA")
            grid <- expand.grid(sender=rownames(x@net[[1]]),receiver=colnames(x@net[[1]]),stringsAsFactors=FALSE)
            rows <- lapply(seq_along(x@net),function(i)
              data.frame(interaction=names(x@net)[i],grid,raw=c(x@net0[[i]]),p=c(x@pvalue[[i]]),
                         weight=c(x@net[[i]]),status=unname(status[i])))
            save.table(do.call(rbind,rows),"edges.tsv")
            save.table(data.frame(interaction=names(x@net),flow=x@info,status=status),"coverage.tsv")
            groups <- sort(unique(tbl$group),method="radix")
            save.table(data.frame(expand.grid(group=groups,interaction=names(x@net)),
                                  ligand=c(x@ligand.abundance),target=c(x@target.abundance)),"abundance.tsv")
            save.table(data.frame(grid,weight=c(net_aggregation(x@net,method="weight"))),"network.tsv")
            save.table(data.frame(group=groups,cells=as.numeric(table(factor(tbl$group,levels=groups))),
                         genes=length(overlap),R.version=R.version.string,Matrix=as.character(packageVersion("Matrix")),
                         data.table=as.character(packageVersion("data.table"))),"runtime.tsv")
            """;

    private record Edge(String interaction,String sender,String receiver) {}
    private record Tensor(Map<Edge,Double> entries, Set<String> groups, Set<String> pairs, Set<String> untested,
                          boolean raw) {}

    private static double number(String text) throws IOException {
        double x=Double.parseDouble(text);
        if (!Double.isFinite(x) || x<0 || x>1) throw new IOException("Expect finite values between zero and one");
        return x;
    }

    private static Tensor read(Path path) throws IOException {
        Map<Edge,Double> entries=new LinkedHashMap<>();
        Map<String,String> states=new HashMap<>();
        Set<String> groups=new TreeSet<>(),untested=new TreeSet<>();
        boolean raw=false, tested=false;
        try (var in=Files.newBufferedReader(path)) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Use edges.tsv from neuronchat infer");
            for (String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=7 || f[0].isBlank() || f[1].isBlank() || f[2].isBlank())
                    throw new IOException("Invalid interaction, sender or receiver in "+path.getFileName());
                Edge key=new Edge(f[0],f[1],f[2]);
                double before=number(f[3]), weight=number(f[5]);
                if (weight!=0 && weight!=before) throw new IOException("Filtered weights must be zero or the original score");
                if (entries.put(key,weight)!=null) throw new IOException("Duplicate interaction edge "+key);
                groups.add(f[1]); groups.add(f[2]);
                String prior=states.putIfAbsent(f[0],f[6]);
                if (prior!=null && !prior.equals(f[6])) throw new IOException("Conflicting statuses for "+f[0]);
                switch (f[6]) {
                    case "missing_groups" -> {
                        if (before!=0 || number(f[4])!=0) throw new IOException("Invalid missing group placeholders");
                        untested.add(f[0]);
                    }
                    case "zero_network" -> {
                        if (before!=0 || !f[4].equals("NA")) throw new IOException("Invalid zero network");
                    }
                    case "unfiltered" -> {
                        if (weight!=before || !f[4].equals("NA")) throw new IOException("Invalid unfiltered network");
                        raw=true;
                    }
                    case "tested" -> { number(f[4]); tested=true; }
                    default -> throw new IOException("Unrecognized interaction status "+f[6]);
                }
            }
        }
        if (raw && tested) throw new IOException("Do not mix filtered and unfiltered interactions");
        if (groups.size()<2 || entries.size()!=(long)states.size()*groups.size()*groups.size())
            throw new IOException("Provide complete square interaction tables including zero edges");
        return new Tensor(entries,groups,states.keySet(),untested,raw);
    }

    private static double[][] aggregate(Tensor x,String selection,List<String> groups) {
        double cutoff=-1;
        if (selection!=null) {
            double[] values=x.entries.entrySet().stream().filter(e->selection.equals(e.getKey().interaction))
                    .mapToDouble(Map.Entry::getValue).sorted().toArray();
            double index=.05*(values.length-1);
            int lo=(int)index;
            double f=index-lo;
            cutoff=values[lo]==values[lo+1]?values[lo]:(1-f)*values[lo]+f*values[lo+1];
        }
        Map<String,Integer> index=new HashMap<>();
        for (int i=0;i<groups.size();i++) index.put(groups.get(i),i);
        double[][] result=new double[groups.size()][groups.size()];
        for (var pair:x.entries.entrySet()) {
            var edge=pair.getKey();
            if ((selection==null || selection.equals(edge.interaction)) && pair.getValue()>cutoff)
                result[index.get(edge.sender)][index.get(edge.receiver)]+=pair.getValue();
        }
        return result;
    }

    private static double total(double[][] array) {
        return Arrays.stream(array).mapToDouble(row->Arrays.stream(row).sum()).sum();
    }

    private static void compare(Map<String,String> o,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        Tensor a=read(path(o,"matrix")), b=read(path(o,"matrix-b"));
        if (!a.groups.equals(b.groups) || !a.pairs.equals(b.pairs))
            throw new IOException("Match cell groups and interaction IDs across both inputs");
        if (a.raw!=b.raw) throw new IOException("Match permutation settings before comparing networks");
        if (a.raw) w.add("Comparing unfiltered scores. These edges have no permutation evidence.");
        if (!a.untested.equals(b.untested))
            w.add("Missing gene groups differ. Zeros for unavailable interactions can shift the contrast. Match feature coverage before interpretation.");
        String interaction=o.get("interaction");
        if (interaction!=null && !a.pairs.contains(interaction)) throw new IOException("Unknown interaction "+interaction);
        List<String> groups=new ArrayList<>(a.groups);
        double[][] left=aggregate(a,interaction,groups),right=aggregate(b,interaction,groups);
        double sumA=total(left), sumB=total(right);
        if (sumA<=0 || sumB<=0 || !Double.isFinite(sumA/sumB))
            throw new IOException("Both selected networks need positive total weight. Check coverage and filtering");
        double scale=sumA/sumB;
        double[] incoming=new double[groups.size()];
        try (var net=output(dir,"contrast.tsv","sender","receiver","first","second","scaled_second","difference");
             var byGroup=output(dir,"groups.tsv","group","outgoing_difference","incoming_difference")) {
            double[] outgoing=new double[groups.size()];
            for (int i=0;i<groups.size();i++) for (int j=0;j<groups.size();j++) {
                double value=scale*right[i][j], diff=value-left[i][j];
                if (!Double.isFinite(diff)) throw new IOException("Nonfinite contrast. Check both network totals");
                outgoing[i]+=diff; incoming[j]+=diff;
                net.printRecord(groups.get(i),groups.get(j),left[i][j],right[i][j],value,diff);
            }
            for (int i=0;i<groups.size();i++) byGroup.printRecord(groups.get(i),outgoing[i],incoming[i]);
        }
        m.put("first_sum",sumA); m.put("second_sum",sumB); m.put("second_multiplier",scale);
        m.put("interactions",interaction==null?a.pairs.size():1);
        w.add("Differences are scaled second minus first. Confirm compatible preprocessing, coverage and permutation settings. These descriptive contrasts do not test significance.");
    }
}
