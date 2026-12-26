/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.WebGestalt.*;

final class WebGestaltCli {
    private WebGestaltCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                Set.of("input","id-column","score-column","gmt","out","min-size","max-size","permutations",
                       "seed","save-permutations","engine","rscript","timeout"));
        return VariantScoreAnalysis.execute("perseus","webgestalt",opts,out,err,
                (dir,m,w) -> analyze(opts,dir,m,w));
    }

    private static String label(String s) throws IOException {
        if (s.isBlank() || !s.strip().equals(s) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonblank identifiers without surrounding whitespace or controls");
        return s;
    }

    private static List<Gene> readGenes(Path file, String id, String score) throws IOException {
        if (id.equals(score)) throw new IOException("Choose separate identifier and score columns");
        var genes = new ArrayList<Gene>();
        var seen = new HashSet<String>();
        try (var rows = open(file,id,score)) {
            for (var row : rows) {
                String gene = label(field(row,id));
                if (!seen.add(gene)) throw new IOException("Duplicate identifier. Resolve mappings before ranking: " + gene);
                double value = number(field(row,score),score);
                genes.add(new Gene(gene,value == 0 ? 0 : value));
            }
        }
        if (genes.isEmpty()) throw new IOException("Supply a complete ranking with measured scores");
        genes.sort(Comparator.comparingDouble(Gene::score).reversed());
        return genes;
    }

    private static List<Term> readSets(Path file, List<Gene> genes, int min, int max,
                                       Path dir, List<String> warnings) throws IOException {
        var index = new HashMap<String,Integer>();
        for (int i=0; i<genes.size(); i++) index.put(genes.get(i).id(),i);
        var terms = new ArrayList<Term>();
        var seen = new HashSet<String>();
        long duplicates = 0;
        try (var reader = FollowupSupport.textReader(file);
             var audit = output(dir,"sets.tsv","set","unique_ids","matched","duplicates","status")) {
            String line;
            while ((line=reader.readLine()) != null) {
                String[] fields = line.split("\t",-1);
                if (fields.length < 3) throw new IOException("Expected a GMT name, description and members");
                String name = label(fields[0]);
                if (!seen.add(name)) throw new IOException("Duplicate GMT set " + name);
                var unique = new HashSet<String>();
                for (int j=2; j<fields.length; j++) unique.add(label(fields[j]));
                int dup = fields.length-2-unique.size();
                duplicates += dup;
                int[] matches = unique.stream().map(index::get).filter(Objects::nonNull)
                        .mapToInt(Integer::intValue).sorted().toArray();
                String status = matches.length == genes.size() ? "all_rows"
                        : matches.length < min ? "too_small" : matches.length > max ? "too_large" : "tested";
                if (status.equals("tested")) terms.add(new Term(name,matches));
                audit.printRecord(name,unique.size(),matches.length,dup,status);
            }
        }
        if (terms.isEmpty()) throw new IOException("No eligible sets. Check ID types, GMT and overlap limits");
        if (terms.size() < seen.size()) warnings.add("Excluded " + (seen.size()-terms.size()) +
                " sets by matched size. Review sets.tsv and identifier coverage.");
        if (duplicates > 0) warnings.add("Removed " + duplicates + " duplicate memberships within sets. Review sets.tsv.");
        return terms;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        Pin input = input(opts,"input"), gmt = input(opts,"gmt");
        int min = positive(opts.getOrDefault("min-size","10"),"min-size");
        int max = positive(opts.getOrDefault("max-size","500"),"max-size");
        int draws = positive(opts.getOrDefault("permutations","1000"),"permutations");
        if (min < 3 || min > max) throw new IOException("Use 3 <= --min-size <= --max-size");
        String engine = opts.getOrDefault("engine","java");
        boolean external = switch (engine) {
            case "java" -> false;
            case "webgestaltr" -> true;
            default -> throw new IOException("Choose --engine java or webgestaltr");
        };
        if (external && (opts.containsKey("seed") || opts.containsKey("save-permutations")))
            throw new IOException("WebGestaltR chooses its own shuffles. Remove --seed and --save-permutations");
        if (!external && (opts.containsKey("rscript") || opts.containsKey("timeout")))
            throw new IOException("Use --rscript and --timeout only with --engine webgestaltr");
        String id = opts.getOrDefault("id-column","gene"), score = opts.getOrDefault("score-column","score");
        List<Gene> genes = readGenes(input.path(),id,score);
        List<Term> sets = readSets(gmt.path(),genes,min,max,dir,warnings);
        if ((long)sets.size()*draws > 10_000_000L || (long)draws*genes.size() > 500_000_000L)
            throw new IOException("Reduce permutation count. Limit 10 million set draws and 500 million rank shuffles");
        double[] weights = weights(genes);
        Walk[] walks = new Walk[sets.size()];
        for (int i=0; i<sets.size(); i++) walks[i] = observed(genes,weights,sets.get(i));
        int ties = 0;
        try (var ranked = output(dir,"ranking.tsv","gene","score")) {
            for (int i=0; i<genes.size(); i++) {
                Gene g = genes.get(i);
                ranked.printRecord(g.id(),g.score());
                if (i > 0 && genes.get(i-1).score() == g.score()) ties++;
            }
        }
        if (ties > 0) warnings.add(ties + " tied positions retain input order. Check the ranking before interpretation.");
        m.put("engine",engine);
        m.put("ranked_rows",genes.size());
        m.put("id_column",id);
        m.put("score_column",score);
        m.put("input_sha256",input.sha256());
        m.put("gmt_sha256",gmt.sha256());
        m.put("min_size",min);
        m.put("max_size",max);
        m.put("permutations",draws);
        m.put("tested_sets",sets.size());
        m.put("weight_exponent",1);
        Result[] results;
        if (external) {
            results = upstream(opts,dir,genes,sets,min,max,draws,walks,warnings);
            m.put("webgestaltr_version","1.0.1");
        } else {
            long seed = Long.parseLong(FollowupSupport.required(opts,"seed"));
            boolean save = switch (opts.getOrDefault("save-permutations","no")) {
                case "yes" -> true;
                case "no" -> false;
                default -> throw new IOException("Choose --save-permutations yes or no");
            };
            m.put("seed",seed);
            m.put("permutations_saved",save);
            try (var writer = save ? Files.newBufferedWriter(dir.resolve("permutations.tsv")) : null) {
                results = fit(weights,sets,walks,draws,seed,save ? order -> {
                    for (int i=0; i<order.length; i++) {
                        if (i>0) writer.write('\t');
                        writer.write(Integer.toString(order[i]+1));
                    }
                    writer.newLine();
                } : null,warnings);
            }
        }
        int passing = 0;
        try (var table = output(dir,"results.tsv","set","size","es","nes","p","fdr","peak","leading_edge","pass");
             var edge = output(dir,"leading.tsv","set","rank","gene")) {
            for (int i=0; i<sets.size(); i++) {
                Term t = sets.get(i);
                Walk w = walks[i];
                Result r = results[i];
                if (!Double.isFinite(r.es()) || Math.abs(w.es()-r.es())>1e-10 || !Double.isFinite(r.nes())
                        || !(r.p()>=0 && r.p()<=1 && r.fdr()>=0 && r.fdr()<=1))
                    throw new IOException("Unexpected or inconsistent enrichment statistics for " + t.name());
                boolean pass = r.fdr() < .05;
                if (pass) passing++;
                table.printRecord(t.name(),t.members().length,r.es(),r.nes(),r.p(),r.fdr(),w.peak(),w.leading(),pass);
                for (int j : t.members()) if (w.es()>0 ? j+1<=w.peak() : j+1>=w.peak())
                    edge.printRecord(t.name(),j+1,genes.get(j).id());
            }
        }
        m.put("passing_sets",passing);
        if (passing == 0) warnings.add("No set passed FDR < 0.05. Review the complete results and permutation count.");
        warnings.add("Check the full ranking, ID mapping and GMT release. A zero empirical probability has finite resolution. "
                + "Use leading.tsv for exact IDs. The historical WebGestalt settings are unknown.");
        input.check();
        gmt.check();
    }

    // Only numbers cross the process boundary. Synthetic IDs keep symbols and
    // user-supplied names out of R code, identifiers and process arguments.
    private static final String SCRIPT = """
            args <- as.numeric(commandArgs(trailingOnly=TRUE))
            if (!requireNamespace("WebGestaltR", quietly=TRUE) ||
                packageVersion("WebGestaltR") != "1.0.1") quit(status=3)
            Sys.setenv(RAYON_NUM_THREADS="1")
            scores <- scan("scores.txt", quiet=TRUE)
            sets <- strsplit(readLines("sets.txt"), " ", fixed=TRUE)
            keys <- paste0("t",seq_along(sets))
            input <- data.frame(id=paste0("g",seq_along(scores)), score=scores)
            for (i in seq_along(sets))
                input[[keys[i]]] <- as.numeric(seq_along(scores) %in% as.integer(sets[[i]]))
            fit <- WebGestaltR::swGsea(input, thresh_type="val", thresh=0.9,
                min_set_size=args[1], max_set_size=args[2], perms=args[3], p=1, nThreads=1)
            tab <- fit$Enrichment_Results
            sums <- fit$Running_Sums
            stopifnot(setequal(keys,rownames(tab)),setequal(keys,colnames(sums)),
                      identical(rownames(sums),input$id))
            tab <- tab[keys,c("ES","NES","p_val","fdr")]
            tab$peak <- vapply(keys,function(k) which.max(abs(sums[,k])),integer(1))
            options(digits=17)
            write.table(tab,"scores.tsv",sep="\\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
            """;

    private static Result[] upstream(Map<String,String> opts, Path dir, List<Gene> genes, List<Term> sets,
                                     int min, int max, int draws, Walk[] walks, List<String> warnings) throws Exception {
        if (sets.size() < 2) throw new IOException("WebGestaltR 1.0.1 needs at least two eligible sets");
        if ((long)sets.size()*genes.size() > 10_000_000L)
            throw new IOException("Reduce the GMT collection. The R adapter allows 10 million dense entries");
        int timeout = positive(opts.getOrDefault("timeout","600"),"timeout");
        Path scratch = Files.createDirectory(dir.resolve("runtime"));
        try {
            Files.writeString(scratch.resolve("run.R"),SCRIPT);
            try (var writer = Files.newBufferedWriter(scratch.resolve("scores.txt"))) {
                for (Gene g : genes) {
                    writer.write(Double.toString(g.score()));
                    writer.newLine();
                }
            }
            try (var writer = Files.newBufferedWriter(scratch.resolve("sets.txt"))) {
                for (Term term : sets) {
                    var line = new StringJoiner(" ");
                    for (int j : term.members()) line.add(Integer.toString(j+1));
                    writer.write(line.toString());
                    writer.newLine();
                }
            }
            Path log = scratch.resolve("runtime.log");
            int exit = process(List.of(opts.getOrDefault("rscript","Rscript"),"--vanilla","run.R",
                    Integer.toString(min),Integer.toString(max),Integer.toString(draws)),log,scratch,timeout);
            if (exit == 3) throw new VariantScoreAnalysis.Unavailable(
                    "Install WebGestaltR 1.0.1 with its dependencies and check R_LIBS and --rscript");
            if (exit != 0) throw new IOException("WebGestaltR failed. Check R, memory and input sizes. " + diagnostic(log));
            List<String> rows = Files.readAllLines(scratch.resolve("scores.tsv"));
            if (rows.size() != sets.size()) throw new IOException("Unexpected WebGestaltR set count");
            Result[] results = new Result[sets.size()];
            for (int i=0; i<rows.size(); i++) {
                String[] r = rows.get(i).split("\t",-1);
                if (r.length != 5 || Integer.parseInt(r[4]) != walks[i].peak())
                    throw new IOException("Inconsistent WebGestaltR peak. Check rank ties and input precision");
                results[i] = new Result(number(r[0],"ES"),number(r[1],"NES"),number(r[2],"P"),number(r[3],"FDR"));
            }
            warnings.add("WebGestaltR 1.0.1 uses independent random shuffles. NES, P and FDR vary between runs. "
                    + "Use --engine java with an explicit --seed for reproducible permutations.");
            return results;
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }
}
