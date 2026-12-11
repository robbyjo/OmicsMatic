/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** NS-Forest marker scoring from source-ranked one-versus-rest random-forest features. */
final class NSForestNative {
    private NSForestNative() {}

    static final String HELP = "select --expression CELLS.tsv --ranks RANKS.tsv [--top-genes 15 --binary-genes 10 "
            + "--evaluate-genes 6 --beta 0.5] --out NEW";
    static final String SCORE_HELP = "score --expression CELLS.tsv --panels PANELS.tsv [--beta 0.5] --out NEW";
    private record Candidate(String gene, int rank, double importance, Integer binaryRank) {}
    private record Scored(Candidate candidate, double median, double binary) {}
    private record Params(int top, int binary, int evaluate, double beta) {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !Set.of("--no-log","--no-config").contains(s)).toArray(String[]::new);
        if (args.length == 0 || Arrays.stream(args).anyMatch(s -> Set.of("-h","--help","help").contains(s))) {
            out.println("nsforest " + HELP);
            out.println("nsforest " + SCORE_HELP);
            out.println("Panels TSV: cluster, gene. Score evaluates the exact supplied panel as one conjunction.");
            out.println("Expression TSV: cell_id, cluster and numeric gene columns. Use labeled cells and finite expression values.");
            out.println("Ranks TSV: cluster, rank, gene, importance. Use one-based descending forest importance ranks. "
                    + "Optional binary_rank resolves tied binary scores in reported source order.");
            out.println("Evaluates at most 15 genes per cluster. Inputs may be gzip compressed. One row per marker, "
                    + "fitted threshold and tested conjunction is written to the output.");
            return 0;
        }
        boolean scorePanel = args[0].equals("score");
        if (!scorePanel && !args[0].equals("select")) { err.println("FAIL2. See nsforest --help."); return 2; }
        try {
            var allowed = scorePanel ? Set.of("expression","panels","out","beta") : Set.of("expression","ranks","out",
                    "top-genes","binary-genes","evaluate-genes","beta");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("NSForest",args[0],opts,out,err,(work,manifest,warnings) -> {
                double beta = FollowupSupport.number(opts,"beta",0.5);
                if (beta < 0 || !Double.isFinite(beta * beta)) throw new IOException("Use a nonnegative beta with a finite square");
                Path expression = Path.of(FollowupSupport.required(opts,"expression"));
                manifest.put("expression_sha256", FollowupSupport.hash(expression));
                manifest.put("beta", beta);
                manifest.put("source", "P096 Zenodo 13321265 Script 15");
                if (scorePanel) {
                    Path panels=Path.of(FollowupSupport.required(opts,"panels"));
                    manifest.put("panels_sha256", FollowupSupport.hash(panels));
                    scoreKnown(expression,panels,beta,work,manifest);
                    return;
                }
                Params params = new Params(FollowupSupport.integer(opts,"top-genes",15,1,Integer.MAX_VALUE),
                        FollowupSupport.integer(opts,"binary-genes",10,1,Integer.MAX_VALUE),
                        FollowupSupport.integer(opts,"evaluate-genes",6,1,15), beta);
                Path ranks = Path.of(FollowupSupport.required(opts,"ranks"));
                manifest.put("ranks_sha256", FollowupSupport.hash(ranks));
                var selected = readRanks(ranks, params.top);
                Set<String> used = new LinkedHashSet<>();
                selected.values().forEach(candidates -> candidates.forEach(c -> used.add(c.gene)));
                var data = readData(expression, used);
                if (!data.members.keySet().containsAll(selected.keySet())) throw new IOException("A ranked cluster has no expression observations");
                manifest.put("cells", data.rows.size());
                manifest.put("all_expression_clusters", data.members.size());
                manifest.put("ranked_clusters", selected.size());
                manifest.put("loaded_candidate_genes", used.size());
                evaluate(data,selected,params,work,warnings);
            });
        } catch (IllegalArgumentException ex) { err.println("FAIL2. " + ex.getMessage() + ". See nsforest " + args[0] + " --help."); return 2; }
    }

    private static void scoreKnown(Path expression,Path panel,double beta,Path work,Map<String,Object> manifest) throws IOException {
        var panels=new TreeMap<String,LinkedHashSet<String>>();
        var used=new LinkedHashSet<String>();
        try (var csv=input(panel)) {
            header(csv,List.of("cluster","gene"));
            for (var row:csv) {
                width(row);
                String cluster=row.get("cluster"), gene=row.get("gene");
                if (cluster.isBlank() || gene.isBlank() || gene.contains("&")) throw new IOException("Invalid cluster or gene in panel");
                if (!panels.computeIfAbsent(cluster,k->new LinkedHashSet<>()).add(gene))
                    throw new IOException("Duplicate gene "+gene+" in panel "+cluster);
                used.add(gene);
            }
        }
        if (panels.isEmpty()) throw new IOException("Supply at least one cluster and gene");
        Data data=readData(expression,used);
        manifest.put("cells",data.rows.size()); manifest.put("all_expression_clusters",data.members.size());
        manifest.put("panels",panels.size()); manifest.put("loaded_panel_genes",used.size());
        try (var results=VariantScoreAnalysis.output(work,"results.tsv","clusterName","clusterSize","f_score","PPV","TN","FP","FN","TP","marker_count","NSForest_markers");
             var stumps=VariantScoreAnalysis.output(work,"stumps.tsv","clusterName","gene","threshold")) {
            for (var entry:panels.entrySet()) {
                String cluster=entry.getKey();
                if (!data.members.containsKey(cluster)) throw new IOException("No cells in panel cluster "+cluster);
                BitSet truth=new BitSet(), predicted=new BitSet();
                data.members.get(cluster).forEach(truth::set); predicted.set(0,data.rows.size());
                for (String gene:entry.getValue()) {
                    var stump=NSForestStumps.fit(gene,data.rows,data.genes.get(gene),truth);
                    stumps.printRecord(cluster,gene,stump.threshold());
                    predicted.and(stump.high());
                }
                var c=NSForestStumps.metrics(predicted,truth,data.rows.size(),beta);
                results.printRecord(cluster,truth.cardinality(),c.f(),c.ppv(),c.tn(),c.fp(),c.fn(),c.tp(),
                        entry.getValue().size(),String.join("&",entry.getValue()));
            }
        }
    }

    private static CSVParser input(Path file) throws IOException {
        var reader = FollowupSupport.textReader(file);
        try {
            return CSVFormat.RFC4180.builder().setDelimiter('\t').setHeader().setSkipHeaderRecord(true).get().parse(reader);
        } catch (IOException | RuntimeException ex) { reader.close(); throw ex; }
    }

    private static void header(CSVParser csv, Collection<String> required) throws IOException {
        List<String> names = csv.getHeaderNames();
        if (names.size() != new HashSet<>(names).size() || names.stream().anyMatch(String::isBlank))
            throw new IOException("Expected unique nonempty TSV column names");
        for (String field : required) if (!names.contains(field)) throw new IOException("Missing TSV column " + field);
    }

    private static void width(CSVRecord row) throws IOException {
        if (!row.isConsistent()) throw new IOException("Inconsistent number of columns at TSV data row " + row.getRecordNumber());
    }

    private static Map<String,List<Candidate>> readRanks(Path file, int top) throws IOException {
        Map<String,List<Candidate>> result = new TreeMap<>();
        try (var csv = input(file)) {
            header(csv,List.of("cluster","rank","gene","importance"));
            for (var row : csv) {
                width(row);
                String cluster = row.get("cluster"), gene = row.get("gene");
                int rank = Integer.parseInt(row.get("rank"));
                double importance = Double.parseDouble(row.get("importance"));
                if (cluster.isBlank() || gene.isBlank() || gene.contains("&") || rank < 1 || importance < 0 || !Double.isFinite(importance))
                    throw new IOException("Invalid cluster, gene, rank or importance at row " + row.getRecordNumber());
                Integer tied = row.isMapped("binary_rank") && !row.get("binary_rank").isBlank() ? Integer.valueOf(row.get("binary_rank")) : null;
                if (tied != null && tied < 1) throw new IOException("binary_rank must be positive");
                result.computeIfAbsent(cluster,k -> new ArrayList<>()).add(new Candidate(gene,rank,importance,tied));
            }
        }
        if (result.isEmpty()) throw new IOException("Supply at least one ranked cluster");
        for (var entry : result.entrySet()) {
            var values = entry.getValue();
            values.sort(Comparator.comparingInt(Candidate::rank));
            var seen = new HashSet<String>();
            for (int i = 0; i < values.size(); i++) {
                Candidate c = values.get(i);
                if (c.rank != i + 1 || !seen.add(c.gene) || i > 0 && c.importance > values.get(i-1).importance)
                    throw new IOException("Expected unique contiguous RF ranks, unique genes and descending importance in " + entry.getKey());
            }
            if (values.size() > top) values.subList(top,values.size()).clear();
        }
        return result;
    }

    private record Data(Map<String,Integer> genes, List<double[]> rows, Map<String,List<Integer>> members) {}

    private static Data readData(Path path, Set<String> used) throws IOException {
        var genes = new LinkedHashMap<String,Integer>();
        for (String name : used) {
            if (Set.of("cell_id","cluster").contains(name)) throw new IOException("Gene conflicts with reserved metadata column " + name);
            genes.put(name,genes.size());
        }
        var rows = new ArrayList<double[]>();
        Map<String,List<Integer>> members = new TreeMap<>();
        var ids = new HashSet<String>();
        try (var csv = input(path)) {
            header(csv,List.of("cell_id","cluster")); header(csv,genes.keySet());
            var headerMap = csv.getHeaderMap();
            int[] columns = genes.keySet().stream().mapToInt(headerMap::get).toArray();
            for (var r : csv) {
                width(r);
                String id=r.get("cell_id"), cluster=r.get("cluster");
                if (id.isBlank() || cluster.isBlank() || !ids.add(id)) throw new IOException("Duplicate or missing cell ID, or missing cluster at " + r.getRecordNumber());
                double[] values = new double[columns.length];
                for (int j=0; j<columns.length; j++) {
                    values[j] = Double.parseDouble(r.get(columns[j]));
                    if (!Double.isFinite(values[j]) || !Float.isFinite((float)values[j]))
                        throw new IOException("Expected a finite scikit-learn float32-compatible expression value at cell " + id);
                }
                members.computeIfAbsent(cluster,k->new ArrayList<>()).add(rows.size()); rows.add(values);
            }
        }
        if (members.size() < 2) throw new IOException("One-versus-rest selection needs at least two represented expression clusters");
        return new Data(genes,rows,members);
    }

    private static Map<String,double[]> medians(Data data) {
        var result = new TreeMap<String,double[]>();
        for (var cluster : data.members.entrySet()) {
            double[] medians = new double[data.genes.size()];
            double[] group = new double[cluster.getValue().size()];
            for (int j=0; j<medians.length; j++) {
                for (int i=0; i<group.length; i++) group[i] = data.rows.get(cluster.getValue().get(i))[j];
                Arrays.sort(group);
                int mid = group.length/2;
                medians[j] = group.length % 2 == 1 ? group[mid] : (group[mid-1] + group[mid])/2;
            }
            result.put(cluster.getKey(),medians);
        }
        return result;
    }

    private static List<Scored> score(Data data, Map<String,double[]> medians, String cluster,
                                      List<Candidate> candidates, List<String> warnings) throws IOException {
        var positive = new ArrayList<Scored>();
        for (Candidate candidate : candidates) {
            int gene = data.genes.get(candidate.gene);
            double target = medians.get(cluster)[gene];
            if (target <= 0) continue;
            double sum = 0;
            for (double[] group : medians.values()) sum += Math.max(0, 1 - group[gene]/target);
            positive.add(new Scored(candidate,target,sum/(medians.size()-1)));
        }
        positive.sort(Comparator.comparingDouble(Scored::binary).reversed());
        boolean unresolved = false;
        for (int begin=0; begin < positive.size();) {
            int end=begin+1;
            while (end<positive.size() && Double.compare(positive.get(end).binary,positive.get(begin).binary)==0) end++;
            if (end-begin>1) {
                var tied=positive.subList(begin,end);
                long supplied=tied.stream().filter(v->v.candidate.binaryRank!=null).count();
                if (supplied==0) unresolved=true;
                else {
                    if (supplied!=tied.size() || tied.stream().map(v->v.candidate.binaryRank).distinct().count()!=tied.size())
                        throw new IOException("Supply unique binary_rank values for every member of the tied score group in " + cluster);
                    tied.sort(Comparator.comparingInt(v->v.candidate.binaryRank));
                }
            }
            begin=end;
        }
        if (unresolved) warnings.add("Binary scores tied in " + cluster + ". RF input rank broke ties. Supply binary_rank from the source run for exact tie order.");
        return positive;
    }

    private static void evaluate(Data data,Map<String,List<Candidate>> ranked,Params params,Path dir,List<String> warnings) throws IOException {
        var medians=medians(data);
        try (var binary=VariantScoreAnalysis.output(dir,"binary.tsv","clusterName","binary_genes","rf_feature_importance","cluster_median","binary_score","rf_rank","binary_rank");
             var results=VariantScoreAnalysis.output(dir,"results.tsv","clusterName","clusterSize","f_score","PPV","TN","FP","FN","TP","marker_count","NSForest_markers");
             var markers=VariantScoreAnalysis.output(dir,"markers.tsv","clusterName","markerGene","score");
             var thresholds=VariantScoreAnalysis.output(dir,"stumps.tsv","clusterName","gene","threshold");
             var combinations=VariantScoreAnalysis.output(dir,"combinations.tsv","clusterName","genes","f_score","PPV","TN","FP","FN","TP")) {
            for (var entry : ranked.entrySet()) {
                String cluster=entry.getKey();
                List<Scored> scores=score(data,medians,cluster,entry.getValue(),warnings);
                if (scores.isEmpty()) {
                    warnings.add("Skipped " + cluster + " because no ranked gene had positive target median. Check the source feature ranking.");
                    continue;
                }
                for (int i=0; i<Math.min(scores.size(),params.binary); i++) {
                    Scored s=scores.get(i);
                    binary.printRecord(cluster,s.candidate.gene,s.candidate.importance,s.median,s.binary,s.candidate.rank,i+1);
                }
                BitSet truth=new BitSet();
                data.members.get(cluster).forEach(truth::set);
                var tests=new ArrayList<NSForestStumps.Stump>();
                for (int i=0; i<Math.min(params.evaluate,scores.size()); i++) {
                    String name=scores.get(i).candidate.gene;
                    var stump=NSForestStumps.fit(name,data.rows,data.genes.get(name),truth);
                    tests.add(stump);
                    thresholds.printRecord(cluster,name,stump.threshold());
                }
                var best=NSForestStumps.best(tests,truth,data.rows.size(),params.beta,cluster,combinations);
                var c=best.counts();
                results.printRecord(cluster,truth.cardinality(),c.f(),c.ppv(),c.tn(),c.fp(),c.fn(),c.tp(),
                        best.genes().size(),String.join("&",best.genes()));
                for (String gene:best.genes()) markers.printRecord(cluster,gene,c.f());
            }
        }
    }
}
