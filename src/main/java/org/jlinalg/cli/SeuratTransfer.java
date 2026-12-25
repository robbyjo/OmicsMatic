/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.singlecell.*;
import org.jlinalg.singlecell.SeuratTransferWeights.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native single-reference Seurat transfer from projected coordinates or a scored anchor set. */
final class SeuratTransfer {
    private SeuratTransfer() {}

    record Matrix(List<String> ids, List<String> header, double[][] data) {}
    private record Labels(List<String> ids, List<String> names, int[] codes) {}
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(args,Set.of("query","labels","values","reference","anchors",
                "neighbors","k-anchor","k-score","l2","k-weight","sd-weight","minimum-score","comparison","out",
                "projection","pca","dims","components","features","sct-model","depths","reference-pcs","loadings"));
        return VariantScoreAnalysis.execute("seurat-groups","transfer",opts,out,err,
                (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        boolean discover = opts.containsKey("reference");
        if (discover == opts.containsKey("anchors"))
            throw new IOException("Supply either --reference or --anchors");
        if (!discover && (opts.containsKey("k-anchor") || opts.containsKey("k-score") || opts.containsKey("l2")))
            throw new IOException("Use --k-anchor, --k-score and --l2 only when finding anchors with --reference");
        String cmp = opts.get("comparison");
        boolean decide = opts.containsKey("minimum-score");
        if (decide != (cmp!=null) || (decide && !Set.of("gt","ge").contains(cmp)))
            throw new IOException("Specify --minimum-score and --comparison gt or ge together");
        double limit = FollowupSupport.number(opts,"minimum-score",0);
        if (!(limit>=0 && limit<=1)) throw new IOException("Use a minimum score in [0,1]");
        double sd = FollowupSupport.number(opts,"sd-weight",1);
        var pins = new LinkedHashMap<String,Pin>();
        var hashes = new LinkedHashMap<String,String>();
        boolean project = opts.containsKey("projection");
        SeuratTransferProjectionCli.validate(opts,discover);
        for (String key : List.of("query","labels","reference","anchors","neighbors","values",
                                 "features","sct-model","depths","reference-pcs","loadings")) {
            if (project && (key.equals("query") || key.equals("reference"))) continue;
            if (!opts.containsKey(key) && !key.equals("query") && !key.equals("labels")) continue;
            Pin p = input(opts,key);
            for (Pin prev : pins.values()) if (Files.isSameFile(prev.path(),p.path()))
                throw new IOException("Supply a separate file for --"+key);
            pins.put(key,p);
        }
        Labels labels = readLabels(pins.get("labels"));
        var projection = project ? SeuratTransferProjectionCli.run(opts,dir,pins,manifest,warnings) : null;
        pins.forEach((key,pin) -> hashes.put(key,pin.sha256()));
        Matrix q = project ? projection.query() : matrix(pins.get("query"));
        manifest.put("input_sha256",hashes);
        Matrix values = null;
        if (pins.containsKey("values")) {
            values = matrix(pins.get("values"));
            if (!labels.ids.equals(values.ids)) throw new IOException("Match --values rows to --labels in reference order");
        }
        int n = q.ids.size();
        int k = FollowupSupport.integer(opts,"k-weight",50,2,n);
        if ((long)n*k>Integer.MAX_VALUE-8L) throw new IOException("Neighbor count exceeds array capacity");
        Anchor[] anchors;
        if (discover) {
            Matrix ref = project ? projection.reference() : matrix(pins.get("reference"));
            if (!labels.ids.equals(ref.ids)) throw new IOException("Match --reference rows to --labels in reference order");
            if (!ref.header.equals(q.header)) throw new IOException("Match ordered coordinate columns in --reference and --query");
            int max = Math.min(ref.ids.size(),n)-1;
            int ka = FollowupSupport.integer(opts,"k-anchor",5,1,max);
            int ks = FollowupSupport.integer(opts,"k-score",30,1,max);
            boolean l2 = FollowupSupport.bool(opts,"l2",true);
            anchors = SeuratAnchors.find(ref.data,q.data,ka,ks,l2);
            manifest.put("k_anchor",ka);
            manifest.put("k_score",ks);
            manifest.put("l2_for_discovery",l2);
            warnings.add("Use a single shared projected space. Exact mutual ranks can differ from approximate search"
                    +" or tied RANN ranks. Supply --anchors to retain the original pairs and scores.");
        } else anchors = readAnchors(pins.get("anchors"),labels.ids,q.ids);
        boolean supplied = pins.containsKey("neighbors");
        Neighbor[][] ranked = supplied ? readRanks(pins.get("neighbors"),q,k)
                : SeuratAnchors.neighbors(q.data,anchors,k);
        Result result = SeuratTransferWeights.transfer(labels.codes,labels.names.size(),
                values==null ? null : values.data,anchors,ranked,sd);
        for (Pin pin : pins.values()) pin.check();
        manifest.put("profile","Seurat 5.6.0 ordinary TransferData");
        manifest.put("anchor_source",discover ? "mutual-unfiltered" : "supplied");
        manifest.put("weight_search",supplied ? "supplied" : "exhaustive-float");
        manifest.put("reference_cells",labels.ids.size());
        manifest.put("query_cells",n);
        manifest.put("dimensions",q.header.size()-1);
        manifest.put("anchor_pairs",anchors.length);
        manifest.put("anchored_query_cells",Arrays.stream(anchors).mapToInt(Anchor::query).distinct().count());
        manifest.put("class_count",labels.names.size());
        manifest.put("k_weight",k);
        manifest.put("sd_weight",sd);
        manifest.put("positive_weights",result.rows().length);
        if (decide) {
            manifest.put("minimum_score",limit);
            manifest.put("comparison",cmp);
        }
        warnings.add(supplied ? "Check the original search settings and rank order. Supplied neighbors determine the weights."
                : "Weights use exhaustive Euclidean search on the original query coordinates."
                +" For the original Annoy ranking supply --neighbors with its recorded distances.");
        warnings.add("Scores summarize transferred reference labels. Check class order, missing weight and ties before"
                +" interpreting predictions. No score filter is applied to predictions.tsv.");
        write(dir,q,labels,anchors,ranked,result,values,cmp,limit,manifest,warnings);
    }

    private static String text(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use nonempty identifiers and labels without padding or control characters");
        return s;
    }

    private static void columns(CSVParser table,String... required) throws IOException {
        List<String> names = table.getHeaderNames();
        if (!names.equals(List.of(required)))
            throw new IOException("Expected ordered columns "+List.of(required));
    }

    private static String id(CSVRecord row, Set<String> seen) throws IOException {
        String cell = text(field(row,"cell"));
        if (!seen.add(cell)) throw new IOException("Duplicate cell "+cell);
        return cell;
    }

    static Matrix matrix(Pin pin) throws IOException { return matrix(pin, "cell"); }

    static Matrix matrix(Pin pin, String axis) throws IOException {
        var cells = new LinkedHashSet<String>();
        var data = new ArrayList<double[]>();
        try (var table = open(pin.path(),TSV,axis)) {
            List<String> names = table.getHeaderNames();
            if (!names.get(0).equals(axis) || names.size()<2)
                throw new IOException("Start a numeric matrix with "+axis+" and one or more named columns");
            for (String name : names) text(name);
            for (var row : table) {
                String key = text(field(row,axis));
                if (!cells.add(key)) throw new IOException("Duplicate "+axis+" "+key);
                double[] v = new double[names.size()-1];
                for (int j=0;j<v.length;j++) v[j] = number(row.get(j+1),names.get(j+1));
                data.add(v);
            }
            if (cells.isEmpty()) throw new IOException("Supply matrix rows in "+pin.path());
            return new Matrix(List.copyOf(cells),names,data.toArray(double[][]::new));
        }
    }

    private static Labels readLabels(Pin pin) throws IOException {
        var cells = new LinkedHashSet<String>();
        var classes = new LinkedHashMap<String,Integer>();
        var codes = new ArrayList<Integer>();
        try (var table = open(pin.path(),TSV,"cell","label")) {
            columns(table,"cell","label");
            for (var row : table) {
                id(row,cells);
                String label = text(field(row,"label"));
                codes.add(label.equals("NA") ? -1 : classes.computeIfAbsent(label,key -> classes.size()));
            }
        }
        if (classes.isEmpty()) throw new IOException("Supply at least one nonmissing reference label");
        return new Labels(List.copyOf(cells),List.copyOf(classes.keySet()),codes.stream().mapToInt(i->i).toArray());
    }

    private static Map<String,Integer> index(List<String> ids) {
        var m = new HashMap<String,Integer>();
        for (int i=0;i<ids.size();i++) m.put(ids.get(i),i);
        return m;
    }

    private static int lookup(Map<String,Integer> ids, CSVRecord r, String key) throws IOException {
        String name = field(r,key);
        Integer i = ids.get(name);
        if (i==null) throw new IOException("Unknown "+key+" at row "+r.getRecordNumber()+": "+name);
        return i;
    }

    static Anchor[] readAnchors(Pin pin, List<String> references, List<String> queries) throws IOException {
        var ref = index(references);
        var qry = index(queries);
        var result = new ArrayList<Anchor>();
        try (var table = open(pin.path(),TSV,"reference_cell","query_cell","score")) {
            columns(table,"reference_cell","query_cell","score");
            for (var row : table)
                result.add(new Anchor(lookup(ref,row,"reference_cell"),lookup(qry,row,"query_cell"),
                        number(field(row,"score"),"score")));
        }
        return result.toArray(Anchor[]::new);
    }

    static Neighbor[][] readRanks(Pin pin, Matrix query, int k) throws IOException {
        var ids = index(query.ids);
        var result = new Neighbor[query.ids.size()][k];
        int pos = 0;
        try (var table = open(pin.path(),TSV,"cell","rank","anchor_query","distance")) {
            columns(table,"cell","rank","anchor_query","distance");
            for (var row : table) {
                int i = pos/k, r = pos%k;
                if (i>=result.length || lookup(ids,row,"cell")!=i || positive(field(row,"rank"),"rank")!=r+1)
                    throw new IOException("Supply k consecutive one-based ranks per cell in query order");
                int j = lookup(ids,row,"anchor_query");
                double d = number(field(row,"distance"),"distance");
                double sum = 0;
                for (int c=0;c<query.data[i].length;c++) {
                    double delta = (float)query.data[i][c]-(float)query.data[j][c];
                    sum += delta*delta;
                }
                if (!Double.isFinite(sum) || Math.abs(Math.sqrt(sum)-d)>1e-5*Math.max(1e-8,d))
                    throw new IOException("Distance disagrees with query coordinates at row "+row.getRecordNumber());
                result[i][r] = new Neighbor(j,d);
                pos++;
            }
        }
        if (pos!=result.length*k) throw new IOException("Missing query neighbor ranks");
        return result;
    }

    private static void write(Path dir, Matrix q, Labels labels, Anchor[] anchors, Neighbor[][] ranked,
                              Result result, Matrix values, String cmp, double limit,
                              Map<String,Object> manifest, List<String> warnings) throws IOException {
        int ties = 0, noVotes = 0, partial = 0, passing = 0;
        try (var pairs = output(dir,"anchors.tsv","reference_cell","query_cell","score");
             var ranks = output(dir,"neighbors.tsv","cell","rank","anchor_query","distance");
             var sparse = output(dir,"weights.tsv","cell","anchor","weight");
             var scores = output(dir,"scores.tsv","cell","label","score");
             var predicted = output(dir,"predictions.tsv","cell","predicted_label","max_score","missing_weight");
             var decisions = cmp==null ? null : output(dir,"decisions.tsv","cell","passes_score");
             var transferred = values==null ? null : output(dir,"values.tsv",values.header.toArray(String[]::new))) {
            for (Anchor a : anchors)
                pairs.printRecord(labels.ids.get(a.reference()),q.ids.get(a.query()),a.score());
            for (int i=0;i<q.ids.size();i++) {
                String cell = q.ids.get(i);
                for (int j=0;j<ranked[i].length;j++) {
                    Neighbor hit = ranked[i][j];
                    ranks.printRecord(cell,j+1,q.ids.get(hit.query()),hit.distance());
                }
                for (int p=result.pointers()[i];p<result.pointers()[i+1];p++)
                    sparse.printRecord(cell,result.rows()[p]+1,result.weights()[p]);
                double[] row = result.scores()[i];
                int best = ReferenceLabelScores.firstMaximum(row);
                double score = row[best];
                int winners = 0;
                for (int c=0;c<row.length;c++) {
                    scores.printRecord(cell,labels.names.get(c),row[c]);
                    if (row[c]==score) winners++;
                }
                if (winners>1) ties++;
                if (result.missingWeight()[i]>0) partial++;
                if (score==0) noVotes++;
                predicted.printRecord(cell,labels.names.get(best),score,result.missingWeight()[i]);
                if (decisions!=null) {
                    boolean passes = cmp.equals("gt") ? score>limit : score>=limit;
                    if (passes) passing++;
                    decisions.printRecord(cell,passes);
                }
                if (transferred!=null) {
                    Object[] fields = new Object[values.header.size()];
                    fields[0] = cell;
                    for (int j=1;j<fields.length;j++) fields[j] = result.values()[i][j-1];
                    transferred.printRecord(fields);
                }
            }
        }
        manifest.put("tied_maxima",ties);
        manifest.put("queries_with_missing_weight",partial);
        manifest.put("queries_without_labeled_support",noVotes);
        if (cmp!=null) manifest.put("passing_score",passing);
        if (partial>0) warnings.add("WARNING. "+partial+" queries use missing labels. Their weight was not reassigned.");
        if (ties>0) warnings.add("WARNING. "+ties+" tied maxima. The first class in reference order wins.");
        if (noVotes>0) warnings.add("WARNING. "+noVotes+" queries have no labeled support. Discard predictions"
                +" with max_score zero. Their first-class label reflects only the maximum rule.");
    }
}
