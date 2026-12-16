/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Ota et al., P023. Work on the already joined human gene-level table. */
final class BoostRfeCli {
    private BoostRfeCli() {}
    private static final String HELP = """
            boostrfe targets --input JOINED.tsv --out NEW
              Native signed and magnitude responses. Columns ensg, chrom, beta, standard_error.
            boostrfe fit --input JOINED.tsv --python EXE --out NEW
              Add post_mean and other numeric predictors. Keep one row per gene after joining.
              Use chr1 through chr22 and chrX. Set --chromosomes present to fit a subset.
              Default --tree-method hist (CPU), or gpu_hist for CUDA. --timeout 86400.
              P023 scripts retain all features and sum all-fold predictions for every gene.
              For recursive elimination, set --minimum to a smaller positive feature count.
              Review held-out predictions, feature masks and WARNINGS.md before reuse.
            SKIP3. Restore inputs or install the pinned environment. FAIL2. Check data and settings.
            Retry with a new --out. See docs/literature/boostrfe.md for exact interpretation.
            """;

    record Gene(String id, int chromosome, double signed, double magnitude, double weight) {}
    private record Data(List<Gene> genes, List<String> predictors, SortedSet<Integer> chromosomes) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = switch (args[0]) {
                case "targets" -> Set.of("input","out");
                case "fit" -> Set.of("input","out","python","timeout","tree-method","minimum","chromosomes");
                default -> throw new IllegalArgumentException("Choose targets or fit");
            };
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("boostrfe",args[0],o,out,err,(dir,m,w) -> {
                Pin file = input(o,"input");
                boolean fit = args[0].equals("fit");
                m.put("input_sha256",file.sha256());
                Data data = prepare(file.path(),dir,fit);
                file.check();
                m.put("genes",data.genes.size());
                m.put("chromosomes",data.chromosomes.size());
                m.put("source","Ota et al. P023, Zenodo 17174974, paired feature preparation scripts");
                if (fit) fit(data,dir,o,m,w);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See boostrfe --help.");
            return 2;
        }
    }

    static int chromosome(String name) throws IOException {
        if (name.equals("chrX")) return 23;
        if (name.matches("chr([1-9]|1[0-9]|2[0-2])")) return Integer.parseInt(name.substring(3));
        throw new IOException("Use chromosome labels chr1 to chr22 and chrX");
    }

    private static String chr(int i) { return i == 23 ? "chrX" : "chr" + i; }

    private static Data prepare(Path file,Path dir,boolean fit) throws Exception {
        var ids = new HashSet<String>();
        var genes = new ArrayList<Gene>();
        var chroms = new TreeSet<Integer>();
        var ranks = new TreeMap<Double,Integer>();
        List<String> features;
        Set<String> excluded = Set.of("beta","chrom","ensg","hgnc","gene","gene_x","gene_y","standard_error","z");
        try (var t = open(file,"ensg","chrom","beta","standard_error");
             var x = new DataOutputStream(new BufferedOutputStream(fit
                     ? Files.newOutputStream(dir.resolve("matrix.bin")) : OutputStream.nullOutputStream()))) {
            features = t.getHeaderNames().stream().filter(s -> !excluded.contains(s)).toList();
            if (fit && !features.contains("post_mean")) throw new IOException("Include post_mean among the predictors");
            for (String label : features) validateLabel(label);
            for (var row : t) {
                String id = field(row,"ensg");
                validateLabel(id);
                if (!ids.add(id)) throw new IOException("Resolve duplicate ensg at row " + row.getRecordNumber());
                int c = chromosome(field(row,"chrom"));
                double beta = number(field(row,"beta"),"beta"), se = number(field(row,"standard_error"),"standard_error");
                double weight = 1.0 / (se * se);
                double effect = 1000 * beta;
                double corrected = (beta * beta) * 1000 - (se * se) * 1000;
                if (se <= 0 || !Double.isFinite(corrected) || !Float.isFinite((float) effect)
                        || !Float.isFinite((float) weight) || (float) weight <= 0)
                    throw new IOException("Use positive standard errors and representable effects and weights at row " + row.getRecordNumber());
                if (corrected == 0) corrected = 0;
                genes.add(new Gene(id,c,effect,corrected,weight));
                chroms.add(c);
                ranks.put(corrected,0);
                if (fit) for (String f : features) {
                    String raw = field(row,f);
                    double v = raw.equals("NA") ? Double.NaN : number(raw,f);
                    if (Float.isInfinite((float) v)) throw new IOException("Predictor exceeds XGBoost float range at row " + row.getRecordNumber());
                    x.writeDouble(v);
                }
            }
        }
        if (genes.isEmpty()) throw new IOException("Supply one or more genes");
        int rank = 0;
        for (var e : ranks.entrySet()) e.setValue(++rank);
        try (var t = output(dir,"targets.tsv","ensg","chrom","signed","signed_weight","magnitude","magnitude_weight");
             var b = new DataOutputStream(new BufferedOutputStream(fit
                     ? Files.newOutputStream(dir.resolve("targets.bin")) : OutputStream.nullOutputStream()))) {
            for (var g : genes) {
                int magnitude = ranks.get(g.magnitude);
                t.printRecord(g.id,chr(g.chromosome),g.signed,g.weight,magnitude,1);
                if (fit) {
                    b.writeDouble(g.chromosome);
                    b.writeDouble(g.signed);
                    b.writeDouble(g.weight);
                    b.writeDouble(magnitude);
                }
            }
        }
        return new Data(genes,features,chroms);
    }

    private static void validateLabel(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonblank, trimmed identifiers and feature names without control characters");
    }

    private static void fit(Data data, Path dir, Map<String,String> o, Map<String,Object> m, List<String> warnings)
            throws Exception {
        int n = data.genes.size(), p = data.predictors.size();
        int minimum = FollowupSupport.integer(o,"minimum",p,1,p);
        int timeout = FollowupSupport.integer(o,"timeout",86400,1,604800);
        String method = o.getOrDefault("tree-method","hist");
        if (!Set.of("gpu_hist","hist").contains(method)) throw new IOException("Use --tree-method hist or gpu_hist");
        String groups = o.getOrDefault("chromosomes","study");
        if (!Set.of("study","present").contains(groups)) throw new IOException("Use --chromosomes study or present");
        if (data.chromosomes.size() < 2 || (groups.equals("study") && data.chromosomes.size() != 23))
            throw new IOException("Supply all 23 chromosome folds or select --chromosomes present with at least two folds");
        for (int c : data.chromosomes) {
            var fold = data.genes.stream().filter(g -> g.chromosome == c).toList();
            if (fold.stream().map(Gene::signed).distinct().count() < 2 ||
                    fold.stream().map(Gene::magnitude).distinct().count() < 2)
                throw new IOException("Provide variable responses on " + chr(c) + " to compute Spearman correlations");
        }
        String exe = FollowupSupport.executable(FollowupSupport.required(o,"python"));
        Path log = dir.resolve("engine.log");
        int rc = process(List.of(exe,"-I","-B","-X","utf8","-c", BoostRfeRuntime.CODE,
                Integer.toString(n),Integer.toString(p),Integer.toString(data.predictors.indexOf("post_mean")),
                Integer.toString(minimum),method),log,dir,timeout);
        if (rc == 3)
            throw new VariantScoreAnalysis.Unavailable("Restore the pinned BoostRFE runtime. " + diagnostic(log));
        if (rc != 0)
            throw new IOException("BoostRFE failed. Check predictors and fold variation. " + diagnostic(log));
        for (String file : List.of("pred.tsv","models.tsv","ranks.tsv","scores.tsv","versions.tsv"))
            if (!Files.isRegularFile(dir.resolve(file)) || Files.size(dir.resolve(file)) == 0)
                throw new IOException("Incomplete provider output " + file + ". Check --python and versions");
        verifyResults(dir,data,minimum,warnings);
        Files.delete(dir.resolve("matrix.bin"));
        Files.delete(dir.resolve("targets.bin"));
        m.put("provider","shap-hypetune 0.2.7 / XGBoost 1.7.6");
        m.put("features",p);
        m.put("minimum",minimum);
        m.put("tree_method",method);
        m.put("chromosome_policy",groups);
        m.put("runtime_sha256",FollowupSupport.hash(dir.resolve("versions.tsv")));
        warnings.add("WARNING. features.tsv sums predictions from every model, including training predictions. "
                + "The separate heldout.tsv also uses the held-out chromosome for early stopping. Neither estimates independent accuracy.");
        warnings.add(minimum == p
                ? "WARNING. The P023 scripts set the minimum to the full predictor count. BoostRFE performs no elimination. Check selection.tsv."
                : "WARNING. Reduced --minimum enables recursive SHAP elimination beyond the published script. Compare the masks and scores.");
        if (method.equals("hist")) warnings.add("WARNING. CPU hist requested. The authors used gpu_hist. Predictions can differ.");
        if (data.chromosomes.size() < 23) warnings.add("WARNING. Subset folds. Prediction sums depend on the number of chromosomes.");
    }

    private static String[] fields(BufferedReader in, int count) throws IOException {
        String line = in.readLine();
        if (line == null) throw new IOException("Missing provider record");
        String[] row = line.split("\t",-1);
        if (row.length != count) throw new IOException("Unexpected provider column count");
        return row;
    }

    private static void verifyResults(Path dir, Data data, int floor, List<String> warnings) throws Exception {
        int p = data.predictors.size();
        boolean undefined = false;
        try (var predictions = Files.newBufferedReader(dir.resolve("pred.tsv"));
             var masks = Files.newBufferedReader(dir.resolve("ranks.tsv"));
             var scores = Files.newBufferedReader(dir.resolve("scores.tsv"));
             var models = Files.newBufferedReader(dir.resolve("models.tsv"));
             var features = output(dir,"features.tsv","ensg","pred_beta","pred_magnitude");
             var heldout = output(dir,"heldout.tsv","ensg","chrom","pred_beta","pred_magnitude");
             var selection = output(dir,"selection.tsv","target","chrom","feature","rank","selected");
             var history = output(dir,"history.tsv","target","chrom","predictors","negative_spearman");
             var folds = output(dir,"folds.tsv","target","chrom","training","validation","selected","best_iteration",
                     "s_het_corr","val_corr","train_corr")) {
            for (var g : data.genes) {
                var pred = fields(predictions,4);
                for (String v : pred) number(v,"prediction");
                features.printRecord(g.id,pred[0],pred[1]);
                heldout.printRecord(g.id,chr(g.chromosome),pred[2],pred[3]);
            }
            for (String target : List.of("signed","magnitude")) {
                for (int c : data.chromosomes) {
                    String label = chr(c);
                    String[] summary = fields(models,7);
                    int selected = positive(summary[2],"selected predictor count");
                    int iteration = Integer.parseInt(summary[3]);
                    if (!summary[0].equals(target) || Integer.parseInt(summary[1]) != c || iteration < 0 || iteration >= 1000
                            || selected < floor || selected > p) throw new IOException("Inconsistent provider model summary");
                    for (int i = 4; i < summary.length; i++) {
                        if (summary[i].equals("NA") && i != 5) undefined = true;
                        else if (Math.abs(number(summary[i],"fold correlation")) > 1) throw new IOException("Invalid fold correlation");
                    }
                    int validation = (int) data.genes.stream().filter(g -> g.chromosome == c).count();
                    folds.printRecord(target,label,data.genes.size()-validation,validation,selected,iteration,
                            summary[4],summary[5],summary[6]);
                    int kept = 0;
                    String[] ranks = fields(masks,p);
                    for (int i = 0; i < p; i++) {
                        int rank = positive(ranks[i],"feature rank");
                        if (rank > 1 + p - selected) throw new IOException("Inconsistent feature rank");
                        if (rank == 1) kept++;
                        selection.printRecord(target,label,data.predictors.get(i),rank,rank == 1);
                    }
                    if (kept != selected) throw new IOException("Inconsistent selected feature count");
                    String[] losses = fields(scores,p-floor+1);
                    double best = Double.POSITIVE_INFINITY;
                    for (int i = 0; i < losses.length; i++) {
                        double loss = number(losses[i],"BoostRFE validation loss");
                        best = Math.min(loss,best);
                        history.printRecord(target,label,p-i,loss);
                    }
                    if (best != number(losses[p-selected],"selected loss")) throw new IOException("Unexpected best feature count");
                }
            }
            for (var reader : List.of(predictions,masks,scores,models))
                if (reader.readLine() != null) throw new IOException("Excess provider rows");
        }
        if (undefined) warnings.add("WARNING. A baseline or training correlation is undefined. Check missing post_mean or tied values in folds.tsv.");
        for (String temp : List.of("pred.tsv","ranks.tsv","scores.tsv","models.tsv")) Files.delete(dir.resolve(temp));
    }
}
