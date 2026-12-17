/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Path;
import java.util.*;
import libsvm.svm;
import libsvm.svm_model;
import libsvm.svm_node;
import libsvm.svm_parameter;
import libsvm.svm_problem;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P046. Retrospective C-SVC evaluation on supplied human study similarity tables. */
final class LsGkmCli {
    private LsGkmCli() {}
    private static final String HELP = """
            ls-gkm evaluate --input scores.tsv --out NEW
              Evaluate already reported scores with columns group, id, label (+1 or -1), score.
              Report ROC area and the PRROC continuous integral with grouped ties.
            ls-gkm fit --input similarities.tsv --out NEW [--refit true|false]
              Supply an anonymous normalized square matrix with id, label, partition and one
              column per ID. Use train and test partitions. Test scores use training cases only.
              --refit true additionally fits all cases after evaluation.
            Both commands use anonymous numerical summaries. No sequence input or kernel generation.
            P046 reports type 4. Check the supplied matrix provenance and docs/literature/ls-gkm.md.
            SKIP3 missing input. FAIL2 invalid input. Inspect WARNINGS.md for study limitations.
            """;
    private static final MathContext SIX = new MathContext(6,RoundingMode.HALF_EVEN);

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            check(op.equals("fit") || op.equals("evaluate"),"Choose fit or evaluate");
            boolean fit = op.equals("fit");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    fit ? Set.of("input","refit","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("ls-gkm",op,options,out,err,(dir,m,w) -> {
                var pin = input(options,"input");
                m.put("input_sha256",pin.sha256());
                m.put("study","P046");
                m.put("prroc_version","1.4");
                if (fit) fit(pin.path(),dir,FollowupSupport.bool(options,"refit",false),m,w);
                else evaluate(pin.path(),dir);
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ls-gkm --help.");
            return 2;
        }
    }

    private static void check(boolean condition, String message) {
        if (!condition) throw new IllegalArgumentException(message);
    }

    private static String id(String s) {
        check(!s.isBlank() && s.chars().noneMatch(Character::isISOControl),
                "Use a nonblank ID or group without control characters");
        return s;
    }

    private static int label(CSVRecord r) throws IOException {
        return switch (field(r,"label")) {
            case "1","+1" -> 1;
            case "-1" -> -1;
            default -> throw new IOException("Supply +1 or -1 at row " + r.getRecordNumber());
        };
    }

    private record Point(int label, double score) {}
    private record Key(String group, String id) {}

    private static void evaluate(Path file, Path dir) throws IOException {
        Map<String,List<Point>> groups = new LinkedHashMap<>();
        Set<Key> seen = new HashSet<>();
        try (var t = open(file,"group","id","label","score")) {
            for (var row : t) {
                String group = id(field(row,"group"));
                var key = new Key(group,id(field(row,"id")));
                check(seen.add(key),"Remove duplicate " + key);
                double v = number(field(row,"score"),"score");
                groups.computeIfAbsent(group,k -> new ArrayList<>()).add(new Point(label(row),v));
            }
        }
        check(!groups.isEmpty(),"Supply at least one group of scores");
        performance(dir,groups);
    }

    private static void performance(Path dir, Map<String,List<Point>> groups) throws IOException {
        try (var summary = output(dir,"performance.tsv","group","positives","negatives","thresholds",
                        "tied_blocks","roc_auc","pr_integral","average_precision");
             var curve = output(dir,"curve.tsv","group","threshold","tp","fp","recall","precision","fpr")) {
            for (var entry : groups.entrySet()) {
                String group = entry.getKey();
                var list = entry.getValue();
                int p = (int)list.stream().filter(v -> v.label == 1).count(), n = list.size()-p;
                check(p > 0 && n > 0,"Include both labels in group " + group);
                list.sort(Comparator.comparingDouble(Point::score).reversed());
                int tp = 0, fp = 0, ties = 0, blocks = 0;
                double roc = 0, pr = 0, ap = 0;
                for (int i = 0; i < list.size();) {
                    double score = list.get(i).score;
                    int j = i, oldTp = tp, oldFp = fp;
                    do {
                        if (list.get(j++).label == 1) tp++;
                        else fp++;
                    } while (j < list.size() && list.get(j).score == score);
                    if (j-i > 1) ties++;
                    blocks++;
                    double precision = (double)tp/j;
                    roc += (double)(fp-oldFp)/n * (tp+(double)oldTp)/(2.*p);
                    if (tp > oldTp) {
                        // Integrate precision with both counts linear in this block.
                        double added = tp-oldTp, slope = (j-i)/added;
                        double offset = i-slope*oldTp;
                        double correction = i == 0 ? 0 : offset/slope*Math.log1p((double)(j-i)/i);
                        pr += (added-correction)/(p*slope);
                        ap += added/p*precision;
                    }
                    curve.printRecord(group,score,tp,fp,(double)tp/p,precision,(double)fp/n);
                    i = j;
                }
                summary.printRecord(group,p,n,blocks,ties,roc,pr,ap);
            }
        }
    }

    private record Matrix(List<String> names, int[] labels, boolean[] train, double[][] values) {}

    private static Matrix matrix(Path file) throws IOException {
        try (var table = open(file,"id","label","partition")) {
            List<String> header = table.getHeaderNames();
            check(header.subList(0,3).equals(List.of("id","label","partition")),
                    "Start with id, label, partition then matrix IDs");
            List<String> ids = List.copyOf(header.subList(3,header.size()));
            int size = ids.size();
            check(size >= 4 && size <= 2048,"Use 4 to 2048 cases for this dense matrix fit");
            Map<String,Integer> index = new HashMap<>();
            for (int i = 0; i < size; i++) index.put(id(ids.get(i)),i);
            double[][] v = new double[size][size];
            int[] y = new int[size];
            boolean[] train = new boolean[size];
            for (var row : table) {
                String name = field(row,"id");
                Integer i = index.remove(name);
                check(i != null,"Check repeated or unknown row " + name);
                y[i] = label(row);
                train[i] = switch (field(row,"partition")) {
                    case "train" -> true;
                    case "test" -> false;
                    default -> throw new IOException("Use train or test for " + name);
                };
                for (int j = 0; j < size; j++) {
                    v[i][j] = number(field(row,ids.get(j)),"similarity");
                    check(Math.abs(v[i][j]) <= 1,"Use similarities within [-1,1]");
                }
                check(v[i][i] == 1,"Check the unit diagonal for " + name);
            }
            check(index.isEmpty(),"Supply rows for all matrix IDs");
            for (boolean part : new boolean[]{true,false}) {
                boolean pos = false, neg = false;
                for (int i = 0; i < size; i++) if (train[i] == part) {
                    if (y[i] == 1) pos = true;
                    else neg = true;
                }
                check(pos && neg,"Both train and test must contain both labels");
            }
            validate(v);
            return new Matrix(ids,y,train,v);
        }
    }

    // Permit singular correlation matrices in the check. Fit the original values.
    private static void validate(double[][] v) {
        double[][] l = new double[v.length][];
        for (int i = 0; i < v.length; i++) {
            l[i] = new double[i+1];
            for (int j = 0; j <= i; j++) {
                check(v[i][j] == v[j][i],"Supply a symmetric matrix");
                double d = v[i][j] + (i == j ? 1e-10 : 0);
                for (int k = 0; k < j; k++) d -= l[i][k]*l[j][k];
                if (i == j) {
                    check(d > 0,"Supply a positive semidefinite matrix");
                    l[i][i] = Math.sqrt(d);
                } else l[i][j] = d/l[j][j];
            }
        }
    }

    private record Model(int[] index, double[] coefficient, double rho) {
        double decision(double[] row) {
            double s = 0;
            for (int k = 0; k < index.length; k++) s += coefficient[k]*row[index[k]];
            return s-rho;
        }
    }

    private static Model train(Matrix data, boolean all) {
        var order = new ArrayList<Integer>();
        for (int y : new int[]{1,-1}) {
            for (int i = 0; i < data.names.size(); i++) {
                if ((all || data.train[i]) && data.labels[i] == y) order.add(i);
            }
        }
        var problem = new svm_problem();
        problem.l = order.size();
        problem.y = new double[problem.l];
        problem.x = new svm_node[problem.l][problem.l+1];
        for (int i = 0; i < problem.l; i++) {
            int row = order.get(i);
            problem.y[i] = data.labels[row];
            for (int j = 0; j <= problem.l; j++) {
                var node = new svm_node();
                node.index = j;
                node.value = j == 0 ? i+1 : data.values[row][order.get(j-1)];
                problem.x[i][j] = node;
            }
        }
        var settings = new svm_parameter();
        settings.svm_type = svm_parameter.C_SVC;
        settings.kernel_type = svm_parameter.PRECOMPUTED;
        settings.C = 1;
        settings.eps = 0.001;
        settings.cache_size = 100;
        settings.shrinking = 0;
        settings.weight_label = new int[0];
        settings.weight = new double[0];
        String error = svm.svm_check_parameter(problem,settings);
        check(error == null,"Check LIBSVM parameters " + error);
        svm_model model = svm.svm_train(problem,settings);
        check(model.label[0] == 1,"Unexpected LIBSVM decision orientation");
        int[] index = new int[model.l];
        for (int j = 0; j < model.l; j++) index[j] = order.get((int)model.SV[j][0].value-1);
        return new Model(index,model.sv_coef[0],model.rho[0]);
    }

    private static void fit(Path file, Path dir, boolean refit, Map<String,Object> manifest,
                            List<String> warnings) throws IOException {
        Matrix data = matrix(file);
        manifest.put("libsvm_version",svm.LIBSVM_VERSION);
        manifest.put("refit",refit);
        warnings.add("WARNING. Verify matrix provenance. P046 reports type 4 while upstream v0.1.2 "
                + "defaults to type 2. The original training matrix and release are unverified. "
                + "Only the train model supplies test scores.");
        Map<String,List<Point>> groups = new LinkedHashMap<>();
        groups.put("raw",new ArrayList<>());
        groups.put("six_digits",new ArrayList<>());
        try (var fits = output(dir,"models.tsv","model","cases","support_vectors","rho","intercept");
             var support = output(dir,"support.tsv","model","id","label","coefficient");
             var scores = output(dir,"scores.tsv","id","label","raw","six_digits")) {
            for (int pass = 0; pass <= (refit ? 1 : 0); pass++) {
                boolean all = pass == 1;
                String name = all ? "refit" : "train";
                Model model = train(data,all);
                int cases = 0;
                for (int i = 0; i < data.names.size(); i++) {
                    if (all || data.train[i]) {
                        cases++;
                        continue;
                    }
                    double raw = model.decision(data.values[i]);
                    double rounded = new BigDecimal(raw).round(SIX).doubleValue();
                    scores.printRecord(data.names.get(i),data.labels[i],raw,rounded);
                    groups.get("raw").add(new Point(data.labels[i],raw));
                    groups.get("six_digits").add(new Point(data.labels[i],rounded));
                }
                fits.printRecord(name,cases,model.index.length,model.rho,-model.rho);
                for (int k = 0; k < model.index.length; k++) {
                    int i = model.index[k];
                    support.printRecord(name,data.names.get(i),data.labels[i],model.coefficient[k]);
                }
                if (!all) performance(dir,groups);
            }
        }
    }
}
