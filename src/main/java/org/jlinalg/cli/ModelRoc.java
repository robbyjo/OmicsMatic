/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Empirical full ROC and paired DeLong inference on one jointly complete sample. */
final class ModelRoc {
    private ModelRoc() {}
    private static final double CRITICAL = Normal.quantile(0.975,0,1,true,false);
    private static final Set<String> RESERVED = Set.of("id","outcome","split","unrelated");

    private record Row(int index,boolean positive,double[] scores) {}
    private record Model(String name,boolean higher,long wins,long[] placements) {}
    private record Sample(Row[] rows,int cases,int controls) {
        double area(long wins) {
            return wins/(2.0*cases*controls);
        }

        // Placements are twice the number of wins against the opposite class, including half-credit ties.
        // Differencing paired placements first accounts for covariance without subtracting close variances.
        double standardError(Model model,Model reference) {
            if (cases<2 || controls<2) return Double.NaN;
            long total = model.wins - (reference==null ? 0 : reference.wins);
            double caseMean = (double)total/cases, controlMean = (double)total/controls;
            double caseSS = 0, controlSS = 0;
            for (var row : rows) {
                long wins = model.placements[row.index] - (reference==null ? 0 : reference.placements[row.index]);
                if (row.positive) {
                    double d = (wins-caseMean)/(2.0*controls);
                    caseSS += d*d;
                } else {
                    double d = (wins-controlMean)/(2.0*cases);
                    controlSS += d*d;
                }
            }
            return Math.sqrt(caseSS/(cases-1)/cases + controlSS/(controls-1)/controls);
        }
    }

    static void run(Path input,Path dest,Map<String,String> options,Map<String,Object> metadata,
                    List<String> warnings) throws Exception {
        String[] names = FollowupSupport.required(options,"scores").split(",",-1);
        Set<String> unique = new HashSet<>();
        for (String name : names) {
            if (name.isBlank() || RESERVED.contains(name) || !unique.add(name))
                throw new IOException("Supply distinct nonempty score columns separate from id, outcome, split and unrelated");
        }
        String direction = options.getOrDefault("direction","higher");
        if (!Set.of("higher","lower","auto").contains(direction))
            throw new IOException("Use --direction higher, lower or auto");
        String compare = options.getOrDefault("compare","first");
        if (!Set.of("first","previous").contains(compare))
            throw new IOException("Use --compare first or previous");
        String subset = options.getOrDefault("subset","all");
        if (!Set.of("all","evaluation","unrelated","evaluation-unrelated").contains(subset))
            throw new IOException("Use --subset all, evaluation, unrelated or evaluation-unrelated");

        Sample sample = read(input,dest,names,subset,metadata,warnings);
        metadata.put("scores",List.of(names));
        metadata.put("subset",subset);
        metadata.put("direction",direction);
        metadata.put("compare",compare);
        metadata.put("confidence_level",0.95);
        var directions = new LinkedHashMap<String,String>();
        if (direction.equals("auto"))
            warnings.add("Automatic direction uses each score's observed class medians. Check auc.tsv and specify a fixed direction when evaluating held-out predictions.");
        if (sample.cases<2 || sample.controls<2)
            warnings.add("A class has only one observation. AUC is descriptive. DeLong inference requires at least two cases and two controls.");

        try (var auc = output(dest,"auc.tsv","model","direction","cases","controls","auc","se","lower95","upper95");
             var pair = output(dest,"paired.tsv","model","baseline","delta","se","lower95","upper95","z","p");
             var curve = output(dest,"curve.tsv","model","threshold","sensitivity","specificity")) {
            Model baseline = null;
            for (int j=0;j<names.length;j++) {
                Model model = fit(sample,names[j],j,direction,curve);
                String resolved = model.higher ? "higher" : "lower";
                directions.put(model.name,resolved);
                double area = sample.area(model.wins);
                double se = sample.standardError(model,null);
                if (se==0)
                    warnings.add("Zero DeLong variance for "+model.name+". Check constant scores or perfect separation before interpreting the interval.");
                auc.printRecord(model.name,resolved,sample.cases,sample.controls,area,value(se),
                        value(Math.max(0,area-CRITICAL*se)),value(Math.min(1,area+CRITICAL*se)));
                if (baseline!=null) paired(sample,model,baseline,pair,warnings);
                if (baseline==null || compare.equals("previous")) baseline = model;
            }
        }
        metadata.put("resolved_directions",directions);
    }

    private static Sample read(Path input,Path dest,String[] names,String subset,
                               Map<String,Object> metadata,List<String> warnings) throws IOException {
        boolean evaluate = subset.startsWith("evaluation");
        boolean unrelated = subset.endsWith("unrelated");
        var required = new ArrayList<>(List.of("id","outcome"));
        if (evaluate) required.add("split");
        if (unrelated) required.add("unrelated");
        Collections.addAll(required,names);
        var seen = new HashSet<String>();
        var rows = new ArrayList<Row>();
        int cases=0, missing=0;
        try (var table = open(input,required.toArray(String[]::new));
             var exclusions = output(dest,"exclusions.tsv","id","reason")) {
            for (var r : table) {
                String id = field(r,"id");
                if (!seen.add(id)) throw new IOException("Repeated id at row "+r.getRecordNumber());
                boolean selected = true;
                if (evaluate) {
                    String split = field(r,"split");
                    if (!split.equals("evaluation") && !split.equals("training"))
                        throw new IOException("Use training or evaluation in split at row "+r.getRecordNumber());
                    selected = split.equals("evaluation");
                }
                if (unrelated) {
                    String flag = field(r,"unrelated");
                    if (!flag.equals("0") && !flag.equals("1"))
                        throw new IOException("Use 0 or 1 in unrelated at row "+r.getRecordNumber());
                    selected &= flag.equals("1");
                }
                if (!selected) {
                    exclusions.printRecord(id,"outside_subset");
                    continue;
                }
                String status = r.get("outcome");
                boolean unknown = missing(status);
                if (!unknown && !status.equals("0") && !status.equals("1"))
                    throw new IOException("Use outcome 0, 1 or NA at row "+r.getRecordNumber());
                double[] scores = new double[names.length];
                boolean incomplete = false;
                for (int j=0;j<names.length;j++) {
                    String v = r.get(names[j]);
                    if (missing(v)) {
                        incomplete = true;
                    } else {
                        double score = number(v,names[j]);
                        scores[j] = score==0 ? 0 : score;
                    }
                }
                if (unknown || incomplete) {
                    exclusions.printRecord(id,unknown ? "missing_outcome" : "missing_score");
                    missing++;
                    continue;
                }
                boolean positive = status.equals("1");
                rows.add(new Row(rows.size(),positive,scores));
                if (positive) cases++;
            }
        }
        if (cases==0 || cases==rows.size())
            throw new IOException("Supply both cases and controls after subset and joint missing-value exclusions");
        if (missing>0)
            warnings.add("Excluded "+missing+" selected rows with missing outcome or score from all models. Review exclusions.tsv.");
        metadata.put("input_rows",seen.size());
        metadata.put("included_rows",rows.size());
        metadata.put("excluded_rows",seen.size()-rows.size());
        metadata.put("missing_rows",missing);
        metadata.put("cases",cases);
        metadata.put("controls",rows.size()-cases);
        return new Sample(rows.toArray(Row[]::new),cases,rows.size()-cases);
    }

    private static boolean missing(String s) {
        return s.isBlank() || s.equals("NA");
    }

    private static Model fit(Sample sample,String name,int column,String direction,
                             VariantScoreAnalysis.TableWriter curve) throws IOException {
        Row[] order = sample.rows.clone();
        Arrays.sort(order,Comparator.comparingDouble(r -> r.scores[column]));
        boolean higher = direction.equals("higher") || (direction.equals("auto") &&
                median(order,column,false,sample.controls)<=median(order,column,true,sample.cases));
        // Remove the least positive observations first, one distinct score per step.
        if (!higher) Collections.reverse(Arrays.asList(order));
        long[] placements = new long[order.length];
        long wins = 0;
        int casesOut=0, controlsOut=0;
        double end = higher ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY;
        curve.printRecord(name,-end,1.0,0.0);
        for (int first=0;first<order.length;) {
            double score = order[first].scores[column];
            int next = first, cases = 0;
            while (next<order.length && order[next].scores[column]==score) {
                if (order[next].positive) cases++;
                next++;
            }
            int controls = next-first-cases;
            long casePlacement = 2L*controlsOut+controls;
            long controlPlacement = 2L*(sample.cases-casesOut-cases)+cases;
            wins += cases*casePlacement;
            for (int i=first;i<next;i++)
                placements[order[i].index] = order[i].positive ? casePlacement : controlPlacement;
            casesOut += cases;
            controlsOut += controls;
            double threshold = end;
            if (next<order.length) {
                double included = order[next].scores[column];
                threshold = midpoint(score,included);
                // Adjacent doubles have no representable interior point. Keep the inclusive boundary.
                if (threshold==score) threshold=included;
            }
            curve.printRecord(name,threshold,(sample.cases-casesOut)/(double)sample.cases,
                    controlsOut/(double)sample.controls);
            first = next;
        }
        return new Model(name,higher,wins,placements);
    }

    private static double midpoint(double x,double y) {
        double sum=x+y;
        return Double.isFinite(sum) ? sum/2 : x/2+y/2;
    }

    private static double median(Row[] sorted,int column,boolean positive,int size) {
        int pos=0;
        double left=0;
        for (Row r : sorted) {
            if (r.positive!=positive) continue;
            if (pos==(size-1)/2) left=r.scores[column];
            if (pos==size/2) return midpoint(left,r.scores[column]);
            pos++;
        }
        throw new IllegalStateException("Inconsistent class counts");
    }

    private static void paired(Sample sample,Model model,Model baseline,
                               VariantScoreAnalysis.TableWriter pair,List<String> warnings) throws IOException {
        if (model.higher!=baseline.higher)
            warnings.add("Opposite ROC directions for "+model.name+" and "+baseline.name+
                    ". Check score orientation and avoid interpreting this contrast as a prespecified test.");
        double delta = sample.area(model.wins-baseline.wins);
        double se = sample.standardError(model,baseline);
        double z,p;
        if (se==0) {
            warnings.add("Zero paired variance for "+model.name+" versus "+baseline.name+
                    ". Check duplicate rankings or perfect separation before interpreting the comparison.");
            z = delta==0 ? 0 : Math.copySign(Double.POSITIVE_INFINITY,delta);
            p = delta==0 ? 1 : 0;
        } else if (Double.isNaN(se)) {
            z=Double.NaN;
            p=Double.NaN;
        } else {
            z=delta/se;
            p=2*Normal.cumulative(-Math.abs(z),0,1,true,false);
        }
        pair.printRecord(model.name,baseline.name,delta,value(se),value(delta-CRITICAL*se),
                value(delta+CRITICAL*se),value(z),value(p));
    }

    private static Object value(double x) {
        return Double.isNaN(x) ? "NA" : x;
    }
}
