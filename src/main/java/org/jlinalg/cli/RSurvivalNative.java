/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.function.ToDoubleFunction;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.math3.linear.*;
import org.jlinalg.survival.*;

/** Unweighted right-censored survival analyses on one independent record per subject. */
final class RSurvivalNative {
    static final String HELP = """
            r-survival km --input TSV[.gz] --time COLUMN --event COLUMN [--group COLUMN]
              [--times T1,T2,...] [--conf-type log|log-log|plain] [--confidence 0.95] --out NEW
              Kaplan–Meier curve, Greenwood confidence limits, medians and optional risk table.
            r-survival logrank --input TSV[.gz] --time COLUMN --event COLUMN --group COLUMN
              [--strata COLUMN] [--rho 0] --out NEW
              Overall stratified G-rho test with tied failures and group risk-set covariance.
            r-survival cox --input TSV[.gz] --time COLUMN --event COLUMN --covariates NUM1,NUM2
              [--strata COLUMN] [--ties efron|breslow] [--confidence 0.95] [--contrasts TSV] --out NEW
              Numeric design, right-censored Cox model. Use event=1 for event, 0 for censoring.
            """;
    record Subject(double time, boolean event, String group, String stratum) {}
    record LogrankResult(List<String> groups, double[] observed, double[] expected,
                         double[][] covariance, double chisq, int df, double p) {}
    private record Design(List<Subject> subjects, List<double[]> covariates) {}
    private record Point(double time, int risk, int events, int censors, double survival,
                         double se, double lower, double upper) {}
    private record StratumScore(String stratum, int[] counts, double[] observed, double[] expected) {}
    private static final double TIME_TOL = Math.sqrt(Math.ulp(1.0));
    private static final String[] CURVE = {"stratum","time","n_risk","n_event","n_censor","survival","std_error","lower","upper"};
    private RSurvivalNative() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return 0;
        }
        try {
            String op = args[0];
            var keys = new HashSet<>(Set.of("input","time","event","out"));
            keys.addAll(switch (op) {
                case "km" -> Set.of("group","times","conf-type","confidence");
                case "logrank" -> Set.of("group","strata","rho");
                case "cox" -> Set.of("covariates","ties","confidence","strata","contrasts");
                default -> throw new IllegalArgumentException("Expected km, logrank, or cox");
            });
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("r-survival",op,opts,out,err,(dir,m,w) -> {
                List<String> covariates = op.equals("cox") ?
                        List.of(FollowupSupport.required(opts,"covariates").split(",",-1)) : List.of();
                if (op.equals("logrank")) FollowupSupport.required(opts,"group");
                Design data = read(opts,w,covariates);
                List<Subject> subjects = timefix(data.subjects);
                m.put("complete_rows",subjects.size());
                m.put("events",subjects.stream().filter(Subject::event).count());
                m.put("input_sha256",FollowupSupport.hash(Path.of(opts.get("input"))));
                m.put("near_ties_merged",!subjects.equals(data.subjects));
                switch (op) {
                    case "km" -> km(dir,subjects,opts);
                    case "logrank" -> writeLogrank(dir,subjects,number(opts.getOrDefault("rho","0"),"rho"));
                    case "cox" -> cox(dir,subjects,data.covariates,covariates,opts,m);
                    default -> throw new AssertionError(op);
                }
            });
        } catch (IllegalArgumentException e) { err.println("FAIL2. " + e.getMessage()); return 2; }
    }

    static List<Subject> readSubjects(Map<String,String> opts, List<String> warnings) throws IOException {
        return read(opts,warnings,List.of()).subjects;
    }

    private static Design read(Map<String,String> opts,List<String> warnings,List<String> covariates) throws IOException {
        var roles = new ArrayList<String>();
        roles.add(FollowupSupport.required(opts,"time"));
        roles.add(FollowupSupport.required(opts,"event"));
        for (String role : List.of("group","strata")) if (opts.containsKey(role)) roles.add(opts.get(role));
        roles.addAll(covariates);
        if (roles.stream().anyMatch(String::isBlank) || new HashSet<>(roles).size()!=roles.size())
            throw new IOException("Column roles must be distinct and nonempty");
        var subjects = new ArrayList<Subject>();
        var design = new ArrayList<double[]>();
        int omitted = 0;
        var format=CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var reader=FollowupSupport.textReader(Path.of(FollowupSupport.required(opts,"input")));
             var table=format.parse(reader)) {
            var records=table.iterator();
            if (!records.hasNext()) throw new IOException("Empty input");
            List<String> header=records.next().toList();
            if (header.stream().anyMatch(String::isBlank) || new HashSet<>(header).size()!=header.size())
                throw new IOException("Blank or duplicate header");
            int[] cols = roles.stream().mapToInt(header::indexOf).toArray();
            for (int k=0;k<cols.length;k++) if (cols[k]<0) throw new IOException("Missing column " + roles.get(k));
            int group=header.indexOf(opts.get("group")), stratum=header.indexOf(opts.get("strata"));
            int row=1;
            while (records.hasNext()) {
                row++;
                String[] values=records.next().values();
                if (values.length!=header.size()) throw new IOException("Incorrect field count at row " + row);
                boolean missing=false;
                for (int column:cols) {
                    String v=values[column];
                    if (v.isBlank() || v.equals("NA") || v.equals(".")) missing=true;
                }
                if (missing) { omitted++; continue; }
                double time=number(values[cols[0]],"time at row " + row);
                double event=number(values[cols[1]],"event at row " + row);
                if (time<0 || (event!=0 && event!=1)) throw new IOException("Expected time >= 0 and event 0 or 1 at row " + row);
                subjects.add(new Subject(time==0?0:time,event==1,group<0?"all":values[group],stratum<0?"all":values[stratum]));
                if (!covariates.isEmpty()) {
                    double[] x=new double[covariates.size()];
                    for (int j=0;j<x.length;j++) x[j]=number(values[cols[cols.length-x.length+j]],covariates.get(j)+" at row "+row);
                    design.add(x);
                }
            }
        }
        if (omitted>0) warnings.add(omitted+" rows omitted for missing model fields.");
        if (subjects.isEmpty()) throw new IOException("No complete survival observations");
        return new Design(subjects,design);
    }

    private static double number(String value,String field) throws IOException {
        try { double x=Double.parseDouble(value); if (Double.isFinite(x)) return x; }
        catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite number for " + field);
    }
    private static double confidence(Map<String,String> opts) throws IOException {
        double c=number(opts.getOrDefault("confidence","0.95"),"confidence");
        if (!(c>0 && c<1)) throw new IOException("confidence must lie strictly between 0 and 1");
        return c;
    }
    static List<Subject> timefix(List<Subject> subjects) {
        double[] times=subjects.stream().mapToDouble(Subject::time).distinct().sorted().toArray();
        if (times.length<2) return subjects;
        double scale=Arrays.stream(times).map(t->Math.abs(t)/times.length).sum(), start=times[0];
        Map<Double,Double> collapsed=new HashMap<>();
        for (int j=1;j<times.length;j++) {
            double delta=times[j]-times[j-1];
            if (delta<=TIME_TOL || delta/scale<=TIME_TOL) collapsed.put(times[j],start);
            else start=times[j];
        }
        if (collapsed.isEmpty()) return subjects;
        return subjects.stream().map(s->new Subject(collapsed.getOrDefault(s.time,s.time),s.event,s.group,s.stratum)).toList();
    }
    private static String value(double x) {return Double.isFinite(x)?Double.toString(x):"NA";}

    private static List<Point> curve(List<Subject> subjects,String type,double z) {
        var counts=new TreeMap<Double,int[]>();
        for (Subject s:subjects) counts.computeIfAbsent(s.time,k->new int[2])[s.event?0:1]++;
        var points=new ArrayList<Point>();
        int risk=subjects.size();
        double surv=1,greenwood=0;
        for (var e:counts.entrySet()) {
            int deaths=e.getValue()[0], censored=e.getValue()[1];
            if (deaths>0) {
                surv*=((double)(risk-deaths))/risk;
                greenwood+=deaths/((double)risk*(risk-deaths));
            }
            double logSe=Math.sqrt(greenwood), se=surv*logSe, lo=surv, hi=surv;
            if (surv==0) {lo=Double.NaN;hi=Double.NaN;}
            else if (logSe>0) {
                switch (type) {
                    case "plain" -> {lo=Math.max(0,surv-z*se);hi=Math.min(1,surv+z*se);}
                    case "log" -> {lo=Math.exp(Math.log(surv)-z*logSe);hi=Math.min(1,Math.exp(Math.log(surv)+z*logSe));}
                    case "log-log" -> {
                        double lp=Math.log(surv), delta=z*logSe/(-lp);
                        lo=Math.exp(-Math.exp(Math.log(-lp)+delta)); hi=Math.exp(-Math.exp(Math.log(-lp)-delta));
                    }
                    default -> throw new AssertionError(type);
                }
            }
            points.add(new Point(e.getKey(),risk,deaths,censored,surv,se,lo,hi));
            risk-=deaths+censored;
        }
        return points;
    }
    private static double median(List<Point> pts,ToDoubleFunction<Point> get) {
        for (int j=0;j<pts.size();j++) {
            double y=get.applyAsDouble(pts.get(j));
            if (!(y<0.5+TIME_TOL)) continue;
            if (Math.abs(y-.5)<TIME_TOL) {
                for (int k=j+1;k<pts.size();k++)
                    if (get.applyAsDouble(pts.get(k))<y) return pts.get(j).time/2+pts.get(k).time/2;
            }
            return pts.get(j).time;
        }
        return Double.NaN;
    }
    private static void outputPoint(VariantScoreAnalysis.TableWriter out,String label,Point p) throws IOException {
        out.printRecord(label,p.time,p.risk,p.events,p.censors,value(p.survival),value(p.se),value(p.lower),value(p.upper));
    }
    static void km(Path dir,List<Subject> subjects,Map<String,String> opts) throws IOException {
        String type=opts.getOrDefault("conf-type","log");
        if (!Set.of("log","plain","log-log").contains(type)) throw new IOException("Invalid conf-type: "+type);
        double z=Normal.quantile((1-confidence(opts))/2,0,1,false,false);
        var times=new ArrayList<Double>();
        if (opts.containsKey("times")) for (String v:opts.get("times").split(",",-1)) {
            double t=number(v,"landmark time");
            if (t<0 || (!times.isEmpty() && t<=times.get(times.size()-1))) throw new IOException("Landmark times must be nonnegative and strictly increasing");
            times.add(t);
        }
        var groups=new TreeMap<String,List<Subject>>();
        for (Subject s:subjects) groups.computeIfAbsent(s.group,k->new ArrayList<>()).add(s);
        try (var out=VariantScoreAnalysis.output(dir,"curve.tsv",CURVE);
             var med=VariantScoreAnalysis.output(dir,"medians.tsv","stratum","n","events","median","lower","upper");
             var landmarks=times.isEmpty()?null:VariantScoreAnalysis.output(dir,"risk.tsv",CURVE)) {
            for (var entry:groups.entrySet()) {
                String label=entry.getKey();
                var pts=curve(entry.getValue(),type,z);
                for (Point p:pts) outputPoint(out,label,p);
                int total=entry.getValue().size();
                med.printRecord(label,total,pts.stream().mapToInt(Point::events).sum(),value(median(pts,Point::survival)),
                        value(median(pts,Point::lower)),value(median(pts,Point::upper)));
                Point last=new Point(0,total,0,0,1,0,1,1);
                int next=0;
                for (double t:times) {
                    if (t>pts.get(pts.size()-1).time) break;
                    int deaths=0, censors=0;
                    while (next<pts.size() && pts.get(next).time<=t) {
                        last=pts.get(next++); deaths+=last.events; censors+=last.censors;
                    }
                    int risk=last.time==t?last.risk:last.risk-last.events-last.censors;
                    outputPoint(landmarks,label,new Point(t,risk,deaths,censors,last.survival,last.se,last.lower,last.upper));
                }
            }
        }
    }

    static LogrankResult logrank(List<Subject> subjects,double rho) throws IOException {
        return score(timefix(subjects),rho,new ArrayList<>());
    }
    private static LogrankResult score(List<Subject> subjects,double rho,List<StratumScore> strataOut) throws IOException {
        if (!Double.isFinite(rho) || rho<0) throw new IOException("rho must be finite and nonnegative");
        List<String> groups=subjects.stream().map(Subject::group).distinct().sorted().toList();
        int k=groups.size();
        if (k<2) throw new IOException("At least two observed groups are required");
        var strata=new TreeMap<String,List<Subject>>();
        var index=new HashMap<String,Integer>();
        for (int i=0;i<k;i++) index.put(groups.get(i),i);
        for (Subject s:subjects) strata.computeIfAbsent(s.stratum,key->new ArrayList<>()).add(s);
        double[] obs=new double[k], exp=new double[k];
        double[][] cov=new double[k][k];
        for (var entry:strata.entrySet()) {
            var cases=entry.getValue();
            cases.sort(Comparator.comparingDouble(Subject::time));
            int[] counts=new int[k];
            for (Subject s:cases) counts[index.get(s.group)]++;
            int[] nrisk=counts.clone();
            int n=cases.size(), j=0;
            double[] o=new double[k], e=new double[k];
            double surv=1;
            while (j<cases.size()) {
                int end=j,deaths=0;
                double time=cases.get(j).time;
                double weight=Math.pow(surv,rho);
                while (end<cases.size() && cases.get(end).time==time) {
                    Subject s=cases.get(end++);
                    if (s.event) {deaths++; o[index.get(s.group)]+=weight;}
                }
                if (deaths>0) {
                    double variance=n==1?0:weight*weight*deaths*((double)(n-deaths)/(n-1));
                    for (int a=0;a<k;a++) {
                        double prob=(double)nrisk[a]/n;
                        e[a]+=weight*deaths*prob;
                        for (int b=0;b<k;b++)
                            cov[a][b]+=variance*prob*((a==b?1:0)-(double)nrisk[b]/n);
                    }
                    surv*=((double)(n-deaths))/n;
                }
                n-=end-j;
                while (j<end) nrisk[index.get(cases.get(j++).group)]--;
            }
            for (int a=0;a<k;a++) {obs[a]+=o[a];exp[a]+=e[a];}
            strataOut.add(new StratumScore(entry.getKey(),counts,o,e));
        }
        var active=new ArrayList<Integer>();
        for (int a=0;a<k;a++) if (exp[a]>0) active.add(a);
        int df=active.size()-1;
        double chisq=0;
        if (df>0) {
            double[][] vv=new double[df][df];
            double[] d=new double[df];
            for (int j=0;j<df;j++) {
                int a=active.get(j+1); d[j]=obs[a]-exp[a];
                for (int h=0;h<df;h++) vv[j][h]=cov[a][active.get(h+1)];
            }
            try {
                var v=new ArrayRealVector(d,false);
                var solve=new CholeskyDecomposition(new Array2DRowRealMatrix(vv,false),1e-11,0).getSolver();
                chisq=v.dotProduct(solve.solve(v));
            } catch (IllegalArgumentException ex) {
                throw new IOException("Singular log-rank covariance. Check group overlap in strata and tied event risk sets",ex);
            }
        }
        // R's upper tail at zero, df=0, is 1 (the point mass is handled by pchisq).
        double p=df<0?Double.NaN:(df==0?1:ChiSquare.cumulative(chisq,df,false,false));
        return new LogrankResult(groups,obs,exp,cov,chisq,df,p);
    }
    static void writeLogrank(Path dir,List<Subject> subjects,double rho) throws IOException {
        var strata=new ArrayList<StratumScore>();
        LogrankResult lr=score(subjects,rho,strata);
        try (var test=VariantScoreAnalysis.output(dir,"test.tsv","chisq","df","p_value");
             var out=VariantScoreAnalysis.output(dir,"groups.tsv","group","stratum","n","observed","expected");
             var v=VariantScoreAnalysis.output(dir,"variance.tsv","row","column","covariance")) {
            test.printRecord(lr.chisq,lr.df,value(lr.p));
            for (var s:strata) for (int i=0;i<lr.groups.size();i++)
                out.printRecord(lr.groups.get(i),s.stratum,s.counts[i],s.observed[i],s.expected[i]);
            for (int i=0;i<lr.groups.size();i++) for (int j=0;j<lr.groups.size();j++)
                v.printRecord(lr.groups.get(i),lr.groups.get(j),lr.covariance[i][j]);
        }
    }
    static void cox(Path dir,List<Subject> cases,List<double[]> x,List<String> terms,Map<String,String> opts) throws IOException {
        cox(dir, cases, x, terms, opts, new LinkedHashMap<>());
    }

    private static void cox(Path dir, List<Subject> cases, List<double[]> x, List<String> terms,
                            Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        CoxTies ties=switch(opts.getOrDefault("ties","efron")) {
            case "efron" -> CoxTies.EFRON;
            case "breslow" -> CoxTies.BRESLOW;
            default -> throw new IOException("ties must be efron or breslow");
        };
        var strata=new LinkedHashMap<String,Integer>();
        double[] time=new double[cases.size()];
        boolean[] event=new boolean[cases.size()];
        int[] group=new int[cases.size()];
        for (int i=0;i<cases.size();i++) {
            Subject s=cases.get(i); time[i]=s.time;event[i]=s.event;
            group[i]=strata.computeIfAbsent(s.stratum,unused->strata.size());
        }
        // Partial likelihood uses ordering and tied risk sets. The shared constructor
        // requires positive stop times. Ranking already time-fixed observations preserves
        // all risk sets, even when failures and withdrawals coincide at zero.
        if (Arrays.stream(time).anyMatch(t->t==0)) {
            double[] distinct=Arrays.stream(time).distinct().sorted().toArray();
            for (int i=0;i<time.length;i++) time[i]=Arrays.binarySearch(distinct,time[i])+1;
        }
        CoxOptions base=CoxOptions.defaults();
        var options=new CoxOptions(ties,base.maximumIterations(),base.relativeTolerance(),base.scoreTolerance(),
                base.maximumStepHalvings(),0,confidence(opts));
        var fit=RSurvivalCoxFit.fit(time, event, group, x.toArray(double[][]::new), options, manifest);
        if (!fit.converged()) throw new IOException("Cox model did not converge: " + fit.convergenceMessage());
        if (opts.containsKey("contrasts")) {
            RSurvivalContrasts.write(dir, Path.of(FollowupSupport.required(opts, "contrasts")),
                    terms, fit, confidence(opts), manifest);
        }
        try (var out=VariantScoreAnalysis.output(dir,"coefficients.tsv","term","estimate","hazard_ratio","std_error","statistic","p_value","lower","upper");
             var covariance=VariantScoreAnalysis.output(dir,"covariance.tsv","row","column","covariance");
             var model=VariantScoreAnalysis.output(dir,"model.tsv","n","events","ties","log_partial_likelihood")) {
            double[] beta=fit.beta(), hr=fit.hazardRatios(), se=fit.standardErrors(), z=fit.zStatistics(), p=fit.pValues();
            double[] lo=fit.hazardRatioConfidenceLower(),hi=fit.hazardRatioConfidenceUpper(),v=fit.covariance();
            for (int j=0;j<terms.size();j++) {
                out.printRecord(terms.get(j),beta[j],hr[j],se[j],z[j],p[j],lo[j],hi[j]);
                for (int h=0;h<terms.size();h++) covariance.printRecord(terms.get(j),terms.get(h),v[j*terms.size()+h]);
            }
            model.printRecord(cases.size(),cases.stream().filter(Subject::event).count(),ties.name().toLowerCase(Locale.ROOT),fit.logPartialLikelihood());
        }
    }
}
