/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/**
 * Sequenza 3.0.0 and 2.1.2 BAF model on extracted segments.
 * See the pinned CRAN archives (GPL-3), R/model.R, bayes.R, fit.R and workflows.R.
 */
final class SequenzaModel {
    record Segment(String chr,long start,long end,double baf,int nb,double sb,double ratio,int nr,double sr) {
        double length() { return (end-start)/1e6; }
        boolean xy() { return chr.equals("X") || chr.equals("Y"); }
        boolean used(boolean female) {
            return length()>=3 && nr>10 && nb>1 && !(female ? chr.equals("Y") : xy());
        }
    }

    private record State(int cn,int b,double expected,double prior) {}
    private record Call(int total,int minor,double logPosterior) {}
    private record Point(double purity,double ploidy,double score) {}
    private final boolean legacy;
    private final boolean female;
    private final double average;

    SequenzaModel(boolean legacy,boolean female,double average) {
        this.legacy=legacy;
        this.female=female;
        this.average=legacy ? 1 : average;
    }

    // dt2 in both releases standardizes first and does not subtract log(scale).
    private static double logT(double z) {
        return -0.9686195890547241 - 3*Math.log1p(z*z/5);
    }

    private static double kernel(double z) {
        double a=1+z*z/5;
        return 1/(a*a*a);
    }

    // 2.1.2 uses a discretized folded distribution, including both copies of its midpoint.
    static double folded(double b,double sd) {
        double mass=0,sum=0;
        for (int i=0;i<=500;i++) {
            double x=i*.001;
            double w=kernel((x-b)/sd)+kernel((x-(1-b))/sd);
            mass+=w;
            sum+=x*w;
        }
        double weight=kernel((b-.5)/sd);
        return (1-weight)*b+weight*(sum/mass);
    }

    private double dispersion(List<Segment> rows) throws IOException {
        if (!legacy) return 0;
        double sd=rows.stream().filter(s->s.baf>0 && Double.isFinite(s.sb))
                .mapToDouble(Segment::sb).average().orElse(0);
        if (!(sd>0)) throw new IOException("2.1.2 needs positive Bf observations with usable sd.BAF");
        return sd;
    }

    private State[] states(double c,boolean fitting,double sd,int normal) {
        int max=fitting ? 7 : 20;
        int n=0;
        for (int k=0;k<=max;k++) n+=(normal==1 ? 1 : k/2+1);
        double denominator=n+(fitting ? 2 : 0); // Two CN=2 states, prior weight 2 during fitting.
        State[] states=new State[n];
        int pos=0;
        double top=0;
        for (int k=0;k<=max;k++) {
            double prior=Math.log((fitting && k==2 ? 2 : 1)/denominator);
            for (int b=0;b<=(normal==1 ? 0 : k/2);b++) {
                double expected=(b*c+(1-c))/(k*c+normal*(1-c));
                if (legacy && k!=0) {
                    expected=folded(expected,sd);
                    top=Math.max(top,expected);
                }
                states[pos++]=new State(k,b,expected,prior);
            }
        }
        if (legacy) states[0]=new State(0,0,top,states[0].prior);
        return states;
    }

    private double[] logRatios(double c,double ploidy,int normal,int max) {
        double[] result=new double[max+1];
        for (int k=0;k<=max;k++) {
            double scale=(1-c)+(double)k/normal*c;
            result[k]=Math.log(average*scale/(ploidy/2*c+1-c));
        }
        return result;
    }

    private static Call best(Segment s,State[] states,double[] ratios,boolean fitting,boolean haploid) {
        double sr=s.sr/Math.sqrt(s.length());
        double sb=fitting ? s.sb/Math.sqrt(s.length()) : s.sb;
        double observed=Math.log(s.ratio);
        boolean hasBaf=!haploid && Double.isFinite(s.baf) && Double.isFinite(sb);
        double best=Double.NEGATIVE_INFINITY;
        State winner=null;
        for (var state:states) {
            double score=logT((ratios[state.cn]-observed)/sr)+state.prior;
            if (hasBaf) score+=logT((state.expected-s.baf)/sb);
            if (score>best) {
                best=score;
                winner=state;
            }
        }
        if (winner==null) return null;
        return new Call(winner.cn,hasBaf ? winner.b : -1,best);
    }

    private List<Point> grid(List<Segment> fit) throws IOException {
        double sd=dispersion(fit);
        var points=new ArrayList<Point>();
        for (int i=0;i<=90;i++) {
            double c=Math.min(1,.1+.01*i);
            State[] states=states(c,true,sd,2);
            for (int j=0;j<=60;j++) {
                double p=1+.1*j;
                double[] r=logRatios(c,p,2,7);
                double sum=0,error=0;
                for (var s:fit) {
                    var call=best(s,states,r,true,false);
                    if (call==null) throw new IOException("Undefined fit at "+s.chr+":"+s.start+". Check segment variance");
                    double change=call.logPosterior-error;
                    double value=sum+change;
                    error=(value-sum)-change;
                    sum=value;
                }
                points.add(new Point(c,p,sum));
            }
        }
        return points;
    }

    void run(List<Segment> all,Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        double maxR=all.stream().mapToDouble(Segment::sr).filter(Double::isFinite).max().orElse(0);
        double maxB=all.stream().mapToDouble(Segment::sb).filter(Double::isFinite).max().orElse(0);
        List<Segment> fit=new ArrayList<>();
        int replaced=0;
        for (var s:all) if (s.used(female)) {
            double sr=s.sr==0 ? maxR : s.sr;
            double sb=s.sb==0 ? maxB : s.sb;
            if (!(sr>0) || (Double.isFinite(s.baf) && sb==0))
                throw new IOException("No usable dispersion for eligible segment "+s.chr+":"+s.start);
            if (s.sr==0 || s.sb==0) replaced++;
            fit.add(new Segment(s.chr,s.start,s.end,s.baf,s.nb,sb,s.ratio,s.nr,sr));
        }
        meta.put("input_segments",all.size());
        meta.put("fit_segments",fit.size());
        if (replaced>0) warnings.add("Replaced zero dispersion with the column maximum in "+replaced
                +" fitting rows only. Check withheld final calls.");
        if (fit.isEmpty()) {
            warnings.add("NO_RESULT. No eligible segments. Check sex, length and N.ratio and N.BAF counts.");
            return;
        }
        var points=grid(fit);
        double peak=points.stream().mapToDouble(Point::score).max().orElseThrow();
        double norm=points.stream().mapToDouble(x->Math.exp(x.score-peak)).sum();
        double[] ordered=points.stream().mapToDouble(Point::score).sorted().toArray();
        int index=ordered.length;
        double cumulative=0;
        while (index>0 && cumulative<.95*norm) cumulative+=Math.exp(ordered[--index]-peak);
        double threshold=ordered[index];
        double cl=1,ch=0,pl=7,ph=0,cellularity=1,ploidy=7;
        int ties=0;
        try (var w=output(dir,"posterior.tsv","cellularity","ploidy","log_score","probability","in_95")) {
            for (Point q:points) {
                if (q.score==peak) {
                    ties++;
                    cellularity=Math.min(cellularity,q.purity);
                    ploidy=Math.min(ploidy,q.ploidy);
                }
                if (q.score>=threshold) {
                    cl=Math.min(cl,q.purity);
                    ch=Math.max(ch,q.purity);
                    pl=Math.min(pl,q.ploidy);
                    ph=Math.max(ph,q.ploidy);
                }
                w.printRecord(q.purity,q.ploidy,q.score,Math.exp(q.score-peak)/norm,q.score>=threshold);
            }
        }
        try (var w=output(dir,"fit.tsv","cellularity","ploidy","cellularity_low","cellularity_high",
                          "ploidy_low","ploidy_high","maxima","segments")) {
            w.printRecord(cellularity,ploidy,cl,ch,pl,ph,ties,fit.size());
        }
        if (ties>1) {
            warnings.add("NO_RESULT for allele calls. Tied optima. Inspect posterior.tsv before selecting a solution.");
            return;
        }
        if (cellularity==.1 || cellularity==1 || ploidy==1 || ploidy==7)
            warnings.add("Optimum at a grid boundary. Review posterior.tsv before interpreting the estimates.");
        calls(dir,all,cellularity,ploidy,warnings);
    }

    private void calls(Path dir,List<Segment> all,double c,double p,List<String> warnings) throws IOException {
        var autosomes=all.stream().filter(s->female ? !s.chr.equals("Y") : !s.xy()).toList();
        State[] diploid=states(c,false,dispersion(autosomes),2);
        State[] haploid=legacy ? null : states(c,false,0,1);
        double[] rd=logRatios(c,p,2,20),rh=logRatios(c,p,1,20);
        int missing=0,partial=0;
        try (var w=output(dir,"calls.tsv","chromosome","start.pos","end.pos","used","CNt","A","B","LPP","status")) {
            for (var s:all) {
                boolean single=!female && s.xy();
                Call x=null;
                String status;
                if (female && s.chr.equals("Y")) status="EXCLUDED_Y";
                else if (single && legacy) status="UNSUPPORTED_LEGACY_HAPLOID";
                else if (!(s.sr>0) || (!single && Double.isFinite(s.baf) && s.sb==0)) status="UNDEFINED_SD";
                else {
                    x=best(s,single ? haploid : diploid,single ? rh : rd,false,single);
                    status=x==null ? "UNDEFINED" : x.minor<0 ? "RATIO_ONLY" : "CALLED";
                }
                if (x==null) missing++;
                else if (x.minor<0) partial++;
                w.printRecord(s.chr,s.start,s.end,s.used(female),x==null?"NA":x.total,
                        x==null || x.minor<0?"NA":x.total-x.minor,x==null || x.minor<0?"NA":x.minor,
                        x==null?"NA":x.logPosterior,status);
            }
        }
        if (missing>0 || partial>0) warnings.add(missing+" excluded or undefined calls and "+partial
                +" ratio-only calls. Review status and original dispersion values in the supplied segments.");
    }
}
