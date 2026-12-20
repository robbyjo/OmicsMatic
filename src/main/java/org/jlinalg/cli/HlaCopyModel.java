/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.function.ToDoubleFunction;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Numerical LOHHLA profile for one observed pair. No sequence alignment or HLA typing. */
final class HlaCopyModel {
    static final int WIDTH=150;
    private final String region, first, second, minor;
    private final int minimum;
    private final double purity, ploidy, factor, mixture;
    private final NavigableMap<Integer,Depth> a=new TreeMap<>(), b=new TreeMap<>();
    private final List<Site> covered=new ArrayList<>();
    private int supplied;

    HlaCopyModel(Map<String,String> opts) throws IOException {
        region=HlaCopyCli.label("region",opts);
        first=HlaCopyCli.label("allele1",opts);
        second=HlaCopyCli.label("allele2",opts);
        if (first.equals(second)) throw new IOException("Provide distinct allele identifiers");
        minimum=count(opts.getOrDefault("min-depth","10"),"min-depth");
        minor=opts.containsKey("sequenza-minor") ? Integer.toString(count(opts.get("sequenza-minor"),"sequenza-minor")) : "NA";
        purity=number(required(opts,"purity"),"purity");
        ploidy=number(required(opts,"ploidy"),"ploidy");
        if (!(purity>0 && purity<=1 && ploidy>0))
            throw new IOException("Use purity in (0,1] and positive ploidy");
        factor=total(opts,"normal-total")/(double)total(opts,"tumor-total");
        mixture=2*(1-purity)+purity*ploidy;
        if (!Double.isFinite(mixture/purity)) throw new IOException("Copy number outside numeric range");
    }

    private static long total(Map<String,String> opts,String key) throws IOException {
        String v=required(opts,key);
        try {
            if (v.matches("[0-9]+") && Long.parseLong(v)>0) return Long.parseLong(v);
        } catch (NumberFormatException e) { /* Report column only. */ }
        throw new IOException("Use a positive 64-bit integer for "+key);
    }

    private static int count(String v,String k) throws IOException {
        try { if (v.matches("[0-9]+")) return Integer.parseInt(v); }
        catch (NumberFormatException e) { /* Report column only. */ }
        throw new IOException("Expected nonnegative integer in "+k);
    }

    private static int read(CSVRecord r,String k) throws IOException {
        return count(field(r,k),k);
    }

    private record Depth(double tumor,double normal) {
        double ratio() { return tumor/normal; }
    }

    private static double log(double x) { return Math.log(x)/Math.log(2); }

    private static final class Site {
        final int x,y;
        final double[] u,v;
        Site(int x,int y,double[] u,double[] v) {
            this.x=x; this.y=y; this.u=u; this.v=v;
        }
    }

    private double[] measurement(CSVRecord r,Depth d,String side) throws IOException {
        double n=read(r,"unique_normal"+side),t=read(r,"unique_tumor"+side);
        return new double[]{d.tumor,d.normal,log(d.ratio()*factor),
                log((d.ratio()+0.0001)*factor),log(((t+1)/(n+1)+0.0001)*factor)};
    }

    private void load(Path depths,Path pairs) throws IOException {
        try (var table=open(depths,"allele","position","tumor","normal")) {
            for (var r:table) {
                int side=read(r,"allele"),pos=read(r,"position");
                if (pos==0 || (side!=1 && side!=2)) throw new IOException("Use positive positions and allele 1 or 2");
                Depth d=new Depth(read(r,"tumor"),read(r,"normal"));
                if ((side==1?a:b).putIfAbsent(pos,d)!=null) throw new IOException("Duplicate coverage position");
            }
        }
        a.values().removeIf(d->d.normal<=minimum);
        b.values().removeIf(d->d.normal<=minimum);
        int lastX=0,lastY=0;
        Map<Integer,String> counts1=new HashMap<>(),counts2=new HashMap<>();
        try (var table=open(pairs,"site1","site2","unique_tumor1","unique_normal1","unique_tumor2","unique_normal2")) {
            for (var r:table) {
                int x=read(r,"site1"),y=read(r,"site2");
                if (x==0 || y==0 || x<lastX || y<lastY || (x==lastX && y==lastY))
                    throw new IOException("Use distinct ordered, positive coordinate pairs");
                lastX=x; lastY=y;
                checkCounts(r,counts1,x,"1");
                checkCounts(r,counts2,y,"2");
                supplied++;
                if (a.containsKey(x) && b.containsKey(y))
                    covered.add(new Site(x,y,measurement(r,a.get(x),"1"),measurement(r,b.get(y),"2")));
            }
        }
    }

    private static void checkCounts(CSVRecord row,Map<Integer,String> counts,int pos,String side) throws IOException {
        String v=read(row,"unique_normal"+side)+"/"+read(row,"unique_tumor"+side);
        String old=counts.putIfAbsent(pos,v);
        if (old!=null && !v.equals(old)) throw new IOException("Inconsistent unique depths for a repeated position");
    }

    private static double median(double[] sorted) {
        int n=sorted.length;
        if (n==0) return Double.NaN;
        return n%2!=0?sorted[n/2]:sorted[n/2-1]*0.5+sorted[n/2]*0.5;
    }

    private static <E> double middle(Collection<E> values,ToDoubleFunction<E> extract) {
        return median(values.stream().mapToDouble(extract).filter(x->!Double.isNaN(x)).sorted().toArray());
    }

    private record Bin(long start,double combined,double left,double right) {}

    private Bin bin(int position) throws IOException {
        long start=Math.min(a.firstKey(),b.firstKey()),end=Math.max(a.lastKey(),b.lastKey());
        long size=(end-start)/WIDTH;
        if (size<1) throw new IOException("Covered span too short for the 150-base bin grid");
        long index=Math.min(size-1,(position-start)/WIDTH);
        long lo=start+index*WIDTH,hi=index==size-1 ? end+1:lo+WIDTH;
        // The reference includes both endpoints for the depth medians, then
        // assigns each mismatch to exactly one half-open interval.
        int limit=(int)Math.min(Integer.MAX_VALUE,hi);
        var left=a.subMap((int)lo,true,limit,true).values();
        var right=b.subMap((int)lo,true,limit,true).values();
        double t=middle(left,Depth::tumor)+middle(right,Depth::tumor);
        double n=middle(left,Depth::normal)+middle(right,Depth::normal);
        return new Bin(lo,log(t/n*factor),middle(left,d->log(d.ratio()*factor)),middle(right,d->log(d.ratio()*factor)));
    }

    private static void collapse(List<Site> sites,boolean byFirst) {
        Map<Integer,List<double[]>> runs=new LinkedHashMap<>();
        for (Site s:sites) runs.computeIfAbsent(byFirst?s.x:s.y,k->new ArrayList<>()).add(byFirst?s.v:s.u);
        for (var run:runs.values()) if (run.size()>1) {
            for (int j=0;j<5;j++) {
                int col=j;
                double value=j>=3 ? middle(run,x->x[col]) : run.stream().mapToDouble(x->x[col]).average().orElseThrow();
                for (var row:run) row[j]=value;
            }
        }
    }

    private static String fmt(double x) {
        if (Double.isNaN(x)) return "NA";
        if (x==Double.NEGATIVE_INFINITY) return "-Inf";
        if (x==Double.POSITIVE_INFINITY) return "Inf";
        return Double.toString(x);
    }

    private record Moments(int n,double mean,double variance) {
        static Moments of(double[] x) {
            double avg=Arrays.stream(x).average().orElse(Double.NaN);
            double ss=Arrays.stream(x).map(v->(v-avg)*(v-avg)).sum();
            return new Moments(x.length,avg,x.length<2?Double.NaN:ss/(x.length-1));
        }
        double error2() { return variance/n; }
        boolean precise(double se) {
            return n>=2 && se>10*Math.ulp(1.0)*Math.abs(mean) && Double.isFinite(se);
        }
    }

    private static double pval(double t,double df) {
        return 2*jdistlib.T.cumulative(-Math.abs(t),df,true,false);
    }

    private static void tests(Map<String,String> result,List<Site> rows,int col,String suffix) {
        var x=Moments.of(rows.stream().mapToDouble(s->s.u[col]).toArray());
        var y=Moments.of(rows.stream().mapToDouble(s->s.v[col]).toArray());
        var d=Moments.of(rows.stream().mapToDouble(s->s.u[col]-s.v[col]).toArray());
        double se=Math.sqrt(d.error2());
        double paired=d.precise(se)?pval(d.mean/se,d.n-1):Double.NaN;
        double sx=x.error2(),sy=y.error2();
        double joint=Math.sqrt(sx+sy);
        double df=(sx+sy)*(sx+sy)/(sx*sx/(x.n-1)+sy*sy/(y.n-1));
        double welch=x.precise(joint)&&y.precise(joint)?pval((x.mean-y.mean)/joint,df):Double.NaN;
        result.put("PVal"+suffix,fmt(paired));
        result.put("UnPairedPval"+suffix,fmt(welch));
    }

    private static void interval(Map<String,String> out,String name,List<double[]> data,int col) throws IOException {
        double[] values=data.stream().mapToDouble(v->v[col]).filter(x->!Double.isNaN(x)).sorted().toArray();
        if (Arrays.stream(values).anyMatch(v->!Double.isFinite(v))) throw new IOException("Nonfinite copy number");
        var stats=Moments.of(values);
        double se=Math.sqrt(stats.error2());
        double radius=stats.precise(se)?-jdistlib.T.quantile(.025,stats.n-1,true,false)*se:Double.NaN;
        out.put(name,fmt(median(values)));
        // A t interval for the mean accompanies the median estimate.
        out.put(name+"_lower",fmt(stats.mean-radius));
        out.put(name+"_upper",fmt(stats.mean+radius));
    }

    private double copies(double ratio,double fraction) {
        return (purity-1+fraction*Math.pow(2,ratio)*mixture)/purity;
    }

    private static final String SITE_FIELDS="missMatchseq1 logR_type1 TumorCov_type1 missMatchseq2 logR_type2 "
            +"TumorCov_type2 NormalCov_type1 NormalCov_type2 logRcombined BAFcombined binlogRCombined "
            +"binlogRtype1 binlogRtype2 binNum nAcombined nBcombined nAcombinedBin nBcombinedBin "
            +"nAsep nAsepBin nBsep nBsepBin expectedBAF";

    void estimate(Path depths,Path pairs,Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        load(depths,pairs);
        meta.put("coverage_threshold_exclusive",minimum);
        meta.put("bin_width",WIDTH);
        meta.put("purity",purity);
        meta.put("ploidy",ploidy);
        meta.put("normal_to_tumor_total",factor);
        meta.put("pairs_supplied",supplied);
        meta.put("pairs_covered",covered.size());
        if (covered.size()<supplied) warnings.add((supplied-covered.size())+" pairs lack two covered positions. "
                +"Check normal depths, missing positions and --min-depth.");
        if (covered.isEmpty()) warnings.add("NO_RESULT. No paired mismatches pass the coverage filter.");
        var sites1=new HashSet<Integer>();
        var sites2=new HashSet<Integer>();
        long positive=0;
        for (var row:covered) {
            sites1.add(row.x);
            sites2.add(row.y);
            if (row.u[2]>row.v[2]) positive++;
        }
        double left=middle(sites1,i->log(a.get(i).ratio()*factor));
        double right=middle(sites2,i->log(b.get(i).ratio()*factor));
        collapse(covered,true);
        collapse(covered,false);
        var seenX=new HashSet<Integer>();
        var seenY=new HashSet<Integer>();
        List<Site> rows=covered.stream().filter(s->seenX.add(s.x)).filter(s->seenY.add(s.y)).toList();
        if (rows.size()!=covered.size()) warnings.add("Repeated positions collapsed for copy and t tests. "
                +"Covered mismatch count retains all paired rows.");
        meta.put("distinct_pairs_used",rows.size());
        List<double[]> all=new ArrayList<>(), binned=new ArrayList<>();
        var bins=new HashMap<Integer,Bin>();
        long previous=-1;
        try (var sites=output(dir,"sites.tsv",SITE_FIELDS.split(" "))) {
            for (Site s:rows) {
                int id=(s.x-Math.min(a.firstKey(),b.firstKey()))/WIDTH;
                Bin window=bins.get(id);
                if (window==null) {
                    window=bin(s.x);
                    bins.put(id,window);
                }
                double t=s.u[0]+s.v[0];
                double ratio=log(t/(s.u[1]+s.v[1])*factor),f=s.u[0]/t;
                double[] values={copies(ratio,f),copies(ratio,1-f),copies(window.combined,f),copies(window.combined,1-f),
                        copies(s.u[2],.5),copies(window.left,.5),copies(s.v[2],.5),copies(window.right,.5)};
                all.add(values);
                if (window.start!=previous) binned.add(values);
                previous=window.start;
                double expected=(1-purity+purity*values[4])/(2-2*purity+purity*(values[4]+values[6]));
                sites.printRecord(s.x,fmt(s.u[2]),fmt(s.u[0]),s.y,fmt(s.v[2]),fmt(s.v[0]),fmt(s.u[1]),fmt(s.v[1]),
                        fmt(ratio),fmt(f),fmt(window.combined),fmt(window.left),fmt(window.right),window.start,
                        fmt(values[0]),fmt(values[1]),fmt(values[2]),fmt(values[3]),fmt(values[4]),fmt(values[5]),
                        fmt(values[6]),fmt(values[7]),fmt(expected));
            }
        }
        meta.put("occupied_bins",binned.size());
        Map<String,String> result=new LinkedHashMap<>();
        result.put("region",region);
        result.put("HLA_A_type1",first);
        result.put("HLA_A_type2",second);
        result.put("HLAtype1Log2MedianCoverage",fmt(middle(a.values(),d->log(d.ratio()*factor))));
        result.put("HLAtype2Log2MedianCoverage",fmt(middle(b.values(),d->log(d.ratio()*factor))));
        result.put("HLAtype1Log2MedianCoverageAtSites",fmt(left));
        result.put("HLAtype2Log2MedianCoverageAtSites",fmt(right));
        for (int bin=0;bin<=1;bin++) for (int side=0;side<=1;side++) {
            List<double[]> selected=bin==0?all:binned;
            String tag=bin==0?"":"Bin";
            String key="HLA_type"+(side+1)+"copyNum_";
            interval(result,key+"withoutBAF"+tag,selected,4+side*2+bin);
            interval(result,key+"withBAF"+tag,selected,side+2*bin);
        }
        tests(result,rows,3,"");
        tests(result,rows,4,"_unique");
        boolean unknown=Double.isNaN(left)||Double.isNaN(right);
        if (!unknown && left==right) warnings.add("Equal mismatch medians. The upstream convention places "
                +"the first allele in LossAllele. Review this tie manually.");
        result.put("LossAllele",unknown?"NA":left>right?second:first);
        result.put("KeptAllele",unknown?"NA":left>right?first:second);
        result.put("numMisMatchSitesCov",Integer.toString(covered.size()));
        double share=positive/(double)covered.size();
        result.put("propSupportiveSites",fmt(100*Math.max(share,1-share)));
        if (result.containsValue("NA") || result.containsValue("-Inf") ||
                all.stream().anyMatch(row->Arrays.stream(row).anyMatch(Double::isNaN)))
            warnings.add("Unavailable statistics retained. Review missing depth, zero counts, constant evidence, "
                    +"the number of bins and the number of informative paired sites.");
        result.put("sequenza_minor",minor);
        try (var table=output(dir,"prediction.tsv",result.keySet().toArray(String[]::new))) {
            table.printRecord(result.values().toArray());
        }
    }
}
