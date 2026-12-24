/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.apache.commons.csv.CSVFormat;

/** Storey q-values, true-null fraction and transformed-scale local FDR. */
final class QvalueNative {
    static final String HELP="""
            qvalue estimate|pi0|lfdr|truncp --input FILE.tsv[.gz] --p-column NAME --out NEW
              [--id-column NAME] [--lambda .05,.1,...,.95] [--pi0-method smoother|bootstrap]
              [--smooth-df 3] [--smooth-log false] [--pi0 VALUE] [--pfdr false]
              [--fdr-level .05] [--lfdr-out true] [--transf probit|logit] [--adj 1.5]
              [--eps 1e-8] [--trunc true] [--monotone true] [--density-coordinates current|pre-4.4]
              One input table is one tested family; identifiers and missing rows are preserved.
              Writes rows.tsv, pi0.tsv and lambda.tsv. truncp scales by the largest observed P.
            """;
    record Estimates(double pi0,double[] lambda,double[] pi0Lambda,double[] pi0Smooth,double[] qvalues,double[] lfdr) {}
    private record Pi(double value,double[] grid,double[] points,double[] smooth) {}
    private record Input(double[] p,List<String> ids) {}
    static final Set<String> OPTIONS=Set.of("input","out","id-column","p-column","lambda","pi0-method","smooth-df",
            "smooth-log","pi0","pfdr","fdr-level","lfdr-out","transf","adj","eps","trunc","monotone","density-coordinates");
    private QvalueNative() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")){out.print(HELP);return 0;}
        try {
            String op=args[0];
            if(!Set.of("estimate","pi0","lfdr","truncp").contains(op))throw new IllegalArgumentException("Expected estimate, pi0, lfdr or truncp");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("qvalue",op,opts,out,err,(dir,m,w)->{
                Path input=Path.of(FollowupSupport.required(opts,"input"));
                Input data=read(input,opts);
                boolean q=op.equals("estimate") || op.equals("truncp");
                boolean lfdr=op.equals("lfdr") || (q && bool(opts,"lfdr-out",true));
                double[] p=op.equals("truncp")?QvalueEmpirical.rescaleTruncated(data.p):data.p;
                Estimates fit=analyze(p,opts,q,lfdr);
                double level=num(opts,"fdr-level",Double.NaN);
                if(opts.containsKey("fdr-level") && !(level>0 && level<=1))throw new IOException("fdr-level must be in (0,1]");
                int n=(int)Arrays.stream(data.p).filter(Double::isFinite).count();
                try(var rows=VariantScoreAnalysis.output(dir,"rows.tsv","row","id","p","qvalue","lfdr","significant");
                    var pi=VariantScoreAnalysis.output(dir,"pi0.tsv","pi0","pi1","n");
                    var grid=VariantScoreAnalysis.output(dir,"lambda.tsv","lambda","pi0_lambda","pi0_smooth")){
                    pi.printRecord(fit.pi0,1-fit.pi0,n);
                    for(int i=0;i<data.p.length;i++){
                        double adj=q?fit.qvalues[i]:Double.NaN;
                        String reportedQ=q && Double.isNaN(adj) && Double.isFinite(data.p[i])?"NaN":txt(adj);
                        rows.printRecord(i+1,data.ids==null?String.valueOf(i+1):data.ids.get(i),txt(data.p[i]),reportedQ,lfdr?txt(fit.lfdr[i]):"NA",
                                Double.isFinite(level)&&Double.isFinite(adj)?(adj<=level?"TRUE":"FALSE"):"NA");
                    }
                    for(int i=0;i<fit.lambda.length;i++)grid.printRecord(fit.lambda[i],fit.pi0Lambda[i],
                            fit.pi0Smooth.length==0?"NA":txt(fit.pi0Smooth[i]));
                }
                m.put("complete_p_values",n);m.put("input_rows",p.length);m.put("source_sha256",FollowupSupport.hash(input));
                m.put("pi0",fit.pi0);m.put("pi0_method",opts.containsKey("pi0")?"supplied":opts.getOrDefault("pi0-method","smoother"));
                if(lfdr)m.put("density_coordinates",opts.getOrDefault("density-coordinates","current"));
                if(q && bool(opts,"pfdr",false) && Arrays.stream(p).anyMatch(v->v==0))
                    w.add("The stock pFDR expression is undefined at an observed P of exactly zero. Those q-values are NaN.");
            });
        }catch(IllegalArgumentException e){err.println("FAIL2. "+e.getMessage());return 2;}
    }
    private static String txt(double x){return Double.isNaN(x)?"NA":Double.toString(x);}
    private static Input read(Path p,Map<String,String> opts)throws IOException{
        String pcol=opts.getOrDefault("p-column","p"), id=opts.get("id-column");
        List<String> ids=id==null?null:new ArrayList<>();
        double[] values=new double[4096];int count=0;
        var fmt=CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try(var reader=FollowupSupport.textReader(p);var t=fmt.parse(reader)){
            var it=t.iterator();if(!it.hasNext())throw new IOException("Empty input table");
            var h=it.next().toList();
            if(h.stream().anyMatch(String::isBlank)||new HashSet<>(h).size()!=h.size())throw new IOException("Blank or duplicate column names");
            int pc=h.indexOf(pcol),ic=id==null?-1:h.indexOf(id);
            if(pc<0 || (id!=null && ic<0))throw new IOException("Missing requested P or identifier column");
            while(it.hasNext()){
                var r=it.next();if(r.size()!=h.size())throw new IOException("Incorrect width at input row "+(count+1));
                if(ic>=0)ids.add(r.get(ic));
                if(count==values.length)values=Arrays.copyOf(values,values.length+values.length/2);
                String v=r.get(pc).strip();
                if(v.isEmpty() || v.equals("NA") || v.equals("NaN") || v.equals("."))values[count]=Double.NaN;
                else values[count]=finite(v,"P at input row "+(count+1));
                count++;
            }
        }
        return new Input(Arrays.copyOf(values,count),ids);
    }
    static boolean bool(Map<String,String> o,String key,boolean d)throws IOException {
        return switch(o.getOrDefault(key,String.valueOf(d)).toLowerCase(Locale.ROOT)){
            case "true"->true;case "false"->false;default->throw new IOException("Expected true or false for "+key);
        };
    }
    private static double finite(String s,String name)throws IOException {
        try{double x=Double.parseDouble(s);if(Double.isFinite(x))return x;}catch(NumberFormatException ignored){}
        throw new IOException("Expected a finite number for "+name);
    }
    static double num(Map<String,String> o,String key,double d)throws IOException {
        return o.containsKey(key)?finite(o.get(key),key):d;
    }
    static double quantile(double[] x,double p){
        double h=(x.length-1)*p;int i=(int)h;return x[i]+(h-i)*(x[Math.min(i+1,x.length-1)]-x[i]);
    }

    static Estimates analyze(double[] raw,Map<String,String> opts,boolean withQvalues,boolean withLfdr)throws IOException {
        for(double p:raw)if(!Double.isNaN(p) && !(p>=0 && p<=1))throw new IOException("P values must be finite in [0,1] or missing");
        int observed=0;for(double p:raw)if(Double.isFinite(p))observed++;
        double[] sorted=new double[observed];int index=0;
        for(double p:raw)if(Double.isFinite(p))sorted[index++]=p;
        Arrays.sort(sorted);
        int n=sorted.length;
        if(n==0 && !(withQvalues && !withLfdr && opts.containsKey("pi0")))throw new IOException("No observed P values");
        Pi pi;
        if(opts.containsKey("pi0")){
            double v=num(opts,"pi0",1);if(!(v>0 && v<=1))throw new IOException("pi0 must be in (0,1]");
            pi=new Pi(v,new double[0],new double[0],new double[0]);
        }else pi=estimatePi(sorted,opts);
        double[] q=new double[0],lfdr=new double[0];
        if(withQvalues){
            boolean pfdr=bool(opts,"pfdr",false);double[] adj=new double[n];double minimum=1;
            for(int i=n-1;i>=0;i--){
                double p=sorted[i];
                // Use the stock expression, including cancellation and the 0/0 boundary.
                double denominator=(i+1.)*(pfdr?1-Math.pow(1-p,n):1);
                minimum=Math.min(minimum,p*n/denominator);adj[i]=pi.value*minimum;
            }
            q=restore(raw,sorted,adj);
        }
        if(withLfdr)lfdr=restore(raw,sorted,local(sorted,pi.value,opts));
        return new Estimates(pi.value,pi.grid,pi.points,pi.smooth,q,lfdr);
    }
    private static double[] restore(double[] input,double[] sorted,double[] fitted){
        double[] result=new double[input.length];
        for(int i=0;i<input.length;i++)result[i]=Double.isNaN(input[i])?Double.NaN:fitted[Arrays.binarySearch(sorted,input[i])];
        return result;
    }
    private static int lowerBound(double[] sorted,double v){
        int lo=0,hi=sorted.length;
        while(lo<hi){int mid=(lo+hi)>>>1;if(sorted[mid]<v)lo=mid+1;else hi=mid;}
        return lo;
    }
    static double[] lambdaGrid(Map<String,String> opts)throws IOException {
        double[] grid;
        if(opts.containsKey("lambda")){
            String[] tokens=opts.get("lambda").split(",",-1);grid=new double[tokens.length];
            for(int i=0;i<tokens.length;i++)grid[i]=finite(tokens[i].strip(),"lambda");
            Arrays.sort(grid);
        }else{
            grid=new double[19];for(int i=0;i<19;i++)grid[i]=.05+i*.05;grid[18]=.95;
        }
        String method=opts.getOrDefault("pi0-method","smoother");
        if(!Set.of("smoother","bootstrap").contains(method))throw new IOException("Unknown pi0-method");
        if(grid.length!=1 && grid.length<4)throw new IOException("Supply one lambda or at least four");
        for(double l:grid)if(!(l>=0 && l<1))throw new IOException("lambda must be in [0,1)");
        return grid;
    }
    private static Pi estimatePi(double[] sorted,Map<String,String> opts)throws IOException {
        double[] grid=lambdaGrid(opts);
        String method=opts.getOrDefault("pi0-method","smoother");
        if(grid.length>1 && sorted[sorted.length-1]<grid[grid.length-1])throw new IOException("No observed P reaches the largest lambda: the original multi-threshold pi0 estimates are undefined; lower the grid or use truncp");
        int m=sorted.length;double[] points=new double[grid.length],smooth=new double[0];int[] counts=new int[grid.length];
        for(int i=0;i<grid.length;i++){
            counts[i]=m-lowerBound(sorted,grid[i]);
            // Scalar pi0est uses mean(p >= lambda) / (1 - lambda). Combining the
            // denominators can move a q-value across a strict selection cutoff.
            points[i]=grid.length==1 ? ((double)counts[i]/m)/(1-grid[i]) : counts[i]/(m*(1-grid[i]));
        }
        double pi=points[0];
        if(grid.length>1 && method.equals("bootstrap")){
            double[] a=points.clone();Arrays.sort(a);double minpi=quantile(a,.1),best=Double.POSITIVE_INFINITY;
            for(int i=0;i<grid.length;i++){
                double d=points[i]-minpi,l=1-grid[i],w=counts[i];
                double mse=(w/((double)m*m*l*l))*(1-w/m)+d*d;
                if(mse<best){best=mse;pi=points[i];}else if(mse==best)pi=Math.min(pi,points[i]);
            }
        }else if(grid.length>1){
            double df=num(opts,"smooth-df",3);
            if(!(df>1 && df<=grid.length))throw new IOException("smooth-df must exceed 1 and be no larger than the number of lambda values");
            boolean log=bool(opts,"smooth-log",false);double[] transformed=points.clone();
            if(log)for(int i=0;i<transformed.length;i++)transformed[i]=Math.log(transformed[i]);
            var spline=QvalueNativeSpline.fit(grid,transformed,df);
            smooth=new double[grid.length];
            for(int i=0;i<grid.length;i++){double s=spline.at(grid[i]);smooth[i]=log?Math.exp(s):s;}
            pi=smooth[smooth.length-1];
        }
        if(!(pi>0) || !Double.isFinite(pi))throw new IOException("Estimated pi0 is nonpositive or undefined; inspect the P family and lambda grid");
        return new Pi(Math.min(pi,1),grid,points,smooth);
    }
    private static double[] local(double[] p,double pi,Map<String,String> opts)throws IOException{
        if(p.length<2)throw new IOException("density() needs at least two nonmissing P values");
        double eps=num(opts,"eps",1e-8),adj=num(opts,"adj",1.5);
        if(!(eps>0 && eps<.5 && 1-eps<1 && adj>0))throw new IOException("Use 0 < eps < .5 (representable away from 1) and positive adj");
        String method=opts.getOrDefault("transf","probit");
        boolean probit=switch(method){case "probit"->true;case "logit"->false;default->throw new IOException("Expected probit or logit");};
        double[] x=new double[p.length];
        for(int i=0;i<p.length;i++)x[i]=probit?Normal.quantile(Math.min(1-eps,Math.max(eps,p[i])),0,1,true,false):
                Math.log((p[i]+eps)/(1-p[i]+eps));
        boolean old=switch(opts.getOrDefault("density-coordinates","current")){
            case "pre-4.4"->true;case "current"->false;default->throw new IOException("Use density-coordinates current or pre-4.4");
        };
        var spline=densitySpline(x,adj,old);
        boolean trunc=bool(opts,"trunc",true),monotone=bool(opts,"monotone",true);
        double[] result=new double[x.length];
        for(int i=0;i<x.length;i++){
            double ex=Math.exp(x[i]);
            double jacobian=probit?Math.exp(-.5*x[i]*x[i])/Math.sqrt(2*Math.PI):ex/((1+ex)*(1+ex));
            double f=pi*jacobian/spline.at(x[i]);
            result[i]=trunc?Math.min(1,f):f;
            if(monotone && i>0)result[i]=Math.max(result[i-1],result[i]);
        }
        return result;
    }
    private static QvalueNativeSpline densitySpline(double[] x,double adjust,boolean old)throws IOException{
        int n=x.length,grid=512;
        double mean=Arrays.stream(x).average().orElseThrow(),ss=0;
        for(double v:x)ss+=(v-mean)*(v-mean);
        double sd=Math.sqrt(ss/(n-1)),a=Math.min(sd,(quantile(x,.75)-quantile(x,.25))/1.34);
        if(a==0)a=sd==0?(x[0]==0?1:Math.abs(x[0])):sd;
        double bw=.9*a*Math.pow(n,-.2)*adjust;
        double from=x[0]-3*bw,to=x[n-1]+3*bw,lo=from-4*bw,up=to+4*bw,step=(up-lo)/(grid-1);
        if(!(step>0) || !Double.isFinite(step))throw new IOException("density bandwidth produces a degenerate grid");
        double[] bin=new double[grid],kernel=new double[grid],conv=new double[grid];
        for(double v:x){
            double pos=(v-lo)/step;int j=(int)Math.floor(pos);double frac=pos-j;
            if(j>=0 && j<grid)bin[j]+=(1-frac)/n;
            if(j+1>=0 && j+1<grid)bin[j+1]+=frac/n;
        }
        double kernelStep=old?(2*(up-lo)/(2*grid-1)):step;
        for(int j=0;j<grid;j++){double z=j*kernelStep/bw;kernel[j]=Math.exp(-.5*z*z)/(Math.sqrt(2*Math.PI)*bw);}
        // Direct evaluation of stats' zero-padded, binned Gaussian convolution at 512 points.
        for(int i=0;i<grid;i++)for(int j=0;j<grid;j++)conv[i]+=bin[j]*kernel[Math.abs(i-j)];
        double[] dx=new double[grid],dy=new double[grid];
        for(int i=0;i<grid;i++) {
            dx[i]=from+i*((to-from)/(grid-1));double pos=(dx[i]-lo)/step;
            int j=(int)Math.floor(pos);double frac=pos-j;
            dy[i]=conv[j]*(1-frac)+conv[j+1]*frac;
        }
        return QvalueNativeSpline.fit(dx,dy,Double.NaN);
    }
}
