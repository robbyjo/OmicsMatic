/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.genetics.FumaFisherExact;
import org.jlinalg.ols.Ols;
import org.jlinalg.ols.OlsOptions;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

/** Prepared gene-model dosage regressions and fixed-margin carrier association tables. */
final class PeacokAssociation {
    static final String HELP = """
            peacok quantitative --input TSV[.gz] --phenotype NAME --genotypes G1,G2 --out NEW
              [--covariates X,Y] [--stratum COLUMN] [--min-carriers N]
              Include a unique sample column, numerical outcomes, nonnegative gene-model dosages,
              and pre-encoded numerical covariates. NA, dot and blank denote a missing value.
              Model: outcome ~ 1 + genotype + covariates, separately within each supplied stratum.
            peacok fisher --counts TSV[.gz] --out NEW
              Required integer columns: case_carrier,case_noncarrier,control_carrier,control_noncarrier.
              Metadata columns are retained. Zero pseudocount, two-sided fixed-margin Fisher P,
              conditional odds and central exact 95% CI, plus sample odds and log-Wald 95% limits.
            Both commands write associations.tsv. Each table row preserves its analysis status.
            """;
    private static final List<String> COUNT = List.of("case_carrier","case_noncarrier","control_carrier","control_noncarrier");
    private static final List<String> FISHER = List.of("fisher_p","log_fisher_p","conditional_odds_ratio",
            "conditional_ci_lower","conditional_ci_upper","cross_product_odds_ratio","cross_product_ci_lower","cross_product_ci_upper","fisher_status");
    private record Observation(double y,double[] genotype,double[] covariates) {}
    private PeacokAssociation() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        String op=args[0];
        try {
            boolean quant=op.equals("quantitative");
            if(!quant && !op.equals("fisher")) throw new IllegalArgumentException("Expected quantitative or fisher");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),quant?
                    Set.of("input","phenotype","genotypes","covariates","stratum","min-carriers","out"):Set.of("counts","out"));
            return VariantScoreAnalysis.execute("peacok",op,opts,out,err,(dir,m,w)->{
                Path path=Path.of(FollowupSupport.required(opts,quant?"input":"counts"));
                try(var r=FollowupSupport.textReader(path)){
                    if(quant) quantitative(r,dir,opts,m); else fisher(r,dir,m);
                }
                m.put("source_sha256",FollowupSupport.hash(path));
            });
        } catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage()+". See peacok --help.");return 2;}
    }
    private static List<String> header(BufferedReader r) throws IOException {
        String line=r.readLine();
        if(line==null) throw new IOException("Empty table");
        List<String> h=Arrays.asList(line.split("\\t",-1));
        if(h.stream().anyMatch(String::isBlank)||new HashSet<>(h).size()!=h.size()) throw new IOException("Blank or repeated column name");
        return h;
    }
    private static int index(List<String> h,String name) throws IOException {
        int col=h.indexOf(name);if(col<0) throw new IOException("Missing column "+name);return col;
    }
    private static boolean missing(String x){return x.isBlank()||x.equals("NA")||x.equals(".");}
    private static double numeric(String x)throws IOException {
        if(missing(x))return Double.NaN;
        try{double d=Double.parseDouble(x);if(Double.isFinite(d))return d;}catch(NumberFormatException ignored){}
        throw new IOException("Expected finite numerical value or NA: "+x);
    }
    private static String txt(double x){return Double.isNaN(x)?"NA":Double.toString(x);}
    private static List<String> names(String s){
        return s==null?List.of():Arrays.stream(s.split(",",-1)).map(String::strip).toList();
    }
    private static int[] indices(List<String> h,List<String> n)throws IOException{
        int[] res=new int[n.size()];for(int i=0;i<res.length;i++)res[i]=index(h,n.get(i));return res;
    }
    private static double[] values(String[] row,int[] ix)throws IOException{
        double[] v=new double[ix.length];for(int i=0;i<v.length;i++)v[i]=numeric(row[ix[i]]);return v;
    }
    private static void quantitative(BufferedReader r,Path dir,Map<String,String> opts,Map<String,Object> m)throws IOException{
        var h=header(r);var phenotype=FollowupSupport.required(opts,"phenotype");
        var g=names(FollowupSupport.required(opts,"genotypes"));var c=names(opts.get("covariates"));
        var stratum=opts.get("stratum");var roles=new ArrayList<>(List.of("sample",phenotype));roles.addAll(g);roles.addAll(c);
        if(stratum!=null)roles.add(stratum);
        if(new HashSet<>(roles).size()!=roles.size()||roles.stream().anyMatch(String::isBlank))
            throw new IOException("Column roles must be unique and nonempty");
        int sid=index(h,"sample"),outcome=index(h,phenotype),str=stratum==null?-1:index(h,stratum);
        var gs=indices(h,g);var cs=indices(h,c);int threshold=FollowupSupport.integer(opts,"min-carriers",0,0,Integer.MAX_VALUE);
        var groups=new LinkedHashMap<String,List<Observation>>();var ids=new HashSet<String>();
        String line;
        while((line=r.readLine())!=null){
            var v=line.split("\\t",-1);
            if(v.length!=h.size()||missing(v[sid])||!ids.add(v[sid]))throw new IOException("Wrong row width, missing or duplicate sample");
            if(str>=0 && missing(v[str]))throw new IOException("Missing stratum for a supplied sample");
            var x=values(v,gs);for(double d:x)if(d<0)throw new IOException("Negative precomputed dosage");
            groups.computeIfAbsent(str<0?"all":v[str],k->new ArrayList<>()).add(new Observation(numeric(v[outcome]),x,values(v,cs)));
        }
        if(ids.isEmpty())throw new IOException("No sample rows");
        try(var t=VariantScoreAnalysis.output(dir,"associations.tsv","stratum","phenotype","genotype","n_samples","n_carriers","n_noncarriers",
                "median_carriers","median_noncarriers","n_fit","df","beta","se","lower_95","upper_95","p_value","aliased_covariates","status")){
            for(var entry:groups.entrySet())for(int k=0;k<gs.length;k++){
                var a=quant(entry.getValue(),k,c,threshold);
                var row=new ArrayList<Object>(List.of(entry.getKey(),phenotype,g.get(k)));row.addAll(a);t.printRecord(row.toArray());
            }
        }
        m.put("strata",groups.size());m.put("samples",ids.size());m.put("models",g);m.put("covariates",c);m.put("min_carriers",threshold);
    }
    private static double median(List<Double> list){
        if(list.isEmpty())return Double.NaN;list.sort(null);int n=list.size();
        return n%2==1?list.get(n/2):list.get(n/2-1)/2+list.get(n/2)/2;
    }
    private static List<Object> quant(List<Observation> all,int k,List<String> covariates,int threshold){
        var carriers=new ArrayList<Double>();var noncarriers=new ArrayList<Double>();
        var complete=new ArrayList<Observation>();
        for(var o:all){
            if(Double.isNaN(o.y)||Double.isNaN(o.genotype[k]))continue;
            (o.genotype[k]>0?carriers:noncarriers).add(o.y);
            if(Arrays.stream(o.covariates).noneMatch(Double::isNaN))complete.add(o);
        }
        var row=new ArrayList<Object>(List.of(carriers.size()+noncarriers.size(),carriers.size(),noncarriers.size(),
                txt(median(carriers)),txt(median(noncarriers)),complete.size()));
        String status=null;int df=0;
        var dropped=new ArrayList<String>();
        double[] stats=new double[5];Arrays.fill(stats,Double.NaN);
        if(carriers.size()<threshold)status="BELOW_MIN_CARRIERS";
        else if(complete.isEmpty())status="NO_COMPLETE_ROWS";
        else {
            int n=complete.size();double[] y=new double[n];double[][] columns=new double[2+covariates.size()][n];
            for(int i=0;i<n;i++){
                var o=complete.get(i);y[i]=o.y;columns[0][i]=1;columns[1][i]=o.genotype[k];
                for(int j=0;j<o.covariates.length;j++)columns[j+2][i]=o.covariates[j];
            }
            // R lm keeps the first independent columns in formula order. Drop aliases before
            // invoking the shared OLS backend; genotype takes precedence over later covariates.
            List<Integer> keep=independent(columns);
            for(int j=2;j<columns.length;j++)if(!keep.contains(j))dropped.add(covariates.get(j-2));
            df=n-keep.size();
            if(!keep.contains(1))status="GENOTYPE_ALIASED";
            else if(df<=0)status="NO_RESIDUAL_DF";
            else {
                double[][] x=new double[n][keep.size()];
                for(int j=0;j<keep.size();j++)for(int i=0;i<n;i++)x[i][j]=columns[keep.get(j)][i];
                var fit=Ols.fit(y,x,OlsOptions.defaults(),BackendPolicy.CPU);
                stats=new double[]{fit.coefficients()[1],fit.standardErrors()[1],fit.confidenceLower()[1],fit.confidenceUpper()[1],fit.pValues()[1]};
                status=Double.isFinite(stats[4])?"ESTIMATED":"UNDEFINED_TEST";
            }
        }
        row.add(df);for(double s:stats)row.add(txt(s));row.add(String.join(",",dropped));row.add(status);return row;
    }

    private static List<Integer> independent(double[][] columns){
        var keep=new ArrayList<Integer>();var basis=new ArrayList<double[]>();
        for(int j=0;j<columns.length;j++){
            double[] r=columns[j].clone();double scale=norm(r);
            if(scale==0)continue;
            // Reorthogonalize at the R lm.fit relative rank tolerance.
            for(int pass=0;pass<2;pass++)for(var q:basis){
                double d=0;for(int i=0;i<r.length;i++)d+=r[i]*q[i];
                for(int i=0;i<r.length;i++)r[i]-=d*q[i];
            }
            double residual=norm(r);
            if(residual<1e-7*scale || residual==0)continue;
            for(int i=0;i<r.length;i++)r[i]/=residual;
            keep.add(j);basis.add(r);
        }
        return keep;
    }
    private static double norm(double[] x){double s=0;for(double a:x)s=Math.hypot(s,a);return s;}

    private static void fisher(BufferedReader r,Path dir,Map<String,Object> manifest)throws IOException{
        var h=header(r);int[] cols=indices(h,COUNT);
        if(!Collections.disjoint(h,FISHER))throw new IOException("Fisher output columns already exist in input");
        var header=new ArrayList<>(h);header.addAll(FISHER);
        var options=new FumaFisherExact.Options(0,.95,FumaFisherExact.Limits.defaults());
        long n=0;
        try(var out=VariantScoreAnalysis.output(dir,"associations.tsv",header.toArray(String[]::new))){
            String line;
            while((line=r.readLine())!=null){
                n++;String[] v=line.split("\\t",-1);
                if(v.length!=h.size())throw new IOException("Invalid width at count row "+n);
                long[] a=new long[4];
                for(int i=0;i<4;i++){
                    try{a[i]=Long.parseLong(v[cols[i]]);}catch(NumberFormatException ex){throw new IOException("Expected integer "+COUNT.get(i)+" at count row "+n);}
                    if(a[i]<0)throw new IOException("Negative "+COUNT.get(i)+" at count row "+n);
                }
                var row=new ArrayList<Object>(Arrays.asList(v));
                if(Arrays.stream(a).allMatch(x->x==0)){
                    row.addAll(List.of("NA","NA","NA","NA","NA","NA","NA","NA","EMPTY_TABLE"));
                }else{
                    var result=FumaFisherExact.test(new FumaFisherExact.Counts(a[0],a[1],a[2],a[3]),options,()->{});
                    double sampleOdds=((double)a[0]*a[3])/((double)a[1]*a[2]);
                    double halfWidth=Arrays.stream(a).anyMatch(x->x==0)?Double.NaN:1.96*Math.sqrt(1.0/a[0]+1.0/a[1]+1.0/a[2]+1.0/a[3]);
                    boolean degenerate=result.supportStates()==1;
                    row.addAll(List.of(result.pValue(),result.logPValue(),txt(result.oddsRatio()),txt(result.lowerConfidence()),
                            txt(result.upperConfidence()),txt(sampleOdds),txt(sampleOdds*Math.exp(-halfWidth)),txt(sampleOdds*Math.exp(halfWidth)),degenerate?"DEGENERATE_MARGINS":"TESTED"));
                }
                out.printRecord(row.toArray());
            }
        }
        if(n==0)throw new IOException("Empty set of contingency tables");
        manifest.put("tables",n);manifest.put("pseudocount",0);manifest.put("confidence",.95);
        manifest.put("alternative","two-sided probability-ordering, fixed margins");
    }
}
