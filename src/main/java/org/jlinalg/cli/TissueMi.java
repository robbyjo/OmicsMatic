/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.distribution.NormalDistribution;
import org.apache.commons.math3.distribution.TDistribution;

final class TissueMi {
    private TissueMi() {}
    static final String HELP="""
        tissue mi-ttest --predicted TSV --fit INTERVAL_OUTPUT --conditions TSV --out NEW
          Conditions have cell_id,condition columns. Optional --group1 NAME --group2 NAME; default
          tests each group against the remainder. --n-imputations 100 --symmetric false --seed 0.
          Supply --rng-state FILE instead of a seed to replay the study's exact pre-imputation state.
        """;
    private static final class Buffer {
        double[] data=new double[16];int size;
        void add(double x){if(size==data.length)data=Arrays.copyOf(data,size*2);data[size++]=x;}
        double[] trimmed() {
            double[] original=Arrays.copyOf(data,size),sorted=original.clone();Arrays.sort(sorted);
            double cutoff=TissueTables.quantile(sorted,.8);
            return Arrays.stream(original).filter(x->x<cutoff).toArray();
        }
    }
    private record Raw(Buffer lower,Buffer upper) {
        Raw(){this(new Buffer(),new Buffer());}
        void add(double s,double e,boolean sym) {
            if (!Double.isFinite(s)) return;
            if (sym || e<=0) lower.add(s);
            if (!sym && e>=0) upper.add(s);
        }
        Pool trim(){return new Pool(lower.trimmed(),upper.trimmed());}
    }
    private record Pool(double[] lo,double[] hi) {
        boolean small(boolean sym){return lo.length<100 || !sym && hi.length<100;}
    }
    private static final class Positions {
        int[] indexes=new int[32];int count;
        void add(int i){if(count==indexes.length)indexes=Arrays.copyOf(indexes,count*2);indexes[count++]=i;}
    }
    private record Contrast(String first,String second,boolean[] a,boolean[] b,double[][] diff,double[][] variance) {}
    static void run(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        var p=TissueTables.read(SpageCli.input(o,"predicted",m));
        var cells=p.cells();var genes=p.genes();var geneIndex=TissueTables.index(genes);
        Path fit=Path.of(FollowupSupport.required(o,"fit"));
        Path scoresFile=fit.resolve("scores.tsv"),errorFile=fit.resolve("residuals.tsv"),groupFile=fit.resolve("groups.tsv"),scaleFile=fit.resolve("variability.tsv");
        for(Path file:List.of(scoresFile,errorFile,groupFile,scaleFile)) m.put(file.getFileName()+"_sha256",FollowupSupport.hash(file));
        var calib=SpageMatrix.header(scoresFile);
        for (String gene:calib) if (!geneIndex.containsKey(gene)) throw new IOException("Calibration gene absent from predictions: "+gene);
        double[][] score=TissueTables.align(scoresFile,cells,calib),error=TissueTables.align(errorFile,cells,calib);
        double[][] group=TissueTables.align(groupFile,cells,genes),spread=TissueTables.align(scaleFile,cells,genes);
        boolean sym=FollowupSupport.bool(o,"symmetric",false);
        int reps=FollowupSupport.integer(o,"n-imputations",100,2,Integer.MAX_VALUE);
        if (o.containsKey("seed") && o.containsKey("rng-state")) throw new IOException("Use one of --seed or --rng-state");
        var rng=o.containsKey("rng-state")?SpageRandomState.read(SpageCli.input(o,"rng-state",m)):new SpageRandomState(Long.parseLong(o.getOrDefault("seed","0")));
        var pos=new TreeMap<Double,Positions>();
        for (int i=0;i<cells.size();i++) for(int j=0;j<genes.size();j++) if(Double.isFinite(group[i][j]))
            pos.computeIfAbsent(group[i][j]==0?0.0:group[i][j],key->new Positions()).add(Math.addExact(Math.multiplyExact(i,genes.size()),j));
        int[] columns=calib.stream().mapToInt(geneIndex::get).toArray();
        var global=new Raw();var local=new HashMap<Double,Raw>();
        for(int i=0;i<cells.size();i++) for(int j=0;j<columns.length;j++) {
            double label=group[i][columns[j]],s=score[i][j],e=error[i][j];
            global.add(s,e,sym);
            if (Double.isFinite(label)) local.computeIfAbsent(label==0?0.0:label,key->new Raw()).add(s,e,sym);
        }
        var all=global.trim();var pools=new HashMap<Double,Pool>();int pooled=0;
        for(double label:pos.keySet()) {
            var raw=local.get(label);var pool=raw==null?all:raw.trim();
            if(raw==null || pool.small(sym)) {pool=all;pooled++;}
            if(pool.lo.length+(sym?0:pool.hi.length)==0) throw new IOException("No eligible scores remain after strict 80th-percentile trimming. Inspect calibration residuals before imputation");
            pools.put(label,pool);
        }
        String[] condition=conditions(SpageCli.input(o,"conditions",m),cells);
        var available=new TreeSet<>(List.of(condition));String second=o.get("group2");
        if (second!=null && !o.containsKey("group1")) throw new IOException("--group2 requires --group1");
        var first=o.containsKey("group1")?List.of(o.get("group1")):List.copyOf(available);
        List<Contrast> contrasts=new ArrayList<>();
        for (String a:first) {
            if (!available.contains(a) || second!=null && (!available.contains(second)||a.equals(second)))
                throw new IOException("Select two distinct observed condition groups");
            boolean[] inA=new boolean[cells.size()],inB=inA.clone();int na=0,nb=0;
            for(int i=0;i<cells.size();i++){
                inA[i]=condition[i].equals(a);inB[i]=second==null?!inA[i]:condition[i].equals(second);
                if(inA[i])na++;if(inB[i])nb++;
            }
            if(na==0||nb==0)throw new IOException("A selected condition has no cells");
            contrasts.add(new Contrast(a,second==null?"all":second,inA,inB,new double[reps][genes.size()],new double[reps][genes.size()]));
        }
        double[][] draw=Arrays.stream(p.values()).map(double[]::clone).toArray(double[][]::new);
        for (int rep=0;rep<reps;rep++) {
            for (var entry:pos.entrySet()) {
                var loc=entry.getValue();var pool=pools.get(entry.getKey());
                for (int u=0;u<loc.count;u++) {
                    int flat=loc.indexes[u],i=flat/genes.size(),j=flat%genes.size();
                    int choice=rng.below(pool.lo.length+(sym?0:pool.hi.length));
                    double perturb=choice<pool.lo.length?(sym?1:-1)*pool.lo[choice]:pool.hi[choice-pool.lo.length];
                    draw[i][j]=sym?perturb:p.values()[i][j]+perturb*spread[i][j];
                }
                if(sym) for(int u=0;u<loc.count;u++) {
                    int flat=loc.indexes[u],i=flat/genes.size(),j=flat%genes.size();
                    draw[i][j]=p.values()[i][j]+(rng.below(2)==0?-1:1)*draw[i][j]*spread[i][j];
                }
            }
            for (var contrast:contrasts) statistics(draw,contrast,rep);
        }
        int undefined=0;
        try(var out=VariantScoreAnalysis.output(dir,"mi.tsv","gene","group1","group2","tstat","pvalue","varw","varb","poolmean","df")) {
            for(var contrast:contrasts) for(int j=0;j<genes.size();j++) {
                double[] result=pool(contrast.diff,contrast.variance,j);
                if(!Double.isFinite(result[1])) undefined++;
                out.printRecord(genes.get(j),contrast.first,contrast.second,TissueTables.value(result[0]),TissueTables.value(result[1]),
                        TissueTables.value(result[2]),TissueTables.value(result[3]),TissueTables.value(result[4]),TissueTables.value(result[5]));
            }
        }
        if (pooled>0) warnings.add(pooled+" groups used pooled scores after two-tail trimming. Inspect calibration strata and sizes.");
        if (undefined>0) warnings.add(undefined+" multiple-imputation tests have undefined p-values. Inspect sample sizes, missing values and zero variance.");
        m.put("imputations",reps);m.put("symmetric",sym);m.put("trim_quantile_exclusive",.8);
    }

    private static String[] conditions(Path file,List<String> cells) throws IOException {
        var labels=new HashMap<String,String>();
        try(var tab=new NumbatTable(file,"cell_id","condition")) {
            for(var row=tab.next();row!=null;row=tab.next()) {
                String name=row.get("condition"),id=row.get("cell_id");
                if(name.isBlank() || labels.put(id,name)!=null)throw new IOException("Blank condition or duplicate cell in conditions");
            }
        }
        if(labels.size()!=cells.size() || !labels.keySet().containsAll(cells))throw new IOException("Condition and prediction cell identities differ");
        return cells.stream().map(labels::get).toArray(String[]::new);
    }

    private static void statistics(double[][] draw,Contrast c,int rep) {
        for(int j=0;j<draw[0].length;j++) {
            int n1=0,n2=0;double m1=0,m2=0,s1=0,s2=0;
            for(int i=0;i<draw.length;i++) {
                double x=draw[i][j];if(Double.isNaN(x))continue;
                if(c.a[i]){m1+=x;n1++;}else if(c.b[i]){m2+=x;n2++;}
            }
            m1/=n1;m2/=n2;
            for(int i=0;i<draw.length;i++) {
                double x=draw[i][j];if(Double.isNaN(x))continue;
                if(c.a[i])s1+=(x-m1)*(x-m1);else if(c.b[i])s2+=(x-m2)*(x-m2);
            }
            c.diff[rep][j]=m1-m2;
            // Source uses np.nanvar(ddof=0) inside the equal-variance standard error.
            c.variance[rep][j]=(1.0/n1+1.0/n2)*((n1-1)*s1/n1+(n2-1)*s2/n2)/(n1+n2-2);
        }
    }

    static double[] pool(double[][] differences,double[][] variances,int j) {
        int n=differences.length;
        double avg=0,w=0,b=0;
        for(int i=0;i<n;i++){avg+=differences[i][j];w+=variances[i][j];}
        avg/=n;w/=n;
        for(double[] d:differences)b+=(d[j]-avg)*(d[j]-avg);
        b/=n-1;
        double t=avg/Math.sqrt(w+(1+1.0/n)*b);
        double df=(n-1)*Math.pow(1+n*w/((n+1.0)*b),2);
        double p=Double.NaN;
        if(!Double.isNaN(t) && df>0) {
            double cdf=Double.isInfinite(df)?new NormalDistribution().cumulativeProbability(Math.abs(t)):
                    new TDistribution(df).cumulativeProbability(Math.abs(t));
            p=2*(1-cdf);
        }
        return new double[]{t,p,w,b,avg,df};
    }
}
