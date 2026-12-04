/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.math3.linear.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.PrsCsxInputs.check;

/** Standardize ancestry scores using a declared reference and apply fitted or supplied linear weights. */
final class PrsCsxCombine {
    private record Table(List<String> columns, List<String> samples, double[][] scores,double[] phenotype) {}
    private record Model(String id,List<Integer> columns,double intercept,double[] slopes,double r2) {}
    private PrsCsxCombine() {}

    static int run(String[] args,PrintStream out,PrintStream err)throws Exception {
        var options=options(args,Set.of("train","apply","scale-from","coefficients","out"));
        check(options.containsKey("train")!=options.containsKey("coefficients"),"Choose either --train or --coefficients");
        transaction(options,"prscsx-combine",(dir,manifest)->{
            Map<String,String> inputHashes=new LinkedHashMap<>();
            for(String key:List.of("scale-from","apply",options.containsKey("train")?"train":"coefficients")) {
                Path path=Path.of(required(options,key));inputHashes.put(key,hash(path));
            }
            Table scale=read(Path.of(options.get("scale-from")),false);
            Table target=read(Path.of(options.get("apply")),false);
            check(scale.columns.equals(target.columns),"Scaling and application columns differ");
            int k=scale.columns.size();
            double[] mean=new double[k],sd=new double[k];
            for(int i=0;i<scale.scores.length;i++)for(int j=0;j<k;j++) {
                double delta=scale.scores[i][j]-mean[j];mean[j]+=delta/(i+1);sd[j]+=delta*(scale.scores[i][j]-mean[j]);
            }
            check(scale.scores.length>=2,"Scaling requires at least two samples");
            StringBuilder scaling=new StringBuilder("column\tmean\tsd\n");
            for(int j=0;j<k;j++) {
                sd[j]=Math.sqrt(sd[j]/(scale.scores.length-1));
                check(Double.isFinite(sd[j])&&sd[j]>0,"Constant or nonfinite reference SD for "+scale.columns.get(j));
                scaling.append(scale.columns.get(j)).append('\t').append(mean[j]).append('\t').append(sd[j]).append('\n');
            }
            Files.writeString(dir.resolve("scaling.tsv"),scaling);
            normalize(target,mean,sd);
            Model selected;
            StringBuilder fits=new StringBuilder("model\ttrain_r2\tintercept\n");
            if(options.containsKey("train")) {
                Table train=read(Path.of(options.get("train")),true);
                check(train.columns.equals(target.columns),"Training score columns differ");
                check(Collections.disjoint(new HashSet<>(train.samples),target.samples),"Training and validation sample identifiers overlap");
                normalize(train,mean,sd);
                Map<String,List<Integer>> groups=new LinkedHashMap<>();
                for(int i=0;i<k;i++)groups.computeIfAbsent(scale.columns.get(i).split("/",-1)[0],unused->new ArrayList<>()).add(i);
                Set<String> expected=null; selected=null;
                for(var e:groups.entrySet()) {
                    Set<String> pops=new HashSet<>();
                    for(int i:e.getValue())pops.add(scale.columns.get(i).split("/",-1)[1]);
                    if(expected==null)expected=pops;
                    check(pops.equals(expected)&&pops.size()>=2,"Every candidate must contain the same ancestry scores");
                    Model fit=fit(e.getKey(),e.getValue(),train);
                    fits.append(fit.id).append('\t').append(fit.r2).append('\t').append(fit.intercept).append('\n');
                    if(selected==null || fit.r2>selected.r2) selected=fit;
                }
            } else {
                selected=supplied(Path.of(options.get("coefficients")),scale.columns);
                fits.append("supplied\tNA\t0\n");
            }
            check(selected!=null,"No score model");
            Files.writeString(dir.resolve("models.tsv"),fits);
            try(var writer=Files.newBufferedWriter(dir.resolve("coefficients.tsv"))) {
                row(writer,new String[]{"column","coefficient"});
                for(int j=0;j<selected.columns.size();j++)row(writer,new String[]{scale.columns.get(selected.columns.get(j)),Double.toString(selected.slopes[j])});
            }
            try(var writer=Files.newBufferedWriter(dir.resolve("scores.tsv"))) {
                row(writer,new String[]{"sample","weighted_score","score_plus_intercept"});
                for(int i=0;i<target.samples.size();i++) {
                    double s=0;
                    for(int j=0;j<selected.columns.size();j++)s+=selected.slopes[j]*target.scores[i][selected.columns.get(j)];
                    check(Double.isFinite(s)&&Double.isFinite(s+selected.intercept),"Nonfinite combined score");
                    row(writer,new String[]{target.samples.get(i),Double.toString(s),Double.toString(s+selected.intercept)});
                }
            }
            for(var entry:inputHashes.entrySet())check(hash(Path.of(options.get(entry.getKey()))).equals(entry.getValue()),"Score table changed while computing: "+entry.getKey());
            manifest.put("input_sha256",inputHashes);manifest.put("selected_model",selected.id);
            manifest.put("scaling_samples",scale.samples.size());manifest.put("scored_samples",target.samples.size());
            manifest.put("results_admitted",true);
        });
        out.println("Completed PRS-CSx score combination: "+options.get("out"));return 0;
    }

    private static Table read(Path path,boolean phenotype)throws IOException {
        try(var in=Files.newBufferedReader(path)) {
            String[] h=Objects.toString(in.readLine(),"").split("\t",-1);
            int offset=phenotype?2:1;
            check(h.length>offset && h[0].equals("sample") && (!phenotype||h[1].equals("phenotype")),"Incorrect score table header in "+path);
            List<String> columns=List.of(Arrays.copyOfRange(h,offset,h.length));
            check(new HashSet<>(columns).size()==columns.size(),"Repeated model/ancestry columns");
            for(String label:columns)check(label.matches("[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+"),"Expected model/ancestry column: "+label);
            List<String> ids=new ArrayList<>();Set<String> seen=new HashSet<>();
            List<double[]> scores=new ArrayList<>();List<Double> outcomes=new ArrayList<>();
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);check(f.length==h.length&&!f[0].isBlank()&&seen.add(f[0]),"Missing, duplicated or malformed sample row in "+path);
                ids.add(f[0]);if(phenotype)outcomes.add(finite(f[1]));
                double[] x=new double[columns.size()];for(int i=0;i<x.length;i++)x[i]=finite(f[i+offset]);scores.add(x);
            }
            check(!ids.isEmpty(),"Empty score table "+path);
            return new Table(columns,ids,scores.toArray(double[][]::new),outcomes.stream().mapToDouble(Double::doubleValue).toArray());
        }
    }

    private static double finite(String value)throws IOException {
        double x=Double.parseDouble(value);check(Double.isFinite(x),"Missing or nonfinite score, phenotype or coefficient");return x;
    }
    private static void normalize(Table t,double[] mean,double[] sd)throws IOException {
        for(double[] r:t.scores)for(int j=0;j<r.length;j++){
            r[j]=(r[j]-mean[j])/sd[j];check(Double.isFinite(r[j]),"Nonfinite standardized score");
        }
    }

    private static Model fit(String name,List<Integer> indices,Table train)throws IOException {
        int n=train.samples.size(),p=indices.size()+1;
        check(n>p,"Too few training samples for "+name);
        double[][] x=new double[n][p];
        for(int i=0;i<n;i++) {
            x[i][0]=1;for(int j=1;j<p;j++)x[i][j]=train.scores[i][indices.get(j-1)];
        }
        var svd=new SingularValueDecomposition(new Array2DRowRealMatrix(x,false));
        check(svd.getRank()==p,"Rank-deficient training scores for "+name);
        double[] beta=svd.getSolver().solve(new ArrayRealVector(train.phenotype,false)).toArray();
        double average=Arrays.stream(train.phenotype).average().orElseThrow(),total=0,residual=0;
        for(int i=0;i<n;i++) {
            double pred=0;for(int j=0;j<p;j++)pred+=x[i][j]*beta[j];
            residual+=Math.pow(train.phenotype[i]-pred,2); total+=Math.pow(train.phenotype[i]-average,2);
        }
        double r2=1-residual/total;
        check(total>0&&Double.isFinite(r2),"Constant phenotype or nonfinite training R²");
        return new Model(name,indices,beta[0],Arrays.copyOfRange(beta,1,p),r2);
    }

    private static Model supplied(Path file,List<String> columns)throws IOException {
        Map<String,Double> weights=new LinkedHashMap<>();
        try(var in=Files.newBufferedReader(file)) {
            check("column\tcoefficient".equals(in.readLine()),"Expected column<TAB>coefficient");
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                check(f.length==2&&columns.contains(f[0])&&weights.putIfAbsent(f[0],finite(f[1]))==null,"Unknown or duplicate supplied score coefficient");
            }
        }
        check(!weights.isEmpty(),"Empty coefficient table");
        return new Model("supplied",weights.keySet().stream().map(columns::indexOf).toList(),0,
                weights.values().stream().mapToDouble(Double::doubleValue).toArray(),Double.NaN);
    }
}
