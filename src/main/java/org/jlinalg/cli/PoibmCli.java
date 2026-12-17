/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Full-overlap POIBM fit and application to human RNA count tables, as in R006. */
final class PoibmCli {
    private PoibmCli() {}

    private static final String HELP = """
            poibm adjust --counts COUNTS.tsv --batches SAMPLES.tsv [--filter r006|none] --out NEW
              Counts columns gene, protein_coding (1 or 0), then one raw count column per sample.
              Batches columns sample and batch (target for A, source for CD). Only source is adjusted.
              Default r006 filter requires >=10M counts, >=60% protein coding and gene mean CPM
              >=0.5 in either batch. Use none for previously filtered input. Full overlap only.
              SKIP3. Restore missing files. FAIL2. Check counts, batch labels and QC thresholds.
            """;

    private record Gene(String id, double[] values) {}
    private record Fit(double[] factors, double cost, int iterations) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("adjust")) throw new IllegalArgumentException("Choose adjust");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("counts","batches","filter","out"));
            return VariantScoreAnalysis.execute("poibm","adjust",opts,out,err,(dest,m,w) -> {
                String mode = opts.getOrDefault("filter","r006");
                if (!Set.of("r006","none").contains(mode)) throw new IOException("Use --filter r006 or none");
                boolean qc = mode.equals("r006");
                Pin counts = input(opts,"counts"), batches = input(opts,"batches");
                var labels = new HashMap<String,String>();
                try (var table=open(batches.path(),"sample","batch")) {
                    for (var row : table) {
                        String name = field(row,"sample"), label = field(row,"batch");
                        if (!Set.of("target","source").contains(label) || labels.put(name,label)!=null)
                            throw new IOException("Check batch labels and repeated sample "+name);
                    }
                }
                List<String> names;
                var genes = new ArrayList<Gene>();
                var seen = new HashSet<String>();
                final double[] total, coding;
                try (var table=open(counts.path(),"gene","protein_coding")) {
                    names = new ArrayList<>(table.getHeaderNames());
                    names.remove("gene");
                    names.remove("protein_coding");
                    if (!labels.keySet().equals(new HashSet<>(names)))
                        throw new IOException("Batch mapping must cover exactly the count samples");
                    total = new double[names.size()];
                    coding = new double[names.size()];
                    for (var row : table) {
                        String gene = field(row,"gene"), flag=field(row,"protein_coding");
                        if (!seen.add(gene) || !Set.of("0","1").contains(flag))
                            throw new IOException("Check duplicate gene or coding flag at row "+row.getRecordNumber());
                        double[] values = new double[names.size()];
                        for (int i=0; i<values.length; i++) {
                            double n = number(row.get(names.get(i)),names.get(i));
                            if (n<0 || n!=Math.rint(n) || n>Integer.MAX_VALUE)
                                throw new IOException("Require nonnegative integer counts at row "+row.getRecordNumber());
                            values[i]=n;
                            total[i]+=n;
                            if (flag.equals("1")) coding[i]+=n;
                        }
                        genes.add(new Gene(gene,values));
                    }
                }
                var x = new ArrayList<Integer>();
                var y = new ArrayList<Integer>();
                try (var table=output(dest,"samples.tsv","sample","batch","total","coding","status")) {
                    for (int i=0; i<names.size(); i++) {
                        String name = names.get(i), label=labels.get(name);
                        boolean keep = !qc || (total[i]>=10_000_000 && 5*coding[i]>=3*total[i]);
                        table.printRecord(name,label,total[i],coding[i],keep?"retained":"excluded");
                        if (keep) (label.equals("target")?x:y).add(i);
                    }
                }
                if (x.isEmpty() || y.isEmpty()) throw new IOException("Need both target and source samples after QC");
                var kept = new ArrayList<Gene>();
                try (var table=output(dest,"excluded.tsv","gene","reason")) {
                    for (Gene g : genes) {
                        if (!qc || meanCpm(g,total,x)>=0.5 || meanCpm(g,total,y)>=0.5) kept.add(g);
                        else table.printRecord(g.id,"low_mean_cpm");
                    }
                }
                if (kept.isEmpty()) throw new IOException("No genes after QC");
                Fit fit = fit(matrix(kept,x),matrix(kept,y));
                String[] header = new String[1+y.size()];
                header[0]="gene";
                for (int j=0; j<y.size(); j++) header[j+1]=names.get(y.get(j));
                int zero=0;
                try (var factors=output(dest,"factors.tsv","gene","coefficient");
                     var adjusted=output(dest,"adjusted.tsv",header);
                     var rounded=output(dest,"rounded.tsv",header)) {
                    for (int i=0; i<kept.size(); i++) {
                        Gene g = kept.get(i);
                        double coefficient = fit.factors[i];
                        if (coefficient==0) zero++;
                        factors.printRecord(g.id,coefficient);
                        Object[] row = new Object[header.length], integers = new Object[header.length];
                        row[0]=integers[0]=g.id;
                        for (int j=0; j<y.size(); j++) {
                            double value = g.values[y.get(j)]*coefficient;
                            if (!Double.isFinite(value) || value>=0x1p53)
                                throw new IOException("Invalid adjusted count for "+g.id);
                            row[j+1]=value;
                            integers[j+1]=(long)Math.rint(value);
                        }
                        adjusted.printRecord(row);
                        rounded.printRecord(integers);
                    }
                }
                if (zero>0) w.add("Zero factors for "+zero+" genes. Inspect target coverage and factors.tsv before downstream use.");
                if (names.size()>x.size()+y.size() || genes.size()>kept.size())
                    w.add("QC excluded "+(names.size()-x.size()-y.size())+" samples and "+(genes.size()-kept.size())+
                            " genes. Inspect samples.tsv and excluded.tsv before combining batches.");
                m.put("counts_sha256",counts.sha256());
                m.put("batches_sha256",batches.sha256());
                m.put("filter",mode);
                m.put("rho",1.0);
                m.put("max_iter",100);
                m.put("max_resets",20);
                m.put("effective_resets",1);
                m.put("target_samples",x.size());
                m.put("source_samples",y.size());
                m.put("retained_genes",kept.size());
                m.put("iterations",fit.iterations);
                m.put("nlogl",fit.cost);
                counts.check();
                batches.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See poibm --help.");
            return 2;
        }
    }

    private static double meanCpm(Gene gene, double[] total, List<Integer> indices) {
        double sum=0;
        for (int i : indices) sum+=gene.values[i]*1e6/total[i];
        return sum/indices.size();
    }

    private static double[][] matrix(List<Gene> genes, List<Integer> index) {
        double[][] data = new double[index.size()][genes.size()];
        for (int j=0; j<index.size(); j++)
            for (int i=0; i<genes.size(); i++) data[j][i]=genes.get(i).values[index.get(j)];
        return data;
    }

    private static double divide(double x, double y) { return x>0 ? x/y : 0; }
    private static double xlogy(double x, double y) { return x>0 ? x*Math.log(y) : 0; }
    private static double sum(double[] values) {
        double total=0;
        for (double v : values) total+=v;
        return total;
    }

    private static double offset(double[] counts) {
        return -Arrays.stream(counts).map(v -> xlogy(v,v)).sum();
    }

    // Sample-major matrices. Full overlap makes the initial selection deterministic.
    private static Fit fit(double[][] target, double[][] source) throws IOException {
        int nx=target.length, ny=source.length, m=target[0].length;
        double[][] weights=new double[ny][nx], latent=new double[ny][m];
        double[] c=new double[m], vx=new double[nx], vy=new double[ny];
        double[] totals=new double[nx], ox=new double[nx], oy=new double[ny];
        Arrays.fill(c,1);
        for (int k=0; k<nx; k++) {
            totals[k]=sum(target[k]);
            vx[k]=totals[k]/m;
            ox[k]=offset(target[k]);
            if (totals[k]==0) throw new IOException("Empty retained target library");
        }
        for (int j=0; j<ny; j++) {
            Arrays.fill(weights[j],1);
            vy[j]=sum(source[j])/m;
            oy[j]=offset(source[j]);
            if (vy[j]==0) throw new IOException("Empty retained source library");
        }
        double cost=Double.POSITIVE_INFINITY;
        int steps=0;
        double[] profileScale=new double[ny], rowMass=new double[nx], exposure=new double[ny];
        while (steps<100) {
            steps++;
            // Update latent profiles and source library sizes.
            for (int j=0; j<ny; j++) {
                double mass=sum(weights[j]), scale=0;
                double[] u=latent[j];
                Arrays.fill(u,0);
                for (int k=0; k<nx; k++) {
                    double weight=weights[j][k];
                    scale+=weight*vx[k];
                    if (weight!=0) for (int i=0; i<m; i++) u[i]+=weight*target[k][i];
                }
                double total=0;
                for (int i=0; i<m; i++) {
                    u[i]=divide(divide(u[i],mass)+source[j][i],divide(scale*c[i],mass)+vy[j]);
                    total+=c[i]*u[i];
                }
                profileScale[j]=total;
                vy[j]=divide(sum(source[j]),sum(u));
            }
            // Only target library sizes and feature factors use a weight floor.
            Arrays.fill(exposure,0);
            for (int k=0; k<nx; k++) {
                double mass=0, denominator=0;
                for (int j=0; j<ny; j++) {
                    double weight=Math.max(1e-10,weights[j][k]);
                    mass+=weight;
                    denominator+=weight*profileScale[j];
                }
                rowMass[k]=mass;
                vx[k]=divide(mass*totals[k],denominator);
                for (int j=0; j<ny; j++) exposure[j]+=Math.max(1e-10,weights[j][k])*vx[k];
            }
            Arrays.fill(c,0);
            for (int k=0; k<nx; k++)
                for (int i=0; i<m; i++) c[i]+=rowMass[k]*target[k][i];
            for (int i=0; i<m; i++) {
                double denominator=0;
                for (int j=0; j<ny; j++) denominator+=exposure[j]*latent[j][i];
                c[i]=divide(c[i],denominator);
            }
            // Pairwise profile likelihood at the updated factors.
            for (int j=0; j<ny; j++) {
                double sy=0;
                for (int i=0; i<m; i++) sy+=c[i]*source[j][i];
                for (int k=0; k<nx; k++) {
                    double score=0;
                    for (int i=0; i<m; i++) {
                        double a=target[k][i], b=source[j][i], sx=c[i]*totals[k];
                        double lambda=divide(a+b,sx+sy);
                        score+=xlogy(a,sx*lambda)+xlogy(b,sy*lambda);
                    }
                    weights[j][k]=score+ox[k]+oy[j];
                }
            }
            double previous=cost;
            cost=balance(weights);
            if (!Double.isFinite(cost)) throw new IOException("Non-finite POIBM fit. Check overlap and library coverage");
            if (!(previous>cost)) break;
        }
        double mean=sum(c)/m;
        if (!(mean>0) || !Double.isFinite(mean)) throw new IOException("No finite positive POIBM scale");
        for (int i=0; i<m; i++) c[i]/=mean;
        return new Fit(c,cost,steps);
    }

    private static double addLog(double a, double b) {
        return Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
    }

    private static double balance(double[][] w) {
        int ny=w.length, nx=w[0].length;
        double[] rows=new double[nx], cols=new double[ny];
        for (int pass=0; pass<10; pass++) {
            for (int k=0; k<nx; k++) {
                double sum=Double.NEGATIVE_INFINITY;
                for (int j=0; j<ny; j++) sum=addLog(sum,w[j][k]);
                double shift=Math.log(ny)-sum;
                rows[k]+=shift;
                for (int j=0; j<ny; j++) w[j][k]+=shift;
            }
            for (int j=0; j<ny; j++) {
                double sum=Double.NEGATIVE_INFINITY;
                for (double value : w[j]) sum=addLog(sum,value);
                double shift=Math.log(nx)-sum;
                cols[j]+=shift;
                for (int k=0; k<nx; k++) w[j][k]+=shift;
            }
        }
        double ll=0;
        for (int j=0; j<ny; j++) {
            for (int k=0; k<nx; k++) {
                double value=w[j][k];
                double p=Math.exp(value);
                if (p>0) ll+=p*(value-(rows[k]+cols[j]));
                w[j][k]=p;
            }
        }
        return -ll;
    }
}
