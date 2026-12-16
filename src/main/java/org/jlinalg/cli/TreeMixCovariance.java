/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;

/** Observed biallelic covariance and block error under TreeMix 1.13. */
final class TreeMixCovariance {
    private TreeMixCovariance() {}
    static final String HELP = """
            treemix covariance --counts FILE[.gz] --out NEW [--block-size K] [--sample-correction true|false]
                [--scale true|false] [--model-cov FILE[.gz]]
            Supply a population header and one SNP per row in genomic order, with first,second allele counts.
            Defaults are K=1, sampling correction enabled and raw frequencies centered across populations.
            Writes covariance.tsv, covariance-se.tsv, populations.tsv and optional residuals.tsv.
            See docs/literature/treemix/NATIVE.md for missing calls, incomplete blocks and stock precision.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length<2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return 0;
        }
        try {
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("counts","block-size","sample-correction","scale","model-cov","out"));
            return VariantScoreAnalysis.execute("TreeMix","covariance",opt,out,err,
                    (work,manifest,warnings)->calculate(opt,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See treemix covariance --help."); return 2;
        }
    }
    private static final class Population {
        long observed;
        double individuals, heterozygosity;
        double meanN() { return individuals/observed; }
        double meanH() { return heterozygosity/observed; }
        double trim() { return meanH()/(4*meanN()); }
        void add(int a,int b) {
            int total=a+b;
            if (total==0) return;
            observed++;
            individuals+=total/2d;
            double f=(double)a/total;
            heterozygosity+=total==1 ? 2*f*(1-f) : 2*f*((double)b/(total-1));
        }
    }
    private static final class CountReader implements Closeable {
        private final BufferedReader in;
        final List<String> names;
        final int[] a,b;
        long sites;
        CountReader(Path path) throws IOException {
            in=FollowupSupport.textReader(path);
            try {
                String line=in.readLine();
                if (line==null || line.isBlank()) throw new IOException("Missing population header");
                names=List.of(line.strip().split("\\s+"));
                if (names.size()<2 || new HashSet<>(names).size()!=names.size())
                    throw new IOException("Supply at least two distinct population names");
                a=new int[names.size()]; b=new int[a.length];
            } catch (IOException | RuntimeException ex) { in.close(); throw ex; }
        }
        boolean next() throws IOException {
            String line=in.readLine();
            if (line==null) return false;
            sites++;
            String[] cells=line.strip().split("\\s+");
            if (cells.length!=a.length) throw new IOException("Wrong population count at SNP "+sites);
            for (int j=0;j<cells.length;j++) {
                String cell=cells[j];
                int comma=cell.indexOf(',');
                try {
                    if (comma<1) throw new NumberFormatException();
                    a[j]=Integer.parseInt(cell,0,comma,10);
                    b[j]=Integer.parseInt(cell,comma+1,cell.length(),10);
                    if (a[j]<0 || b[j]<0 || (long)a[j]+b[j]>Integer.MAX_VALUE) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw new IOException("Invalid biallelic counts at SNP "+sites+", population "+names.get(j),ex);
                }
            }
            return true;
        }
        @Override public void close() throws IOException { in.close(); }
    }
    record CountSummary(List<String> populations,long sites) {}
    static CountSummary validateCounts(Path counts) throws IOException {
        try (var in=new CountReader(counts)) {
            while (in.next()) { /* Check all count cells. */ }
            if(in.sites==0) throw new IOException("No SNP rows");
            return new CountSummary(in.names,in.sites);
        }
    }

    private static List<Integer> outputOrder(List<String> names) {
        List<Integer> index=new ArrayList<>();
        for(int i=0;i<names.size();i++) index.add(i);
        index.sort((a,b)->Arrays.compareUnsigned(names.get(a).getBytes(StandardCharsets.UTF_8),
                names.get(b).getBytes(StandardCharsets.UTF_8)));
        return index;
    }
    private static final class Blocks {
        final int n,k;
        final double[] trim, frequency;
        final double trimSum;
        final double[][] sum,means,deviations,block;
        long complete,missingSites,fixedFirst,used;
        Blocks(int k,double[] trim,double trimSum) {
            this.k=k; this.trim=trim; this.trimSum=trimSum;
            n=trim.length; frequency=new double[n];
            sum=new double[n][n]; means=new double[n][n]; deviations=new double[n][n]; block=new double[n][n];
        }
        void add(CountReader in,boolean scale) {
            double mean=0;
            for (int j=0;j<n;j++) {
                frequency[j]=(double)in.a[j]/(in.a[j]+in.b[j]);
                mean+=frequency[j];
            }
            mean/=n;
            if (Double.isNaN(mean)) {
                missingSites++;
            } else if (scale && mean==1) {
                // 1.13 guards a zero mean. For mean one, 0/0 products are skipped.
                fixedFirst++;
            } else {
                double denominator=scale ? Math.sqrt(mean*(1-mean)) : 1;
                for (int j=0;j<n;j++)
                    frequency[j]=scale && mean<1e-8 ? 0 : (frequency[j]-mean)/denominator;
                for (int i=0;i<n;i++) for (int j=i;j<n;j++) block[i][j]+=frequency[i]*frequency[j];
            }
            used++;
            if (used%k==0) finishBlock();
        }
        private void finishBlock() {
            complete++;
            for (int i=0;i<n;i++) for (int j=i;j<n;j++) {
                double cov=block[i][j]/k+trim[i]/n+trim[j]/n-trimSum/((double)n*n);
                if (i==j) cov-=trim[i];
                block[i][j]=0;
                // Stock skips NaN block values while retaining the block denominator.
                if (Double.isNaN(cov)) continue;
                sum[i][j]+=cov;
                double delta=cov-means[i][j];
                means[i][j]+=delta/complete;
                deviations[i][j]+=delta*(cov-means[i][j]);
            }
        }
        double value(int a,int b,boolean se) {
            int i=Math.min(a,b),j=Math.max(a,b);
            if (!se) return sum[i][j]/complete;
            return Math.sqrt(deviations[i][j])/Math.sqrt((double)(complete-1)*complete);
        }
    }
    private static void calculate(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path counts=Path.of(FollowupSupport.required(opt,"counts"));
        int k=FollowupSupport.integer(opt,"block-size",1,1,Integer.MAX_VALUE);
        boolean correction=FollowupSupport.bool(opt,"sample-correction",true);
        boolean scale=FollowupSupport.bool(opt,"scale",false);
        Population[] pop;
        List<String> names;
        long sites;
        try (var in=new CountReader(counts)) {
            names=in.names;
            pop=new Population[names.size()];
            Arrays.setAll(pop,x->new Population());
            while (in.next()) for (int j=0;j<pop.length;j++) pop[j].add(in.a[j],in.b[j]);
            sites=in.sites;
        }
        long usable=sites-sites%k;
        if (usable==0) throw new IOException("No complete block of "+k+" SNPs in "+sites+" rows");
        List<Integer> order=outputOrder(names);
        double[] trim=new double[pop.length];
        double trimSum=0;
        try (var out=VariantScoreAnalysis.output(work,"populations.tsv","population","observed_sites","missing_sites",
                "mean_diploid_individuals","mean_unbiased_heterozygosity","sampling_bias","applied_sampling_bias")) {
            for (int i : order) {
                double raw=pop[i].trim();
                trim[i]=correction ? raw : 0;
                trimSum+=trim[i];
                out.printRecord(names.get(i),pop[i].observed,sites-pop[i].observed,pop[i].meanN(),pop[i].meanH(),raw,trim[i]);
            }
        }
        Blocks blocks=new Blocks(k,trim,trimSum);
        try (var in=new CountReader(counts)) {
            if (!names.equals(in.names)) throw new IOException("Count header changed between passes");
            while (in.next()) if (in.sites<=usable) blocks.add(in,scale);
            if (in.sites!=sites) throw new IOException("Number of SNPs changed between passes");
        }
        String[] header=new String[order.size()+1];
        header[0]="population";
        for (int j=0;j<order.size();j++) header[j+1]=names.get(order.get(j));
        report(work,"covariance.tsv",header,order,(i,j)->blocks.value(i,j,false));
        report(work,"covariance-se.tsv",header,order,(i,j)->blocks.value(i,j,true));
        if (opt.containsKey("model-cov")) {
            double[][] model=model(Path.of(opt.get("model-cov")),names);
            report(work,"residuals.tsv",header,order,(i,j)->printed(blocks.value(i,j,false))-model[i][j]);
            manifest.put("residual_definition","six-significant-digit observed covariance minus supplied model covariance");
        }
        if (sites>usable) warnings.add((sites-usable)+" trailing sites were omitted from block covariance; their observed counts still contribute to the sampling correction.");
        if (blocks.missingSites>0) warnings.add(blocks.missingSites+" sites in complete blocks had at least one population with 0,0. Centering gives undefined frequencies for every population; each block keeps denominator "+k+".");
        if (blocks.fixedFirst>0) warnings.add(blocks.fixedFirst+" all-first-allele sites yielded undefined standardized frequencies; the block divisor is unchanged.");
        if (blocks.complete==1) warnings.add("One complete block gives undefined standard errors (NaN). Use additional contiguous blocks to estimate uncertainty.");
        if (Double.isNaN(trimSum)) warnings.add("At least one population has no observed alleles at any site. Corrected block covariances are undefined; TreeMix 1.13 skips them and reports zero covariance. Inspect populations.tsv before interpreting this matrix.");
        manifest.put("source_version","TreeMix 1.13"); manifest.put("raw_sites",sites);
        manifest.put("populations",names.size()); manifest.put("block_size",k); manifest.put("complete_blocks",blocks.complete);
        manifest.put("sites_in_complete_blocks",usable); manifest.put("tail_sites",sites-usable);
        manifest.put("complete_block_sites_with_missing_populations",blocks.missingSites);
        manifest.put("sample_correction",correction); manifest.put("standardize",scale);
    }
    private static double printed(double x) {
        return Double.isFinite(x) ? new BigDecimal(x).round(new MathContext(6,RoundingMode.HALF_EVEN)).doubleValue() : x;
    }
    private interface Cell { double value(int row,int col); }
    private static void report(Path dir,String name,String[] header,List<Integer> order,Cell cell) throws IOException {
        try (var out=VariantScoreAnalysis.output(dir,name,header)) {
            for (int i=0;i<order.size();i++) {
                var row=new Object[header.length]; row[0]=header[i+1];
                for (int j=0;j<order.size();j++) row[j+1]=cell.value(order.get(i),order.get(j));
                out.printRecord(row);
            }
        }
    }
    private static double[][] model(Path file,List<String> names) throws IOException {
        try (var in=FollowupSupport.textReader(file)) {
            String line=in.readLine();
            if (line==null) throw new IOException("Empty model covariance file");
            var cols=new ArrayList<>(List.of(line.strip().split("\\s+")));
            int n=names.size();
            if (cols.size()==n+1 && cols.get(0).equals("population")) cols.remove(0);
            if (cols.size()!=n || !new HashSet<>(cols).equals(new HashSet<>(names)))
                throw new IOException("Model covariance column IDs do not match count populations");
            Map<String,Integer> index=new HashMap<>();
            for (int i=0;i<n;i++) index.put(names.get(i),i);
            double[][] result=new double[n][n];
            Set<String> seen=new HashSet<>();
            while ((line=in.readLine())!=null) {
                String[] fields=line.strip().split("\\s+");
                if (fields.length!=n+1 || !index.containsKey(fields[0]) || !seen.add(fields[0]))
                    throw new IOException("Invalid or duplicate model covariance row: "+line);
                for (int j=0;j<n;j++) {
                    double value;
                    try { value=Double.parseDouble(fields[j+1]); }
                    catch (NumberFormatException ex) { throw new IOException("Invalid model covariance in row "+fields[0],ex); }
                    if (!Double.isFinite(value)) throw new IOException("Nonfinite model covariance in row "+fields[0]);
                    result[index.get(fields[0])][index.get(cols.get(j))]=value;
                }
            }
            if (seen.size()!=n) throw new IOException("Incomplete model covariance row IDs");
            for (int i=0;i<n;i++) for (int j=0;j<i;j++)
                if (result[i][j]!=result[j][i]) throw new IOException("Asymmetric model covariance for "+names.get(i)+" and "+names.get(j));
            return result;
        }
    }
}
