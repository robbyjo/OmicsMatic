/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class PescaNative {
    private PescaNative(){}
    record Marker(String id,long bp,String ref,String alt,double z) {}
    static final String OP="posterior-exact";
    private static final String[] P={"p00","p01","p10","p11"}, F={"f00","f01","f10","f11"};
    private static final Set<String> OPTIONS=Set.of("zscore1","zscore2","ld1","ld2","sigmasq1","sigmasq2","totnsnp","out",
            "p00","p01","p10","p11","f00","f01","f10","f11");
    static int run(String[] args,PrintStream out,PrintStream err){
        if(args.length<=1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")){
            out.println("pesca posterior-exact --zscore1 Z1 --zscore2 Z2 --ld1 R1 --ld2 R2 --sigmasq1 NH2_1 --sigmasq2 NH2_2 --totnsnp M --out NEW");
            out.println("Enumerate all PESCA states for one full-rank 1–10 SNP locus. Supply four --p00/--p01/--p10/--p11 probabilities or four --f00/--f01/--f10/--f11 natural parameters. See NATIVE.md.");
            return 0;
        }
        try{
            if(!args[0].equals(OP))throw new IOException("Unknown native PESCA operation "+args[0]);
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("PESCA",OP,options,out,err,(d,m,w)->calculate(options,d,m,w));
        }catch(Exception e){err.println("FAIL2. "+e.getMessage()+". See pesca posterior-exact --help.");return 2;}
    }
    static double number(String s,String name)throws IOException{
        try{double x=Double.parseDouble(s);if(Double.isFinite(x))return x;}catch(RuntimeException ignored){}
        throw new IOException("Provide a finite number for "+name);
    }
    private static Path file(Map<String,String> opts,String key)throws IOException{
        Path p=Path.of(FollowupSupport.required(opts,key));
        if(!Files.isRegularFile(p))throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+p);
        return p;
    }
    static double[] priors(Map<String,String> opts,List<String> warnings)throws IOException{
        long np=Arrays.stream(P).filter(opts::containsKey).count(),nf=Arrays.stream(F).filter(opts::containsKey).count();
        if(np+nf==0){
            warnings.add("Using the version0.3-beta multinomial defaults (.99, .001, .001, .008). Supply fitted or explicitly chosen priors for the trait and populations.");
            return new double[]{Math.log(.99),Math.log(.001),Math.log(.001),Math.log(.008)};
        }
        if(np==4 && nf==0){
            double[] log=new double[4];double sum=0;
            for(int i=0;i<4;i++){double x=number(opts.get(P[i]),P[i]);if(!(x>0 && x<1))throw new IOException("Each class probability must be strictly between zero and one");sum+=x;log[i]=Math.log(x);}
            if(Math.abs(sum-1)>1e-6)throw new IOException("The four PESCA class probabilities must sum to one");
            for(int i=0;i<4;i++)log[i]-=Math.log(sum);
            return log;
        }
        if(nf==4 && np==0){
            number(opts.get("f00"),"f00"); // This common additive term cancels in normalization.
            double one=number(opts.get("f01"),"f01"),two=number(opts.get("f10"),"f10"),shared=number(opts.get("f11"),"f11");
            double[] x={0,one,two,one+two+shared};
            double peak=Arrays.stream(x).max().orElseThrow(),total=0;
            if(!Double.isFinite(peak))throw new IOException("Nonfinite prior log odds");
            for(double v:x)total+=Math.exp(v-peak);
            for(int i=0;i<4;i++){x[i]=(x[i]-peak)-Math.log(total);if(!Double.isFinite(x[i]))throw new IOException("Prior odds exceed double precision");}
            return x;
        }
        throw new IOException("Provide all four multinomial probabilities or all four multivariate Bernoulli parameters");
    }
    private static List<Marker> markers(Path path)throws IOException{
        var list=new ArrayList<Marker>();var ids=new HashSet<String>();
        try(var r=FollowupSupport.textReader(path)){
            String head=r.readLine();
            if(head==null)throw new IOException("Empty Z-score file "+path);
            String[] h=head.trim().split("\\s+");
            if(h.length<5 || !h[0].equals("SNP") || !h[1].equals("BP") || !(h[2].equals("A0")||h[2].equals("A2")) ||
                    !h[3].equals("A1") || !h[4].equals("Z"))throw new IOException("Expected SNP BP A2 (or A0) A1 Z as the first five columns in "+path);
            for(String line;(line=r.readLine())!=null;){
                if(line.isBlank())continue;
                String[] f=line.trim().split("\\s+");
                if(f.length!=h.length || !ids.add(f[0]) || f[0].equals(".") || f[0].equals("NA"))
                    throw new IOException("Duplicate/missing SNP ID or inconsistent columns in "+path);
                long bp=Long.parseLong(f[1]);
                if(bp<1 || !base(f[2]) || !base(f[3]) || f[2].equals(f[3]))throw new IOException("Require positive BP and two distinct nucleotide alleles for "+f[0]);
                list.add(new Marker(f[0],bp,f[2],f[3],number(f[4],f[0]+" Z")));
                if(list.size()>PescaModel.MAX_MARKERS)throw new IOException("Exact enumeration supports at most 10 markers (4^m states). Use the original sampler for the entire larger locus");
            }
        }
        if(list.isEmpty())throw new IOException("No markers in "+path);
        return list;
    }
    private static boolean base(String s){return s.length()==1 && "ACGT".indexOf(s.charAt(0))>=0;}
    private static double[][] ld(Path path,int n)throws IOException{
        var matrix=new double[n][n];int i=0;
        try(var r=FollowupSupport.textReader(path)){
            for(String line;(line=r.readLine())!=null;){
                if(line.isBlank())continue;
                String[] fields=line.trim().split("\\s+");
                if(i>=n || fields.length!=n)throw new IOException("Expected "+n+" by "+n+" dense signed LD in "+path);
                for(int j=0;j<n;j++)matrix[i][j]=number(fields[j],"LD");
                i++;
            }
        }
        if(i!=n)throw new IOException("Incomplete "+n+" by "+n+" LD matrix in "+path);
        return matrix;
    }
    private static void calculate(Map<String,String> opts,Path dest,Map<String,Object> manifest,List<String> warnings)throws IOException{
        Map<String,Path> paths=new LinkedHashMap<>();
        Map<String,String> hashes=new LinkedHashMap<>();
        for(String key:List.of("zscore1","zscore2","ld1","ld2")){
            Path p=file(opts,key);paths.put(key,p);hashes.put(key,FollowupSupport.hash(p));
        }
        manifest.put("locus_input_sha256",hashes);
        var one=markers(paths.get("zscore1"));var two=markers(paths.get("zscore2"));int n=one.size();
        if(two.size()!=n)throw new IOException("Both populations must have the same SNP sequence");
        for(int i=0;i<n;i++){
            Marker x=one.get(i),y=two.get(i);
            if(!x.id.equals(y.id) || x.bp!=y.bp || !Set.of(x.ref,x.alt).equals(Set.of(y.ref,y.alt)))
                throw new IOException("Mismatched SNP order, coordinate or alleles at row "+(i+1)+"; align Z scores and signed LD separately in each population");
        }
        long total=Long.parseLong(FollowupSupport.required(opts,"totnsnp"));
        if(total<n)throw new IOException("Total reference SNP count must be at least the locus size");
        double[] log=priors(opts,warnings);double[][] bf=new double[2][];double[] var=new double[2],eigen=new double[2];
        for(int k=0;k<2;k++){
            String key="sigmasq"+(k+1);
            double x=number(FollowupSupport.required(opts,key),key);
            if(x<0)throw new IOException(key+" must be nonnegative (sample size times SNP heritability)");
            var[k]=x*((double)n/total);
            var mat=ld(paths.get("ld"+(k+1)),n);
            eigen[k]=PescaModel.validateLd(mat,"population "+(k+1));
            double[] z=(k==0?one:two).stream().mapToDouble(Marker::z).toArray();
            bf[k]=PescaModel.logBayes(z,mat,var[k]);
        }
        var fit=PescaModel.enumerate(bf[0],bf[1],log,n);
        try(var t=VariantScoreAnalysis.output(dest,"posterior.tsv","SNP","BP","A0_GWAS1","A1_GWAS1","Z_GWAS1","A0_GWAS2","A1_GWAS2","Z_GWAS2","P_GWAS1_ONLY","P_GWAS2_ONLY","P_BOTH","P_NULL")){
            for(int i=0;i<n;i++){var a=one.get(i);var b=two.get(i);var p=fit.probabilities()[i];
                t.printRecord(a.id,a.bp,a.ref,a.alt,a.z,b.ref,b.alt,b.z,p[1],p[2],p[3],p[0]);}
        }
        try(var t=VariantScoreAnalysis.output(dest,"model.tsv","parameter","value")){
            t.printRecord("locus_snps",n);t.printRecord("total_snps",total);t.printRecord("configurations",fit.configurations());
            t.printRecord("log_marginal_bayes_factor",fit.logEvidence());
            for(int i=0;i<4;i++)t.printRecord(P[i],Math.exp(log[i]));
            for(int k=0;k<2;k++){t.printRecord("regional_variance"+(k+1),var[k]);t.printRecord("minimum_ld_eigenvalue"+(k+1),eigen[k]);}
        }
        manifest.put("enumerated_configurations",fit.configurations());
    }
}
