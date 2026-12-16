/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.*;

final class VerifyBamId2Likelihood {
    private VerifyBamId2Likelihood() {}
    record Locus(String chromosome,int position) {}
    record Bases(char reference,String bases,String qualities) {}
    record Marker(double[] contaminant,double[] intended,short[] observations) {}
    record Score(double nll,int underflow) {}
    record Data(List<Marker> markers,int panelRows,int covered,int offPanel,long retainedReads) {}

    static void evaluate(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        double[] intended=pcs(FollowupSupport.required(o,"intended-pcs"));
        double[] contaminant=pcs(FollowupSupport.required(o,"contaminant-pcs"));
        if (intended.length!=contaminant.length) throw new IOException("Both supplied PC vectors must have equal dimension");
        double alpha=FollowupSupport.number(o,"alpha",0.03);
        if (alpha<0 || alpha>1) throw new IOException("Require --alpha in [0,1]");
        String policy=o.getOrDefault("depth-policy","source");
        if (!Set.of("source","all").contains(policy)) throw new IOException("Choose --depth-policy source or all");
        var paths=new LinkedHashMap<String,Path>();
        var hashes=new LinkedHashMap<String,String>();
        for (String k:List.of("pileup","sites-bed","sites-ud","sites-mu")) {
            Path p=VerifyBamId2Native.file(o,k);paths.put(k,p);hashes.put(k,FollowupSupport.hash(p));
        }
        manifest.put("input_file_sha256",hashes);
        manifest.put("supplied_intended_pcs",intended);
        manifest.put("supplied_contaminant_pcs",contaminant);
        Data data=read(paths,contaminant,intended,policy.equals("source"),warnings);
        if (data.offPanel>0) warnings.add(data.offPanel+" observed sites fell outside the reference panel and were ignored. Verify the assembly and contig names.");
        if (policy.equals("all")) warnings.add("All covered sites were used as requested. The original depth and marker-availability checks were disabled.");
        Score fixed=score(data.markers,alpha);
        double[] grid=new double[51];
        boolean omission=fixed.underflow>0;
        int best=0;
        double maximum=Double.NEGATIVE_INFINITY;
        try (var table=VariantScoreAnalysis.output(dir,"profile.tsv","alpha","negative_log_likelihood","underflow_sites")) {
            for (int i=0;i<grid.length;i++) {
                Score result=score(data.markers,i/100.0);
                grid[i]=result.nll;
                if (grid[i]<grid[best]) best=i;
                maximum=Math.max(maximum,grid[i]);
                omission|=result.underflow>0;
                table.printRecord(i/100.0,result.nll,result.underflow);
            }
        }
        double fitted=best/100.0, fittedValue=grid[best];
        if (!omission && maximum-fittedValue>Math.max(1e-10,64*Math.ulp(fittedValue))) {
            for (int i=0;i<grid.length;i++) {
                if (i>0 && grid[i]>grid[i-1] || i+1<grid.length && grid[i]>grid[i+1]) continue;
                if (i>0 && i+1<grid.length && grid[i]==grid[i-1] && grid[i]==grid[i+1]) continue;
                double lo=Math.max(0,i-1)/100.0, hi=Math.min(50,i+1)/100.0;
                var optimum=new BrentOptimizer(1e-9,1e-11).optimize(new MaxEval(160),
                        new UnivariateObjectiveFunction(x->{
                            Score v=score(data.markers,x);
                            if (v.underflow!=0) throw new ArithmeticException("Numerical underflow within the fitted interval. Reduce excessive site depth");
                            return v.nll;
                        }),GoalType.MINIMIZE,new SearchInterval(lo,hi));
                if (optimum.getValue()<fittedValue) { fitted=optimum.getPoint(); fittedValue=optimum.getValue(); }
            }
        } else {
            fitted=Double.NaN; fittedValue=Double.NaN;
            warnings.add(omission ? "The original arithmetic omitted one or more underflowed sites. The fixed-PC profile estimate is unavailable. Review coverage and use a consistent-depth panel."
                    : "The fixed-PC likelihood is flat. Supply additional informative reads before estimating a mixture fraction.");
        }
        try (var table=VariantScoreAnalysis.output(dir,"likelihood.tsv","alpha","negative_log_likelihood","null_negative_log_likelihood",
                "fixed_pc_profile_alpha","fixed_pc_profile_negative_log_likelihood","panel_sites","covered_sites","included_sites","included_observations","underflow_sites")) {
            table.printRecord(alpha,fixed.nll,grid[0],Double.isFinite(fitted)?fitted:"NA",Double.isFinite(fittedValue)?fittedValue:"NA",
                    data.panelRows,data.covered,data.markers.size(),data.retainedReads,fixed.underflow);
        }
    }

    private static double[] pcs(String s) {
        String[] tokens=s.split("[,:]",-1);
        double[] a=new double[tokens.length];
        for (int i=0;i<a.length;i++) a[i]=FollowupSupport.finite(tokens[i],"PC coordinate");
        return a;
    }
    private static Map<Locus,Bases> pileup(Path file,List<String> warnings) throws IOException {
        long trailing=0;
        Map<Locus,Bases> observed=new HashMap<>();
        try (var r=FollowupSupport.textReader(file)) {
            for (String s;(s=r.readLine())!=null;) {
                if (s.isBlank()) continue;
                String[] f=s.split("\t",-1);
                if (f.length!=6 || f[2].length()!=1 || f[0].isEmpty()) throw new IOException("Require six tab-delimited columns from the original --OutputPileup");
                int n=Integer.parseInt(f[3]),pos=Integer.parseInt(f[1]);
                if (pos<1 || n<0 || n!=f[4].length() || n>f[5].length()) throw new IOException("Pileup requires a quality for each observed base at "+f[0]+":"+pos);
                trailing+=f[5].length()-n;
                if (n==0) continue;
                for (int i=0;i<n;i++) {
                    char b=f[4].charAt(i),q=f[5].charAt(i);
                    if (".,ACGTNacgtn".indexOf(b)<0 || q<33 || q>126) throw new IOException("Require the original SNP-only .Pileup without raw mpileup insertion/deletion or read-start syntax");
                }
                if (observed.putIfAbsent(new Locus(f[0],pos),new Bases(f[2].charAt(0),f[4],f[5]))!=null)
                    throw new IOException("Duplicate pileup coordinate "+f[0]+":"+pos);
            }
        }
        if (trailing>0) warnings.add(trailing+" trailing quality characters have no corresponding observed base. The original likelihood uses the first quality per observed base.");
        return observed;
    }

    private static Data read(Map<String,Path> files,double[] contaminant,double[] intended,boolean sourceSanity,List<String> warnings) throws IOException {
        Map<Locus,Bases> observed=pileup(files.get("pileup"),warnings);
        var markers=new ArrayList<Marker>();
        int rows=0;
        long reads=0;
        double squaredDepths=0;
        var seen=new HashSet<Locus>();
        try (var bed=FollowupSupport.textReader(files.get("sites-bed"));
             var ud=FollowupSupport.textReader(files.get("sites-ud"));
             var mu=FollowupSupport.textReader(files.get("sites-mu"))) {
            for(String row;(row=bed.readLine())!=null;) {
                rows++;
                String u=ud.readLine(),m=mu.readLine();
                if (u==null || m==null) throw new IOException("Mismatched BED, UD and mu row counts");
                String[] b=row.trim().split("\\s+"),v=u.trim().split("\\s+"),mean=m.trim().split("\\s+");
                if (b.length!=5 || mean.length!=2 || v.length<intended.length) throw new IOException("Invalid reference columns on row "+rows);
                int start=Integer.parseInt(b[1]),end=Integer.parseInt(b[2]);
                if (start<0 || (long)start+1!=end || b[3].length()!=1 || b[4].length()!=1 ||
                        "ACGT".indexOf(b[3])<0 || "ACGT".indexOf(b[4])<0 || b[3].equals(b[4])) throw new IOException("Require one biallelic SNP per BED interval at row "+rows);
                Locus site=new Locus(b[0],end);
                if (!seen.add(site)) throw new IOException("Duplicate reference BED coordinate "+b[0]+":"+end);
                String[] label=mean[0].split("[:_]",-1);
                if (label.length>=2 && label[1].matches("[0-9]+") &&
                        (!label[0].equals(b[0]) || Integer.parseInt(label[1])!=end))
                    throw new IOException("BED/mu coordinate mismatch at row "+rows);
                if (label.length>=3 && label[2].matches("[ACGT]/[ACGT]") && !label[2].equals(b[3]+"/"+b[4]))
                    throw new IOException("BED/mu allele mismatch at row "+rows);
                double dosageMean=FollowupSupport.finite(mean[1],"marker mean dosage");
                double cScore=0,iScore=0;
                for (int j=0;j<intended.length;j++) {
                    double loading=FollowupSupport.finite(v[j],"UD loading");
                    cScore+=loading*contaminant[j];iScore+=loading*intended[j];
                }
                Bases match=observed.get(site);
                if (match==null) continue;
                if (Character.toUpperCase(match.reference)!=b[3].charAt(0)) throw new IOException("Pileup/reference allele mismatch at "+b[0]+":"+end);
                short[] observations=new short[match.bases.length()];
                for (int j=0;j<observations.length;j++) {
                    char ch=match.bases.charAt(j);
                    int category=ch=='.' || ch==',' ? 0 : Character.toUpperCase(ch)==b[4].charAt(0) ? 1 : 2;
                    observations[j]=(short)(94*category+match.qualities.charAt(j)-33);
                }
                markers.add(new Marker(priors((cScore+dosageMean)/2),priors((iScore+dosageMean)/2),observations));
                reads+=observations.length;squaredDepths+=(double)observations.length*observations.length;
            }
            if (mu.readLine()!=null || ud.readLine()!=null) throw new IOException("Mismatched BED, UD and mu row counts");
        }
        int covered=markers.size(),offPanel=observed.size()-covered;
        if (covered==0) throw new IOException("No observations matched the reference BED and assembly");
        if (sourceSanity) {
            double avg=(double)reads/covered, sd=Math.sqrt(Math.max(0,squaredDepths/covered-avg*avg));
            markers.removeIf(m->m.observations.length<avg-3*sd || m.observations.length>avg+3*sd);
            if (markers.size()<=1000 || markers.size()<=0.1*rows) throw new IOException("Original marker sanity check failed: "+markers.size()+" remaining of "+rows+". Supply more covered markers; use --depth-policy all only for an explicitly bounded diagnostic");
            reads=markers.stream().mapToLong(m->m.observations.length).sum();
        }
        return new Data(markers,rows,covered,offPanel,reads);
    }

    private static double[] priors(double frequency) {
        double p=Math.min(0.99995,Math.max(0.00005,frequency));
        return new double[]{(1-p)*(1-p),2*p*(1-p),p*p};
    }
    static Score score(List<Marker> markers,double alpha) {
        double[][] emission=new double[3*94][9];
        for (int q=0;q<94;q++) {
            double error=Math.pow(10,-q/10.0);
            for (int g1=0;g1<3;g1++) for (int g2=0;g2<3;g2++) {
                double alt=(alpha*g1+(1-alpha)*g2)/2;
                int pair=3*g1+g2;
                emission[q][pair]=Math.log((1-alt)*(1-error)+alt*error/3);
                emission[94+q][pair]=Math.log(alt*(1-error)+(1-alt)*error/3);
                emission[188+q][pair]=Math.log(2*error/3);
            }
        }
        double nll=0;
        int underflow=0;
        double[] logProducts=new double[9];
        for (Marker m:markers) {
            Arrays.fill(logProducts,0);
            for (short value:m.observations) {
                double[] probabilities=emission[value];
                for (int k=0;k<9;k++) logProducts[k]+=probabilities[k];
            }
            double p=0;
            for (int g1=0;g1<3;g1++) for (int g2=0;g2<3;g2++)
                p+=Math.exp(logProducts[g1*3+g2])*m.contaminant[g1]*m.intended[g2];
            if (p>0) nll-=Math.log(p);
            else underflow++;
        }
        return new Score(nll,underflow);
    }
}
