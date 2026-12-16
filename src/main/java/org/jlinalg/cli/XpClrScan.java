/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.stats.NumpyRandomState;

/** Native population A (test) versus B (reference) XP-CLR scan. */
final class XpClrScan {
    private XpClrScan() {}
    private static final Set<String> OPTIONS=Set.of("vcf","samples-a","samples-b","map","pop-a","pop-b",
        "chr","chrom","size","step","start","stop","ld","rrate","min-snps","max-snps","minsnps","maxsnps",
        "phased","seed","out");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println("xpclr scan --vcf FILE --samples-a IDS --samples-b IDS --chr CHR --out NEW");
            out.println("xpclr scan --map SNPFILE --pop-a GENO --pop-b GENO --chr CHR --out NEW");
            out.println("Use sample files (one ID per line) or comma-separated IDs. A is the test population, B is the reference.");
            out.println("--size 20000 --step 20000 --start 1 --stop BP --min-snps 10 --max-snps 200 --ld 0.95 --rrate 1e-8 --phased false --seed 1");
            out.println("Over-cap windows use a seeded NumPy RandomState permutation. The original CLI leaves its seed unspecified.");
            return 0;
        }
        try {
            var options=FollowupSupport.options(args,OPTIONS);
            for (var alias:Map.of("chrom","chr","minsnps","min-snps","maxsnps","max-snps").entrySet())
                if (options.containsKey(alias.getKey()) && options.putIfAbsent(alias.getValue(),options.remove(alias.getKey()))!=null)
                    throw new IllegalArgumentException("Duplicate option --"+alias.getValue());
            return VariantScoreAnalysis.execute("XPCLR","scan",options,out,err,
                (products,manifest,warnings)->scan(options,products,manifest,warnings));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See xpclr --help.");
            return 2;
        }
    }

    private record Window(long start,long stop,int first,int last,int used,int available,XpClrLikelihood.Fit fit) {
        double score() { return fit==null?Double.NaN:2*(fit.best()-fit.neutral()); }
    }

    private static void scan(Map<String,String> o,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String chr=FollowupSupport.required(o,"chr");
        int size=FollowupSupport.integer(o,"size",20000,1,Integer.MAX_VALUE);
        int step=FollowupSupport.integer(o,"step",20000,1,Integer.MAX_VALUE);
        int min=FollowupSupport.integer(o,"min-snps",10,2,Integer.MAX_VALUE);
        int max=FollowupSupport.integer(o,"max-snps",200,min,Integer.MAX_VALUE);
        int start=FollowupSupport.integer(o,"start",1,1,Integer.MAX_VALUE);
        double ld=FollowupSupport.number(o,"ld",.95), rate=FollowupSupport.number(o,"rrate",1e-8);
        if (ld<0 || ld>1 || rate<0) throw new IOException("Require 0 <= LD cutoff <= 1 and a nonnegative recombination rate");
        boolean phased=FollowupSupport.bool(o,"phased",false);
        long seed=Long.parseLong(o.getOrDefault("seed","1"));
        var rng=new NumpyRandomState(seed);
        var data=XpClrScanData.read(o,chr,rate,phased);
        var sites=data.sites;
        int stop=FollowupSupport.integer(o,"stop",sites.get(sites.size()-1).position(),1,Integer.MAX_VALUE);
        if (stop<=start) throw new IOException("--stop must exceed --start for at least one window");
        double[] drift=new double[sites.size()];
        for (int j=0;j<sites.size();j++) {
            var s=sites.get(j);
            double q=s.freqB(), d=s.altA()/(double)s.totalA()-q;
            drift[j]=d*d/(q*(1-q));
        }
        double omega=XpClrLikelihood.sum(drift)/drift.length;
        var engine=new XpClrLikelihood(omega);
        var windows=new ArrayList<Window>();
        int sparse=0,subsampled=0;
        for (long lo=start;lo<stop;lo+=step) {
            long hi=lo-1+size;
            int left=lowerBound(sites,lo), right=lowerBound(sites,hi), n=right-left;
            if (n<min) {
                windows.add(new Window(lo,hi,0,0,n,n,null)); sparse++; continue;
            }
            if (!(Double.isFinite(omega) && omega>0))
                throw new IOException("Global drift omega is zero or nonfinite; use populations with measurable allele-frequency differences");
            int[] indices=sample(left,right,max,rng);
            if (n>max) subsampled++;
            int[] den=ldDenominators(sites,indices,(float)ld);
            var fit=engine.fit(sites,indices,den);
            windows.add(new Window(lo,hi,sites.get(indices[0]).position(),sites.get(indices[indices.length-1]).position(),
                                   indices.length,n,fit));
        }
        if (sparse>0) warnings.add(sparse+" of "+windows.size()+" windows contain fewer than "+min+" eligible SNPs. Their likelihoods and scores are blank; review the SNP counts or change the window or minimum.");
        if (subsampled>0) warnings.add(subsampled+" windows exceed --max-snps and use seed "+seed+" with NumPy RandomState sampling. The original CLI leaves its seed unspecified. Record the seed to reproduce the scan.");
        if (data.slashHeterozygotes>0) warnings.add("The phased calculation used the supplied allele order for "+data.slashHeterozygotes+" unphased heterozygote calls in population B. Use confirmed phased genotypes or rerun with --phased false.");
        if (data.paddedHaploids>0) warnings.add(data.paddedHaploids+" haploid calls were padded with one missing allele, as in the diploid scikit-allel reader. Check ploidy before interpretation.");
        if (engine.unconverged>0) warnings.add(engine.unconverged+" distinct evaluated SNP likelihoods returned a QUADPACK integration diagnostic. The finite estimates were retained as in Harding 1.1.2; inspect sensitivity to these values.");
        if (engine.zeroIntegrals>0) warnings.add(engine.zeroIntegrals+" distinct evaluated SNP likelihoods had an integral of zero and use the source penalty of -1800.");
        int finite=windows.size()-sparse;
        double[] scores=new double[windows.size()];
        for (int i=0;i<scores.length;i++) if (windows.get(i).fit()!=null) scores[i]=windows.get(i).score();
        double mean=XpClrLikelihood.sum(scores)/finite;
        for (int i=0;i<scores.length;i++) if (windows.get(i).fit()!=null) {
            double delta=scores[i]-mean; scores[i]=delta*delta;
        }
        double sd=Math.sqrt(XpClrLikelihood.sum(scores)/finite);
        if (!(sd>0)) warnings.add("Normalized XP-CLR is undefined because the scored windows have zero variance or no finite score. Inspect raw XP-CLR and SNP counts.");
        try (var t=VariantScoreAnalysis.output(out,"xpclr.tsv","id","chrom","start","stop","pos_start","pos_stop",
                "modelL","nullL","sel_coef","nSNPs","nSNPs_avail","xpclr","xpclr_norm")) {
            for (var w:windows) {
                String id=String.format(Locale.ROOT,"%s_%08d_%08d",chr,w.start,w.stop);
                var fit=w.fit;
                t.printRecord(id,chr,w.start,w.stop,w.first,w.last,fit==null?"":fit.best(),
                        fit==null?"":fit.neutral(),fit==null?"":fit.selection(),(double)w.used,(double)w.available,
                        fit==null?"":w.score(),fit!=null && sd>0?(w.score()-mean)/sd:"");
            }
        }
        var hashes=new LinkedHashMap<String,String>();
        for (String name:List.of("vcf","map","pop-a","pop-b","samples-a","samples-b"))
            if (o.containsKey(name) && !(name.startsWith("samples-") && o.get(name).contains(",")))
                hashes.put(name, FollowupSupport.hash(Path.of(o.get(name))));
        manifest.put("input_sha256",hashes);
        manifest.put("source","hardingnj/xpclr 1.1.2 dc470638161a01593da3d545ddec3b7ab6c7baf9");
        manifest.put("sample_counts",Map.of("A",data.samplesA,"B",data.samplesB));
        manifest.put("sites",Map.of("input",data.records,"eligible",sites.size(),"multiallelic",data.multiallelic,
                    "all_missing_in_a_population",data.missing,"fixed_or_singleton_in_B",data.fixed));
        manifest.put("omega",omega);
        manifest.put("sampling_seed",seed);
        manifest.put("scored_windows",finite);
        manifest.put("subsampled_windows",subsampled);
        manifest.put("quadpack_nonconvergence",engine.unconverged);
        manifest.put("zero_integral_penalties",engine.zeroIntegrals);
    }

    private static int lowerBound(List<XpClrScanData.Site> sites,long pos) {
        int lo=0,hi=sites.size();
        while (lo<hi) {
            int mid=(lo+hi)>>>1;
            if (sites.get(mid).position()<pos) lo=mid+1; else hi=mid;
        }
        return lo;
    }

    /** RandomState.choice without replacement takes a prefix of a full shuffled range. */
    static int[] sample(int left,int right,int max,NumpyRandomState rng) {
        int[] indices=new int[right-left];
        for (int i=0;i<indices.length;i++) indices[i]=left+i;
        if (indices.length<=max) return indices;
        for (int i=indices.length-1;i>0;i--) {
            int mask=-1>>>Integer.numberOfLeadingZeros(i), k;
            do { k=rng.nextInt() & mask; } while (k>i);
            int swap=indices[i]; indices[i]=indices[k]; indices[k]=swap;
        }
        int[] chosen=Arrays.copyOf(indices,max);
        Arrays.sort(chosen);
        return chosen;
    }

    private static int[] ldDenominators(List<XpClrScanData.Site> sites,int[] ix,float cutoff) {
        int[] den=new int[ix.length];
        Arrays.fill(den,1);
        for (int i=0;i<ix.length;i++) {
            byte[] a=sites.get(ix[i]).ld();
            for (int j=0;j<i;j++) {
                float r=rogersHuff(a,sites.get(ix[j]).ld());
                if (Float.isNaN(r) || r*r>cutoff) { den[i]++; den[j]++; }
            }
        }
        return den;
    }

    /** The scikit-allel int8 implementation accumulates in float32 and excludes negative calls pairwise. */
    static float rogersHuff(byte[] a,byte[] b) {
        float x=0,y=0,xx=0,yy=0,xy=0;
        int n=0;
        for (int j=0;j<a.length;j++) {
            int u=a[j],v=b[j];
            if (u<0 || v<0) continue;
            n++; x+=u; y+=v; xx+=u*u; yy+=v*v; xy+=u*v;
        }
        if (n==0 || xx==0 || yy==0) return Float.NaN;
        x/=n; y/=n;
        float vx=xx/n-x*x,vy=yy/n-y*y,cov=xy/n-x*y;
        return (float)(cov/Math.sqrt(vx*vy));
    }
}
