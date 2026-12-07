/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.RealMatrix;
import org.jlinalg.cli.BridgePrsLocusData.Variant;

/** Publication-era ridge.fit, noncentral.ridge.fit and the restricted-prior calculation. */
final class BridgePrsPosterior {
    private BridgePrsPosterior() {}
    static final List<String> PRODUCTS=List.of("weights.tsv","precision.tsv");
    static final String REVISION="fc7eb56a30aaee2d45c4fc3f0a8e5ee45105576b";

    private static RealMatrix inverse(RealMatrix a) throws IOException {
        var solver=new LUDecomposition(a,Double.MIN_VALUE).getSolver();
        if (!solver.isNonSingular()) throw new IOException("Locus precision is singular");
        RealMatrix inverse=solver.getInverse();
        double condition = a.getNorm()*inverse.getNorm();
        if (!Double.isFinite(condition) || 1/condition < Math.ulp(1.0))
            throw new IOException("Locus precision is computationally singular; inspect LD and shrinkage parameters");
        return inverse;
    }

    private static void write(Path stage, List<Variant> variants, double[] means, RealMatrix precision)
            throws IOException {
        try(var out=Files.newBufferedWriter(stage.resolve("weights.tsv"));
            var mat=Files.newBufferedWriter(stage.resolve("precision.tsv"))) {
            out.write("snp\teffect.allele\tref.allele\taf\tbeta\tposterior\n");
            mat.write("snp");
            for(Variant v:variants) mat.write("\t"+v.id());
            mat.newLine();
            for(int i=0;i<means.length;i++) {
                if(!Double.isFinite(means[i])) throw new IOException("Nonfinite posterior for "+variants.get(i).id());
                Variant v=variants.get(i);
                out.write(String.join("\t",v.id(),v.effect(),v.reference(),Double.toString(v.af()),
                        Double.toString(v.beta()),Double.toString(means[i]))+"\n");
                mat.write(v.id());
                for(int j=0;j<means.length;j++) mat.write("\t"+precision.getEntry(i,j));
                mat.newLine();
            }
        }
    }

    private static int[] indices(List<Integer> values) {return values.stream().mapToInt(Integer::intValue).toArray();}

    static Map<String,Object> run(boolean transfer, Map<String,String> opts, Path stage, List<String> warnings)
            throws IOException {
        Map<String,String> digests=new LinkedHashMap<>();
        List<Variant> priorVariants=List.of();
        RealMatrix priorPrecision=null;
        Map<String,Integer> priorIndex=new HashMap<>();
        Map<String,Variant> priorCoding=new HashMap<>();
        if(transfer) {
            Path dir=Path.of(FollowupSupport.required(opts,"prior"));
            Path betas=BridgePrsLocusData.file(dir.resolve("weights.tsv"));
            Path matrix=BridgePrsLocusData.file(dir.resolve("precision.tsv"));
            priorVariants=BridgePrsLocusData.variants(betas,"posterior",true);
            priorPrecision=BridgePrsLocusData.matrix(matrix,priorVariants);
            for(int i=0;i<priorVariants.size();i++) {
                Variant v=priorVariants.get(i);
                priorIndex.put(v.id(),i);priorCoding.put(v.id(),v);
            }
            digests.put(betas.toString(),FollowupSupport.hash(betas));
            digests.put(matrix.toString(),FollowupSupport.hash(matrix));
        }
        var input=BridgePrsLocusData.load(opts,digests,warnings,transfer?priorCoding:null);
        var variants=new ArrayList<Variant>();
        List<Integer> retained=new ArrayList<>(), sourceIndices=new ArrayList<>(), directions=new ArrayList<>();
        int notShared=0, filtered=0;
        boolean strand=FollowupSupport.bool(opts,"strand-check",false);
        for(int i=0;i<input.variants().size();i++) {
            Variant v=input.variants().get(i);
            if(transfer&&!priorIndex.containsKey(v.id())) {notShared++;continue;}
            if(transfer?(v.af()<=.005 || v.af()>=.995):v.af()==0) {filtered++;continue;}
            int sign=1;
            if(transfer) {
                int ix=priorIndex.get(v.id());
                sourceIndices.add(ix);
                Variant source=priorVariants.get(ix);
                sign=BridgePrsLocusData.orientation(v.effect(),v.reference(),source.effect(),source.reference(),strand);
                if(sign==0) throw new IOException("Target covariance alleles cannot be oriented to the prior at "+v.id()
                        +"; supply aligned effects and LD or use --bfile to estimate LD in the prior coding");
                v=new Variant(v.id(),source.effect(),source.reference(),sign*v.beta(),sign<0?1-v.af():v.af());
            }
            variants.add(v);retained.add(i);directions.add(sign);
        }
        int n=variants.size();
        if(n==0) throw new IOException("No variants remain after overlap and the original allele-frequency filter");
        if(notShared+filtered>0) warnings.add("Target-only SNPs: "+notShared+". SNPs excluded by the release's reference allele-frequency rule: "+filtered+".");
        int[] order=indices(retained);
        RealMatrix precision=input.covariance().getSubMatrix(order,order);
        double[] rhs=new double[n];
        for(int i=0;i<n;i++) {
            Variant v=variants.get(i);
            rhs[i]=v.beta()*2*v.af()*(1-v.af());
            for(int j=0;j<n;j++) precision.multiplyEntry(i,j,directions.get(i)*directions.get(j));
        }
        Map<String,Object> audit=new LinkedHashMap<>();
        audit.put("revision",REVISION);audit.put("source_sha256",digests);audit.put("retained_variants",n);
        if(transfer) {
            double weight=FollowupSupport.number(opts,"prior-weight",1);
            if(weight<0) throw new IOException("--prior-weight must be nonnegative");
            int[] kept=indices(sourceIndices);
            RealMatrix restricted=priorPrecision.getSubMatrix(kept,kept);
            double[] original=priorVariants.stream().mapToDouble(Variant::beta).toArray();
            double[] projected=priorPrecision.operate(original);
            // The historical code multiplies all prior coefficients before restricting the RHS.
            // For a partial overlap it explicitly solves the restricted system and multiplies back.
            double[] priorRhs=new double[n];
            for(int i=0;i<n;i++) priorRhs[i]=projected[kept[i]];
            if(n<original.length) priorRhs=restricted.operate(inverse(restricted).operate(priorRhs));
            for(int i=0;i<n;i++) rhs[i]+=weight*priorRhs[i];
            precision=precision.add(restricted.scalarMultiply(weight));
            audit.put("original_source_variants",original.length);audit.put("prior_weight",weight);
        } else {
            double lambda=FollowupSupport.number(opts,"lambda",1), s=FollowupSupport.number(opts,"s",1);
            if(lambda<0) throw new IOException("--lambda must be nonnegative");
            for(int i=0;i<n;i++) {
                double af=variants.get(i).af(), shrinkage=lambda*Math.pow(2*af*(1-af),s);
                if(!Double.isFinite(shrinkage)) throw new IOException("Nonfinite prior precision for "+variants.get(i).id());
                precision.addToEntry(i,i,shrinkage);
            }
            audit.put("lambda",lambda);audit.put("s",s);
        }
        write(stage,variants,inverse(precision).operate(rhs),precision);
        return audit;
    }
}
