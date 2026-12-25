/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.CancellationException;
import org.jlinalg.genetics.PrsCsMath;
import org.jlinalg.genetics.PrsCsPosterior;

/** Fit each requested chromosome in one Java process with the same seed per chain. */
final class PrsCsNative {
    private PrsCsNative() { }
    static final String ACTION="Review WARNINGS.md, analysis-status.json, session.yaml and variant-ledger.tsv. "
            +"Check the supplied LD reference, assembly, ancestry, sample size, sampling schedule and resource limits. "
            +"Correct the reported cause and rerun in a new directory. Native fitting needs no external interpreter.";

    static void requireInputs(Path summary, Path bim, Path reference, String kind,
            List<Integer> chromosomes) throws PrsCsRuntime.Unavailable {
        var paths=new ArrayList<>(List.of(summary,bim,reference.resolve("snpinfo_"+kind+"_hm3")));
        for (int c:chromosomes) paths.add(reference.resolve("ldblk_"+kind+"_chr"+c+".hdf5"));
        for (var file:paths) if (Files.notExists(file))
            throw new PrsCsRuntime.Unavailable("Missing PRS-CS input "+file+". Supply the matching file.",null);
    }

    private static BufferedWriter writer(Path directory, String filename, String header) throws IOException {
        BufferedWriter out=Files.newBufferedWriter(directory.resolve(filename),StandardCharsets.UTF_8,
                StandardOpenOption.CREATE_NEW);
        try {
            out.write(header);
            return out;
        } catch (IOException failure) {
            out.close();
            throw failure;
        }
    }

    static void fit(PrsCsInputs.Prepared input, Path directory, PrsCsPosterior.Settings settings,
            String output, String units, boolean writePsi, boolean score, double tolerance,
            int timeout, long expected, long used, Map<String,Object> session) throws Exception {
        boolean means=!output.equals("draws"), samples=!output.equals("mean");
        var limits=input.limits();
        int retained=settings.retained();
        long bytes=Math.addExact(used,1_048_576);
        bytes=Math.addExact(bytes,Math.multiplyExact(32,expected));
        for (var v:input.byId().values()) {
            long width=v.id().getBytes(StandardCharsets.UTF_8).length;
            if (samples && width+128L+32L*retained>limits.lineBytes())
                throw new IOException("Native draw row exceeds --maximum-line-bytes");
            bytes=Math.addExact(bytes,640L+4*width);
        }
        if (bytes>limits.reportBytes()) throw new IOException("Expected native exports exceed --maximum-report-mib");
        session.put("conservative_report_bytes_before_fit",bytes);
        var ld=new LinkedHashMap<String,Object>();
        var chains=new ArrayList<Map<String,Object>>();
        session.put("ld_validation",ld);
        session.put("native_chains",chains);
        session.put("native_java_version",System.getProperty("java.version"));
        session.put("native_sampler","PRS-CS, reference-order SVD, upper Cholesky, NumPy RandomState");
        long start=System.nanoTime(), budget=timeout*1_000_000_000L;
        Runnable check=()->{
            if (System.nanoTime()-start>=budget)
                throw new CancellationException("Native PRS-CS exceeded --timeout-seconds");
        };
        String identity="chromosome\tvariant\tposition\tea\toa\treference_ea_frequency\teffect_units";
        long count=0, variants=0;
        try (var mean=means ? writer(directory,"posterior-means.tsv",identity+"\tposterior_mean_raw\n") : null;
             var draws=samples ? writer(directory,"posterior-draws.tsv",identity) : null;
             var psi=writePsi ? writer(directory,"shrinkage.tsv","chromosome\tvariant\tposterior_psi_raw\n") : null;
             var weights=score ? writer(directory,"score-weights.tsv","variant\tea\toa\tweight\tea_frequency\n") : null;
             var report=writer(directory,"ld-validation.tsv","chromosome\tselected_block\tfirst_snp\tlast_snp\tmarkers\n")) {
            if (samples) {
                for (int i=1; i<=retained; i++) draws.write("\tdraw_"+i);
                draws.write("\n");
            }
            for (var entry:input.model().entrySet()) {
                check.run();
                int c=entry.getKey();
                var snps=entry.getValue();
                var blocks=PrsCsNativeLd.read(input,c,tolerance,ld);
                int index=0, ordinal=0;
                long cells=0;
                for (double[][] block:blocks) {
                    int end=Math.addExact(index,block.length);
                    cells=Math.addExact(cells,(long)block.length*block.length);
                    report.write(c+"\t"+(++ordinal)+"\t"+snps.get(index).id()+"\t"+snps.get(end-1).id()
                            +"\t"+block.length+"\n");
                    index=end;
                }
                long available=limits.retainedBytes()-input.estimatedRetained()-64*cells;
                if (available<0 || snps.size()>available/(160L+(samples ? 8L*retained : 0)))
                    throw new IOException("Native posterior storage exceeds --maximum-retained-mib");
                double[] marginal=snps.stream().mapToDouble(PrsCsInputs.Variant::marginal).toArray();
                var result=PrsCsPosterior.fit(blocks,marginal,settings,samples,check);
                chains.add(Map.of("chromosome",c,"variants",snps.size(),"blocks",blocks.size(),
                        "retained",result.retained(),"mean_phi",result.meanPhi(),"mean_sigma",result.meanSigma()));
                for (int i=0; i<snps.size(); i++) {
                    var v=snps.get(i);
                    String prefix=c+"\t"+v.id()+"\t"+v.position()+"\t"+v.effectAllele()+"\t"
                            +v.otherAllele()+"\t"+v.frequency()+"\t"+units;
                    double factor=units.equals("standardized") ? 1 : PrsCsMath.genotypeStandardDeviation(v.frequency());
                    if (means) {
                        double effect=scaled(result.mean()[i],factor);
                        mean.write(prefix+"\t"+effect+"\n");
                        count++;
                        if (score) weights.write(v.id()+"\t"+v.effectAllele()+"\t"+v.otherAllele()+"\t"
                                +PrsCsMath.perAllele(result.mean()[i],v.frequency())+"\t"+v.frequency()+"\n");
                    }
                    if (samples) {
                        draws.write(prefix);
                        for (double value:result.draws()[i]) {
                            draws.write("\t"+scaled(value,factor));
                            count++;
                        }
                        draws.write("\n");
                    }
                    if (writePsi) psi.write(c+"\t"+v.id()+"\t"+result.psi()[i]+"\n");
                    variants++;
                }
            }
        }
        check.run();
        if (count!=expected || variants!=input.byId().size())
            throw new IOException("Native posterior output dimensions differ");
        session.put("posterior_validation",Map.of("variants",variants,"posterior_scalars",count,
                "psi_fields",writePsi ? variants : 0));
        var hashes=new LinkedHashMap<String,String>();
        for (var name:List.of("posterior-means.tsv","posterior-draws.tsv","shrinkage.tsv",
                "score-weights.tsv","ld-validation.tsv")) {
            var path=directory.resolve(name);
            if (Files.exists(path)) hashes.put(name,FollowupSupport.hash(path));
        }
        session.put("native_output_sha256",hashes);
    }

    private static double scaled(double beta, double factor) {
        double value=beta/factor;
        if (!Double.isFinite(value)) throw new ArithmeticException("Non-finite PRS-CS export");
        return value;
    }
}
