/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.GctaLdScores;
import static org.jlinalg.cli.GctaWorkflowFiles.*;

/** Native additive LD scoring from the captured PLINK panel. */
final class GctaNativeLd {
    private GctaNativeLd() { }
    static final String PROFILE="GCTA1.94.1-additive-LD-blocks";
    static final String METRICS="worker/ld-metrics.json";

    static void run(Path root, Map<String,Object> r, Prepared input, Map<String,Object> manifest) throws IOException {
        calculate(root,r,input,false);
        manifest.put("native_source_profile",PROFILE);
        manifest.put("upstream_source_commit",GctaWorkflowRuntime.SOURCE);
        manifest.put("native_java_version",System.getProperty("java.version"));
    }

    static void calculate(Path root, Map<String,Object> r, Prepared input, boolean verify) throws IOException {
        int n=input.samples().size(), m=input.variants().size();
        if (m>number(r,"maximum_result_rows")) throw new IOException("maximum_result_rows exceeded before LD fitting");
        if (m>number(r,"maximum_audit_entries")) throw new IOException("maximum_audit_entries exceeded before LD fitting");
        if ((long)m*n>number(r,"maximum_native_cells")) throw new IOException("maximum_native_cells exceeded before LD fitting");
        int window=(int)(1000*((Number)r.get("ld_window_kb")).doubleValue());
        int region=r.containsKey("ld_region_kb") ? (int)number(r,"ld_region_kb")*1000 : 0;
        double cutoff=((Number)r.get("ld_rsq_cutoff")).doubleValue();
        var map=input.variants().stream().map(v->new GctaLdScores.Marker(v.chromosome(),v.position())).toList();
        GctaLdScores.Result fit;
        try (var bed=new RandomAccessFile(root.resolve("inputs/genotypes.bed").toFile(),"r")) {
            var packed=new byte[(int)((n+3L)/4)];
            fit=GctaLdScores.calculate(map,n,(j,row)->{
                long offset=3L+(long)input.variants().get(j).ordinal()*packed.length;
                if (bed.getFilePointer()!=offset) bed.seek(offset);
                bed.readFully(packed);
                for (int i=0; i<n; i++) {
                    int code=(packed[i/4]>>>(2*(i%4)))&3;
                    row[i]=switch(code) { case 0->2; case 2->1; case 3->0; default->-1; };
                }
            },window,region,cutoff,Boolean.TRUE.equals(r.get("ld_adjusted")),
                number(r,"maximum_native_cells"),number(r,"maximum_work"));
        }
        var stats=new LinkedHashMap<String,Object>();
        stats.put("window_bp",window);
        stats.put("region_bp",region);
        stats.put("visited_pairs",fit.pairs());
        stats.put("missing_calls",fit.missingCalls());
        stats.put("zero_norm_markers",fit.zeroNormMarkers());
        stats.put("near_cutoff_pairs",fit.nearCutoffPairs());
        stats.put("mean_segment_markers",fit.markersPerRegion());
        stats.put("cross_chromosome_regions",fit.regionsAcrossChromosomes());
        stats.put("negative_means",fit.rows().stream().filter(row->row.mean()<0).count());
        stats.put("without_neighbors",fit.rows().stream().filter(row->row.neighbors()==0).count());
        byte[] metrics=RsemJson.bytes(stats);
        long remaining=number(r,"maximum_output_bytes")-metrics.length;
        Path path=root.resolve("worker/result.score.ld");
        try (var original=verify ? new BufferedInputStream(Files.newInputStream(path)) : null;
             var output=verify ? null : new BufferedOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE_NEW))) {
            for (int j=-1; j<m; j++) {
                if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("LD export interrupted");
                String line;
                if (j<0) line=region==0 ? "SNP chr bp MAF mean_rsq snp_num max_rsq ldscore"
                        : "SNP chr bp freq mean_rsq snp_num max_rsq ldscore_SNP ldscore_region";
                else {
                    var v=input.variants().get(j);
                    var s=fit.rows().get(j);
                    double p=s.a1Frequency();
                    line=v.id()+" "+v.chromosome()+" "+v.position()+" "+(region==0 ? Math.min(p,1-p) : p)
                            +" "+s.mean()+" "+s.neighbors()+" "+s.maximum()+" "+s.score()
                            +(region==0 ? "" : " "+s.regional());
                }
                byte[] bytes=(line+"\n").getBytes(StandardCharsets.UTF_8);
                remaining-=bytes.length;
                if (remaining<0) throw new IOException("maximum_output_bytes exceeded in native LD export");
                if (!verify) output.write(bytes);
                else if (!Arrays.equals(original.readNBytes(bytes.length),bytes))
                    throw new IOException("Recomputed native LD differs at output line "+(j+2));
            }
            if (verify && original.read()!=-1) throw new IOException("Extra bytes in native LD output");
        }
        compareOrWrite(root.resolve(METRICS),metrics,verify);
    }

    static String warnings(Map<String,Object> fit) {
        if (!(fit.get("native_ld") instanceof Map<?,?> stats)) return "";
        StringBuilder text=new StringBuilder("**Check the LD reference and sample ancestry.** Confirm marker order, window and adjustment. Negative adjusted means are retained. Native VERIFY recomputes all scores from the captured BED. See docs/literature/gcta-ld-score.md.\n\n");
        if (((Number)stats.get("cross_chromosome_regions")).longValue()>0)
            text.append("**WARNING. Regional smoothing crosses chromosome boundaries.** GCTA 1.94.1 averages across these boundaries. Review the affected regions or run each chromosome separately with a documented new request.\n\n");
        if (((Number)stats.get("zero_norm_markers")).longValue()>0 || ((Number)stats.get("missing_calls")).longValue()>0)
            text.append("**Check missing and invariant calls.** Centered missing values and zero-norm correlations contribute zero before adjustment. Review worker/ld-metrics.json and confirm your panel QC.\n\n");
        if (((Number)stats.get("near_cutoff_pairs")).longValue()>0)
            text.append("**WARNING. Raw r-squared within 1e-6 of the cutoff.** Check counts against your target GCTA build. Rounding can change inclusion.\n\n");
        if (((Number)stats.get("without_neighbors")).longValue()>0)
            text.append("**Check markers without qualifying neighbors.** Their per-marker score is one. Review density, block boundaries and cutoff.\n\n");
        return text.toString();
    }
}
