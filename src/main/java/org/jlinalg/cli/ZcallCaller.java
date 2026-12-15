/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** GenomeStudio zCall 3.4 no-call postprocessing. */
final class ZcallCaller {
    private ZcallCaller() {}
    static final Set<String> OPTIONS=Set.of("report","thresholds","out");
    static final String HELP="""
            zcall call --report genome-studio.tsv[.gz] --thresholds thresholds.tsv --out NEW
              Input header: Name, Chr, Position, then sample.GType, sample.X, sample.Y triplets (tabs).
              Supply original A/B genotypes and normalized Cartesian X and Y intensities.
              Threshold header: SNP, Tx, Ty. Write NA for an unavailable cutoff.
              Produces calls.tped, calls.tfam, rescued.tsv and per-marker.tsv.
            """;
    static String classify(double x,double y,double tx,double ty) {
        if (!Double.isFinite(x) || !Double.isFinite(y) || !Double.isFinite(tx) || !Double.isFinite(ty)) return "NC";
        if (x>=tx && y<=ty) return "AA";
        if (x<=tx && y>=ty) return "BB";
        return x>tx && y>ty?"AB":"NC";
    }
    static void alleles(BufferedWriter writer,String call) throws IOException {
        writer.write(' ');writer.write(call.equals("NC")?'0':call.charAt(0));
        writer.write(' ');writer.write(call.equals("NC")?'0':call.charAt(1));
    }
    static String pedigree(String id) {return id+" "+id+" 0 0 -9 -9";}

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,"report"));
        Path limits=Path.of(FollowupSupport.required(opts,"thresholds"));
        var cutoffs=ZcallCutoffs.load(limits,warnings);
        long markers=0,priorMissing=0,recalled=0,missingXY=0,missingLimit=0;
        int samples;
        var used=new java.util.HashSet<String>();
        try (var report=new ZcallReport(path);
             var tfam=Files.newBufferedWriter(dir.resolve("calls.tfam"));
             var tped=Files.newBufferedWriter(dir.resolve("calls.tped"));
             var rescued=VariantScoreAnalysis.output(dir,"rescued.tsv","marker","sample","prior_call","zcall","x","y","tx","ty");
             var audit=VariantScoreAnalysis.output(dir,"per-marker.tsv","marker","prior_called","prior_nc","rescued_aa",
                     "rescued_ab","rescued_bb","low_signal","unavailable_intensity","unavailable_threshold","remaining_nc")) {
            samples=report.samples().size();
            for (String id:report.samples()) {tfam.write(pedigree(id));tfam.write('\n');}
            while (report.next()) {
                String id=report.marker();
                used.add(id);markers++;
                var t=cutoffs.get(id);
                int original=0,aa=0,ab=0,bb=0,low=0,absent=0,undefined=0;
                tped.write(report.chromosome()+" "+id+" 0 "+report.position());
                for (int i=0;i<samples;i++) {
                    String gt=report.genotype(i);
                    if (!gt.equals("NC")) original++;
                    else if (!t.available()) undefined++;
                    else if (!Double.isFinite(report.x(i)) || !Double.isFinite(report.y(i))) absent++;
                    else {
                        gt=classify(report.x(i),report.y(i),t.tx(),t.ty());
                        switch (gt) {
                            case "AA" -> aa++;
                            case "AB" -> ab++;
                            case "BB" -> bb++;
                            default -> low++;
                        }
                        if (!gt.equals("NC")) rescued.printRecord(id,report.samples().get(i),"NC",gt,report.x(i),report.y(i),t.tx(),t.ty());
                    }
                    alleles(tped,gt);
                }
                tped.write('\n');
                audit.printRecord(id,original,samples-original,aa,ab,bb,low,absent,undefined,low+absent+undefined);
                priorMissing+=samples-original;recalled+=(long)aa+ab+bb;missingXY+=absent;missingLimit+=undefined;
            }
        }
        if (markers==0) warnings.add("The report contained no markers. Check the export and marker filter.");
        if (missingXY+missingLimit>0) warnings.add(missingXY+" no-calls lacked usable intensities and "+missingLimit+
                " lacked paired cutoffs. These remain no-calls. Inspect per-marker.tsv.");
        if (used.size()<cutoffs.byMarker.size())
            warnings.add((cutoffs.byMarker.size()-used.size())+" threshold marker IDs were absent from the report. Verify the assay or selected panel.");
        manifest.put("report_sha256",FollowupSupport.hash(path));manifest.put("threshold_sha256",FollowupSupport.hash(limits));
        manifest.put("markers",markers);manifest.put("samples",samples);manifest.put("prior_no_calls",priorMissing);
        manifest.put("rescued",recalled);manifest.put("remaining_no_calls",priorMissing-recalled);
    }
}
