/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import static org.jlinalg.cli.ZcallCalibrationInput.*;
import static org.jlinalg.cli.ZcallCalibrationModel.*;

final class ZcallCalibration {
    static final Set<String> OPTIONS = Set.of("report","clusters","z","z-grid","weighted","min-intensity","out");
    static final String HELP = """
            zcall calibrate --report GENOMESTUDIO.tsv --out NEW [--z 7 | --z-grid 3,4,5,6,7,8,9,10]
            zcall calibrate --clusters EGT_EXPORT.tsv --out NEW [--z 7]
              The report accepts Name, Chr, Position and per-sample GType/X/Y triplets. --clusters accepts
              the fitted model table from gentrain clusters. Defaults: --weighted true --min-intensity 0.2.
              thresholds.tsv contains SNP, Tx and Ty. Report calibration evaluates the common sites.
              A z-grid selects the highest global concordance, keeping the first candidate in a tie.
            """;
    private ZcallCalibration() {}
    private static List<Integer> candidates(Map<String,String> opts) throws IOException {
        if (opts.containsKey("z") && opts.containsKey("z-grid")) throw new IOException("Choose either --z or --z-grid");
        String[] items = opts.getOrDefault("z-grid",opts.getOrDefault("z","7")).split(",",-1);
        if (!opts.containsKey("z-grid") && items.length!=1) throw new IOException("--z takes one integer; use --z-grid for several");
        var values=new LinkedHashSet<Integer>();
        try {
            for (String item : items) if (!values.add(Integer.valueOf(item.strip()))) throw new IOException("Repeated z-score " + item);
        } catch (NumberFormatException e) { throw new IOException("Supply an integer z-score or comma-separated integer --z-grid",e); }
        return List.copyOf(values);
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        boolean report=opts.containsKey("report");
        if (report==opts.containsKey("clusters")) throw new IOException("Supply exactly one calibration input, --report or --clusters");
        if (!report && opts.containsKey("z-grid")) throw new IOException("Individual GType/X/Y observations are required to select z; use --report or supply a fixed --z with --clusters");
        List<Integer> zs=candidates(opts);
        boolean weighted=FollowupSupport.bool(opts,"weighted",true);
        double floor;
        try { floor=Double.parseDouble(opts.getOrDefault("min-intensity","0.2")); }
        catch (NumberFormatException e) { throw new IOException("Supply a finite --min-intensity",e); }
        if (!Double.isFinite(floor)) throw new IOException("Supply a finite --min-intensity");
        Path path=Path.of(FollowupSupport.required(opts,report?"report":"clusters"));
        if (Files.notExists(path)) throw new NoSuchFileException(path.toString());
        int[] total={0};
        if (report) {
            try (var r=new ZcallReport(path)) { total[0]=r.samples().size(); }
        } else {
            clusters(path,(s,r)->total[0]=Math.max(total[0],s.called()));
        }
        List<Training> rows=new ArrayList<>();
        try (var table=VariantScoreAnalysis.output(out,"training.tsv","SNP","meanX","meanY","sdX","sdY","nMinorHom","nCommonHom")) {
            scan(report,path,(s,r)->{
                if (!common(s,total[0],report)) return;
                var t=Training.of(s);
                if (!(Double.isFinite(t.x()) && Double.isFinite(t.y()) && Double.isFinite(t.sx()) && Double.isFinite(t.sy())))
                    throw new IOException("Nonfinite fitted training value at " + s.id() + "; examine this locus and the supplied intensities");
                rows.add(t);
                table.printRecord(s.id(),t.x(),t.y(),t.sx(),t.sy(),t.minor(),t.common());
            });
        }
        var fits=models(rows,weighted);
        try (var table=VariantScoreAnalysis.output(out,"betas.tsv","Model","Beta0","Beta1","pBeta0","pBeta1")) {
            for (int i=0;i<fits.length;i++) {
                var fit=fits[i];
                table.printRecord(NAMES[i],fit.intercept(),fit.slope(),value(fit.interceptP()),value(fit.slopeP()));
            }
        }
        int chosen=zs.get(0);
        if (report) chosen=evaluate(path,total[0],zs,fits,floor,out,warnings);
        final int selected=chosen;
        long[] tally={0,0};
        try (var table=VariantScoreAnalysis.output(out,"thresholds.tsv","SNP","Tx","Ty")) {
            scan(report,path,(s,r)->{
                var limit=threshold(s,fits,selected,floor);
                table.printRecord(s.id(), limit==null ? "NA" : limit.tx(), limit==null ? "NA" : limit.ty());
                tally[limit==null ? 1 : 0]++;
            });
        }
        manifest.put("source_profile",report ? "GenomeStudio report 3.4" : "GenomeStudio EGT 2.3");
        manifest.put("calibration_input_sha256",FollowupSupport.hash(path));
        manifest.put("sample_denominator",total[0]); manifest.put("training_markers",rows.size());
        manifest.put("weighted",weighted); manifest.put("min_intensity",floor);
        manifest.put("candidate_z",zs); manifest.put("selected_z",selected);
        manifest.put("finite_threshold_markers",tally[0]); manifest.put("unavailable_threshold_markers",tally[1]);
        if (tally[1]>0) warnings.add(tally[1]+" markers have unavailable thresholds. Check common-homozygote counts, normalized intensities and the minimum-intensity setting.");
    }

    private static void scan(boolean report,Path path,Consumer callback) throws IOException {
        if (report) reports(path,callback); else clusters(path,callback);
    }

    private static int evaluate(Path file,int samples,List<Integer> zs,Fit[] fits,double floor,Path out,
                                List<String> warnings) throws IOException {
        Evaluation[] evaluations=new Evaluation[zs.size()];
        for (int i=0;i<evaluations.length;i++) evaluations[i]=new Evaluation();
        long[] skipped={0,0};
        reports(file,(s,r)->{
            if (!common(s,samples,false)) return;
            if (s.id().contains("Name") || r.chromosome().contains("Name") || r.position().contains("Name")) {
                skipped[0]++; return; // calibrateZ.py's second pass tests the entire line for "Name".
            }
            Limit[] limits=new Limit[zs.size()];
            for (int k=0;k<limits.length;k++) {
                limits[k]=threshold(s,fits,zs.get(k),floor);
                if (limits[k]!=null) evaluations[k].markers++;
            }
            boolean swap=s.bb().n()>s.aa().n();
            for (int i=0;i<samples;i++) {
                double x=r.x(i), y=r.y(i);
                if (!Double.isFinite(x) || !Double.isFinite(y)) { skipped[1]++; continue; }
                int gt=index(r.genotype(i),swap);
                for (int k=0;k<limits.length;k++) {
                    Limit l=limits[k];
                    if (l==null) continue;
                    String called = (x>=l.tx() && y<=l.ty()) ? "AA" : (x<=l.tx() && y>=l.ty()) ? "BB"
                            : (x>l.tx() && y>l.ty()) ? "AB" : "NC";
                    evaluations[k].counts[gt][index(called,swap)]++;
                }
            }
        });
        if (skipped[0]>0) warnings.add(skipped[0]+" common marker lines contain the literal Name and were skipped by the original calibration rule.");
        if (skipped[1]>0) warnings.add(skipped[1]+" common-site sample observations lacked finite normalized intensities and were omitted from concordance.");
        int best=0;
        double top=-1;
        boolean undefined=false;
        try (var stats=VariantScoreAnalysis.output(out,"concordance.tsv","z","evaluated_markers","global_concordance_pct",
                     "specificity_pct","sensitivity_ab_pct","sensitivity_bb_pct","npv_pct","ppv_ab_pct","ppv_bb_pct","nAA","nAB","nBB","nNC");
             var cells=VariantScoreAnalysis.output(out,"confusion.tsv","z","original","recalled","n")) {
            for (int k=0;k<zs.size();k++) {
                var e=evaluations[k]; long[][] c=e.counts;
                long[] row=new long[4],col=new long[4];
                for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
                    row[i]+=c[i][j]; col[j]+=c[i][j];
                    cells.printRecord(zs.get(k),GROUPS[i],GROUPS[j],c[i][j]);
                }
                double global=percent(c[0][0]+c[1][1]+c[2][2],row[0]+row[1]+row[2]);
                if (global>top) { top=global; best=k; }
                for (int i=0;i<3;i++) if (row[i]==0 || col[i]==0) undefined=true;
                stats.printRecord(zs.get(k),e.markers,value(global),value(percent(c[0][0],row[0])),
                        value(percent(c[1][1],row[1])),value(percent(c[2][2],row[2])),value(percent(c[0][0],col[0])),
                        value(percent(c[1][1],col[1])),value(percent(c[2][2],col[2])),row[0],row[1],row[2],row[3]);
            }
        }
        if (top<0 && zs.size()>1) throw new IOException("Cannot select z without any evaluable common-site calls; check training sample count and normalized intensities");
        if (undefined) warnings.add("Some concordance metrics have zero denominators and are reported as NA. Check the confusion table before interpreting them.");
        return zs.get(best);
    }

    private static final String[] GROUPS={"AA","AB","BB","NC"};
    private static class Evaluation { final long[][] counts=new long[4][4]; int markers; }

    private static int index(String gt,boolean swap) throws IOException {
        return switch(gt) {
            case "AA" -> swap ? 2 : 0; case "AB" -> 1; case "BB" -> swap ? 0 : 2; case "NC" -> 3;
            default -> throw new IOException("Unexpected A/B genotype: "+gt);
        };
    }

    private static double percent(long n,long d) { return d==0 ? Double.NaN : 100.0*((double)n/d); }
    private static String value(double x) { return Double.isFinite(x) ? Double.toString(x) : "NA"; }
}
