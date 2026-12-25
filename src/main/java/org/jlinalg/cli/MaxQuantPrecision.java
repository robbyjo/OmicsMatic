/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.integer;
import static org.jlinalg.cli.ReporterBounds.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Effect, pooled test and permutation decision sensitivity on fixed TMT10 membership. */
final class MaxQuantPrecision {
    private MaxQuantPrecision() {}
    private static final String PREFIX="Reporter intensity corrected ";

    private static int[] channels(String list) throws IOException {
        String[] fields=list.split(",",-1);
        if (fields.length!=6 || new HashSet<>(List.of(fields)).size()!=6)
            throw new IOException("Give six distinct channels, first triplicate then second");
        int[] result=new int[6];
        for (int j=0;j<6;j++) {
            if (!fields[j].matches("[1-9]|10")) throw new IOException("Use channel numbers from 1 through 10");
            result[j]=Integer.parseInt(fields[j])-1;
        }
        return result;
    }

    // Inspect the literal decimals even in rows outside the analysis panel.
    private static Range[][] audit(Path path, Map<Integer,double[]> panel, int[] channels,
                                   int digits, Map<String,Long> totals) throws IOException {
        Range[][] box=new Range[panel.size()][6];
        int at=0;
        long zeros=0,full=0,positive=0;
        var order=panel.keySet().iterator();
        try (var t=new MaxQuantTable(path)) {
            while (t.next()) {
                int id=t.id("id");
                boolean keep=panel.containsKey(id);
                if (keep && (!order.hasNext() || order.next()!=id))
                    throw new IOException("Protein order changed between reads");
                for (int j=0;j<10;j++) {
                    String key=PREFIX+(j+1);
                    String token=t.token(key);
                    try {
                        BigDecimal exact=new BigDecimal(token).stripTrailingZeros();
                        if (exact.signum()==0) {
                            zeros++;
                            t.require(!keep,"Zero in the complete panel");
                            continue;
                        }
                        t.require(exact.signum()>0 && exact.doubleValue()>0 && exact.precision()<=digits,
                                "Check decimal precision, range and --digits for "+key);
                        positive++;
                        if (exact.precision()==digits) full++;
                        if (keep) {
                            t.require(exact.doubleValue()==panel.get(id)[j],"Changed reporter in "+key);
                            for (int c=0;c<6;c++) if (channels[c]==j) box[at][c]=log(token,digits);
                        }
                    } catch (NumberFormatException | ArithmeticException e) {
                        throw new IOException("Check decimal reporter "+key+" for group "+id,e);
                    }
                }
                if (keep) at++;
            }
        }
        if (order.hasNext()) throw new IOException("Missing complete measurements on second read");
        totals.put("zero_reporters",zeros);
        totals.put("positive_reporters",positive);
        totals.put("using_all_digits",full);
        return box;
    }

    // All statistical reductions use double. Only the named operations are rounded to float.
    private enum Arithmetic {
        DOUBLE(false,false), LOG32(false,false), LOG_CENTER32(false,true),
        INPUT_LOG32(true,false), INPUT_LOG_CENTER32(true,true);
        final boolean input,center;
        Arithmetic(boolean input,boolean center) { this.input=input; this.center=center; }
        double logValue(double v) throws IOException {
            if (input) v=(float)v;
            if (!(v>0) || !Double.isFinite(v))
                throw new IOException("Check intensity range for the binary32 input sensitivity");
            double x=Math.log(v)/Math.log(2);
            return this==DOUBLE ? x : (float)x;
        }
        double centerValue(double v) { return center ? (float)v : v; }
    }

    private static void arithmetic(Path dir, Map<Integer,double[]> panel, int[] channels,
                                   PerseusBalanced plan, Range[][] bounds, Map<String,Long> totals)
            throws IOException {
        int n=panel.size();
        int[] ids=panel.keySet().stream().mapToInt(Integer::intValue).toArray();
        Range[] medianRange=medians(bounds);
        for (Range[] row:bounds) for (int j=0;j<6;j++) row[j]=row[j].minus(medianRange[j]);
        Decision[] decisions=decisions(bounds,plan);
        try (var values=output(dir,"precision.tsv","group_id","effect_low","effect","effect_high",
                    "se_low","se","se_high","p_low","p","p_high","q_low","q","q_high","selected","status");
             var fits=output(dir,"arithmetic.tsv","group_id","profile","effect","se","p","logp","q","selected");
             var centers=output(dir,"medians.tsv","channel","profile","median","export_low","export_high")) {
            for (Arithmetic mode:Arithmetic.values()) {
                double[][] data=new double[n][6];
                for (int j=0;j<6;j++) {
                    double[] col=new double[n];
                    for (int i=0;i<n;i++) col[i]=data[i][j]=mode.logValue(panel.get(ids[i])[channels[j]]);
                    double m=mode.centerValue(median(col));
                    boolean nominal=mode==Arithmetic.DOUBLE;
                    centers.printRecord(channels[j]+1,mode,m,nominal?medianRange[j].lo():"NA",
                            nominal?medianRange[j].hi():"NA");
                    for (double[] row:data) row[j]=mode.centerValue(row[j]-m);
                }
                var report=PerseusStatistics.permutation(data,GROUPS,false,0,plan);
                long passes=0,unavailable=0;
                for (int i=0;i<n;i++) {
                    var t=report.tests()[i];
                    boolean ok=report.selected()[i];
                    if (ok) passes++;
                    boolean valid=t.se()>0 && t.p()>0;
                    if (!valid) unavailable++;
                    fits.printRecord(ids[i],mode,t.difference(),t.se(),t.p(),valid?-Math.log10(t.p()):"NA",
                            report.q()[i],ok);
                    if (mode!=Arithmetic.DOUBLE) continue;
                    Band r=test(bounds[i],GROUPS);
                    Decision d=decisions[i];
                    if (!r.effect().contains(t.difference()) || !r.se().contains(t.se()) || !r.p().contains(t.p())
                            || !d.q().contains(report.q()[i]) || ok && d.status().equals("STABLE_FAIL")
                            || !ok && d.status().equals("STABLE_PASS"))
                        throw new IOException("Sensitivity check disagrees with nominal group "+ids[i]+". Check precision");
                    totals.merge(d.status(),1L,Long::sum);
                    if (r.se().lo()==0) totals.merge("possible_zero_se",1L,Long::sum);
                    values.printRecord(ids[i],r.effect().lo(),t.difference(),r.effect().hi(),
                            r.se().lo(),t.se(),r.se().hi(),r.p().lo(),t.p(),r.p().hi(),
                            d.q().lo(),report.q()[i],d.q().hi(),ok,d.status());
                }
                totals.put(mode+"_selected",passes);
                totals.put(mode+"_logp_unavailable",unavailable);
            }
        }
    }

    static void run(Map<String,String> options,Path groups,Path dir,Map<String,Long> totals,
                    List<String> warnings,Map<String,Object> manifest) throws IOException {
        int digits=integer(options,"digits",5,1,12);
        PerseusBalanced plan;
        if ("all".equals(options.get("permutations"))) {
            if (options.containsKey("t-seed")) throw new IOException("Omit --t-seed with --permutations all");
            plan=PerseusBalanced.all(GROUPS);
            manifest.put("randomization","balanced_exhaustive");
        } else {
            plan=PerseusBalanced.sampled(integer(options,"permutations",250,1,100000),
                    integer(options,"t-seed",7,0,Integer.MAX_VALUE));
            manifest.put("t_seed",plan.seed());
        }
        int[] channels=channels(options.getOrDefault("channels","3,5,7,2,4,6"));
        manifest.put("channels",Arrays.stream(channels).map(j->j+1).boxed().toList());
        manifest.put("significant_digits",digits);
        manifest.put("permutations",plan.repetitions());
        var panel=MaxQuantEffects.completeReporters(groups,totals);
        var box=audit(groups,panel,channels,digits,totals);
        for (String k:List.of("STABLE_PASS","STABLE_FAIL","UNRESOLVED","possible_zero_se")) totals.put(k,0L);
        warnings.add("WARNING. Confirm channel assignment, export precision and filtering. All ten corrected "
                +"channels must be positive. Zeros stay excluded. Rounding is an assumption, not measured uncertainty.");
        warnings.add("Intervals apply to the nominal double calculation and the chosen balanced permutations only. Check UNRESOLVED "
                +"rows before using the 5% cutoff. Per-threshold q can differ from the selection decision. "
                +"The four binary32 profiles test separate arithmetic assumptions.");
        if (panel.isEmpty()) return;
        arithmetic(dir,panel,channels,plan,box,totals);
        if (totals.get("possible_zero_se")>0)
            warnings.add("Possible zero SE. Review precision.tsv for P intervals spanning 0 to 1. "
                    +"Nominal zero SE uses P=1 and unavailable log P.");
        if (totals.get("UNRESOLVED")>0)
            warnings.add("WARNING. "+totals.get("UNRESOLVED")+" decisions unresolved. Obtain original precision "
                    +"before treating these as stable. Overlapping intervals do not prove a reversal.");
    }
}
