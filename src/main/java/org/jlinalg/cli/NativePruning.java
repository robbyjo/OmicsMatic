/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.concurrent.CancellationException;
import org.jlinalg.genetics.HardcallLd;

/** Unphased pairwise pruning in selected BIM order, keeping only the active window of calls. */
final class NativePruning {
    record Config(boolean kb, int size, int step, double r2, boolean backward) {}

    // PLINK 2.0.0-b.1.6, plink2_ld.cc and include/plink2_float.h.
    private static final double STRETCH = 1.0 + 0x1.0p-44;
    private static final int KEEP = -1, CONSTANT = -2, ISOLATED = -3;
    private final PlinkLdInputs input;
    private final List<PlinkLdInputs.Marker> markers;
    private final Config config;
    private final PlinkXPruning.Layout layout;
    private final long span, maxRows;
    private final double threshold;
    private final ArrayList<Row> active = new ArrayList<>();
    private final int[] reason, called, paired;
    private final double[] maf, conflict;
    private long windows, tested, undefined;
    private int peak, constant, singletons;

    private static final class Row {
        final int index;
        final HardcallLd.Calls calls;
        int next;
        Row(int index, HardcallLd.Calls calls) {
            this.index = index;
            this.calls = calls;
            next = index+1;
        }
    }

    NativePruning(PlinkLdInputs input, Config config, List<PlinkLdInputs.Marker> selected) {
        this(input,config,selected,null);
    }

    NativePruning(PlinkLdInputs input, Config config, List<PlinkLdInputs.Marker> selected,
                  PlinkXPruning.Layout layout) {
        this.layout = layout;
        this.input = input;
        this.config = config;
        markers = selected;
        int n = markers.size();
        reason = new int[n];
        called = new int[n];
        paired = new int[n];
        maf = new double[n];
        conflict = new double[n];
        span = config.size()*1000L;
        threshold = config.r2()*STRETCH;
        long budget = Math.min(512L<<20, Runtime.getRuntime().maxMemory()/4);
        maxRows = budget/(384L + 24L*((input.founders()+63)/64));
    }

    private static void interrupt() {
        if (Thread.currentThread().isInterrupted())
            throw new CancellationException("Interrupted during LD pruning");
    }

    private boolean femaleOnly(int i) {
        return layout != null && layout.regions()[i] == PlinkXPruning.Region.X_NONPAR;
    }

    private int founders(int i) {
        return femaleOnly(i) ? input.females() : input.founders();
    }

    private void load(int i, boolean isolated) throws IOException {
        interrupt();
        var calls = input.encoded(markers.get(i),femaleOnly(i));
        var f = calls.frequencies();
        called[i] = f.called();
        if (layout == null || f.called() == 0) {
            maf[i] = f.minorAlleleFrequency();
        } else {
            double a2 = f.allele2Count()/(2.0*f.called());
            maf[i] = Math.min(a2,1.0-a2);
        }
        if (isolated) {
            reason[i] = ISOLATED;
            singletons++;
            return;
        }
        // All heterozygotes have MAF .5 but no dosage variation.
        if (HardcallLd.pair(calls,calls,NativePruning::interrupt).status()!=HardcallLd.Status.DEFINED) {
            reason[i] = CONSTANT;
            constant++;
            return;
        }
        if (active.size()>=maxRows)
            throw new IOException("LD window exceeds the call cache. Check window units, "
                    + "available heap and marker selection. No window was truncated");
        reason[i] = KEEP;
        active.add(new Row(i,calls));
    }

    private boolean prune(Row first, Row second) {
        int a = first.index, b = second.index;
        tested++;
        var p = HardcallLd.pair(first.calls,second.calls,NativePruning::interrupt);
        if (p.status()!=HardcallLd.Status.DEFINED) {
            undefined++;
            return false;
        }
        // Preserve multiplication order at the threshold. MAF uses each marker's
        // own called founders, whereas r² uses their intersection.
        double cov = p.covarianceNumerator();
        double v1 = p.varianceNumeratorFirst(), v2 = p.varianceNumeratorSecond();
        double measured;
        int loser;
        if (layout == null) {
            if (cov*cov <= threshold*v1*v2) return false;
            measured = p.rSquared();
            loser = 1.0-maf[a] > (1.0-maf[b])*STRETCH ? a : b;
        } else {
            // PLINK 1.9 ld_prune uses cached inverse variances for complete calls
            // and compares minor frequencies directly (earlier marker wins ties).
            boolean complete = p.pairedCalls() == founders(a);
            measured = cov*cov*(complete ? (1.0/v1)*(1.0/v2) : 1.0/(v1*v2));
            if (measured <= threshold) return false;
            loser = maf[a] < (1.0-0x1.0p-44)*maf[b] ? a : b;
        }
        if (reason[loser]==KEEP) {
            reason[loser] = loser==a ? b : a;
            paired[loser] = p.pairedCalls();
            conflict[loser] = measured;
        }
        return true;
    }

    private void backward(int prior) {
        // Mode 2 visits new right endpoints in reverse order. A right endpoint
        // can still eliminate an earlier marker after losing to a later marker.
        for (int j=active.size()-1; j>=Math.max(1,prior); j--) {
            Row right = active.get(j);
            for (int i=j-1; i>=0; i--) {
                Row left = active.get(i);
                if (reason[left.index]!=KEEP) continue;
                if (prune(left,right) && reason[left.index]==KEEP) break;
            }
        }
    }

    private void forward(int prior) {
        // Mode 1 stops at the first conflict per left endpoint per pass.
        // Surviving pairs from earlier windows never need another calculation.
        boolean changed;
        do {
            changed = false;
            for (int i=0; i+1<active.size(); i++) {
                Row left = active.get(i);
                if (reason[left.index]!=KEEP) continue;
                for (int j=Math.max(i+1,prior); j<active.size(); j++) {
                    Row right = active.get(j);
                    if (right.index<left.next || reason[right.index]!=KEEP) continue;
                    left.next = right.index+1;
                    if (prune(left,right)) {
                        changed = true;
                        break;
                    }
                }
            }
        } while (changed);
    }

    private void group(int start, int end) throws IOException {
        active.clear();
        if (start+1==end) {
            load(start,true);
            return;
        }
        int next = start;
        while (next<end) {
            interrupt();
            int prior = active.size();
            int stop;
            if (config.kb()) {
                long lastBp = markers.get(start).bp()+span;
                stop = next;
                while (stop<end && markers.get(stop).bp()<=lastBp) stop++;
            } else {
                stop = start+Math.min(config.size(),end-start);
            }
            while (next<stop) load(next++,false);
            peak = Math.max(peak,active.size());
            windows++;
            if (config.backward()) backward(prior);
            else forward(prior);
            if (next==end) break;

            // Windows advance on original selected coordinates, including removed
            // markers. Skip kb starts which would only revisit existing pairs.
            if (config.kb()) {
                long min = markers.get(next).bp()-span;
                do { start++; } while (markers.get(start).bp()<min);
            } else {
                start += config.step();
            }
            int first = start;
            active.removeIf(row -> row.index<first || reason[row.index]!=KEEP);
        }
    }

    void write(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int start = 0;
        for (int i=0; i<markers.size(); i++) {
            var current = markers.get(i);
            if (current.bp()<=0)
                throw new IOException("Check BIM position for "+current.id()+". Require positive coordinates");
            if (i==0) continue;
            var prev = markers.get(i-1);
            boolean boundary = layout == null
                    ? current.chr()!=prev.chr() || (config.kb() && current.bp()-prev.bp()>span)
                    : !layout.sameBlock(i-1,i);
            if (boundary) {
                group(start,i);
                start = i;
            }
        }
        group(start,markers.size());
        active.clear();
        int retained = 0;
        String[] columns = {"SNP","CHR","BP","called","maf","decision","conflict_with","paired_calls","r2"};
        if (layout != null) {
            columns = java.util.Arrays.copyOf(columns,11);
            columns[9] = "region";
            columns[10] = "founders";
        }
        try (var in = Files.newBufferedWriter(dir.resolve("prune.in"));
             var out = Files.newBufferedWriter(dir.resolve("prune.out"));
             var audit = VariantScoreAnalysis.output(dir,"decisions.tsv",columns)) {
            for (int position=0; position<markers.size(); position++) {
                interrupt();
                int i = layout == null ? position : layout.bimOrder()[position];
                var m = markers.get(i);
                int other = reason[i];
                boolean keep = other==KEEP || other==ISOLATED;
                if (keep) retained++;
                var list = keep ? in : out;
                list.write(m.id());
                list.write('\n');
                String decision = switch (other) {
                    case KEEP -> "KEEP";
                    case ISOLATED -> "KEEP_ISOLATED";
                    case CONSTANT -> called[i]==0 ? "DROP_UNOBSERVED" : "DROP_CONSTANT";
                    default -> "DROP_LD";
                };
                Object[] row = {m.id(),m.chr(),m.bp(),called[i],called[i]==0 ? "NA" : maf[i],
                        decision,other<0 ? "NA" : markers.get(other).id(),
                        other<0 ? "NA" : paired[i],other<0 ? "NA" : conflict[i]};
                if (layout != null) {
                    row = java.util.Arrays.copyOf(row,columns.length);
                    row[9] = layout.regions()[i];
                    row[10] = founders(i);
                }
                audit.printRecord(row);
            }
        }
        manifest.put("retained",retained);
        manifest.put("removed",markers.size()-retained);
        manifest.put("tested_pairs",tested);
        manifest.put("undefined_pairs",undefined);
        manifest.put("constant_or_unobserved",constant);
        manifest.put("isolated",singletons);
        manifest.put("windows",windows);
        manifest.put("peak_window_rows",peak);
        if (constant>0)
            warnings.add("Removed "+constant+" constant or unobserved markers within pruning groups. Inspect decisions.tsv.");
        if (singletons>0)
            warnings.add("Kept "+singletons+" isolated markers without a pruning test. Check call quality, including missingness.");
        if (undefined>0)
            warnings.add("Undefined r² for "+undefined+" comparisons. Inspect missingness and variation on shared calls.");
        if (tested==0)
            warnings.add("NO PAIRS TESTED. Check the marker list, spacing and nonmissing variation.");
        if (retained==0)
            warnings.add("NO RETAINED MARKERS. Do not use the empty prune.in for extraction. Review decisions.tsv.");
    }
}
