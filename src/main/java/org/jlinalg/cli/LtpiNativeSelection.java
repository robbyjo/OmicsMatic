/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.linear.*;

/** The bounded-prefix genetic R² criterion of LTPI's automatic trait selection algorithm. */
final class LtpiNativeSelection {
    private static final double[] SHRINKAGE = {.01,.10,.19,.28,.37,.46,.54,.63,.72,.81,.90,.99};
    private record Step(int index, double r2, double condition) {}
    private LtpiNativeSelection() {}

    static void run(Map<String,String> options,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var covariance = LtpiNativeData.covariance(Path.of(FollowupSupport.required(options,"gencov")));
        String name = FollowupSupport.required(options,"pi");
        int target = covariance.names().indexOf(name);
        if (target < 0) throw new IOException("Target trait missing from covariance: " + name);
        for (int i = 0; i < covariance.names().size(); i++)
            if (!(covariance.matrix()[i][i] > 0)) throw new IOException("Genetic variance must be positive for " + covariance.names().get(i));
        int q = Integer.parseInt(options.getOrDefault("Q","30"));
        if (q < 1) throw new IOException("--Q must be a positive target-inclusive trait count");
        double cutoff = FollowupSupport.number(options,"r2",0);
        if (cutoff < 0) throw new IOException("--r2 must be nonnegative");
        int n = covariance.names().size();
        int count = Math.min(q,n)-1;
        if (q > n) warnings.add("Limited the target-inclusive --Q to the " + n + " supplied traits.");
        var eligible = new ArrayList<Integer>();
        var excluded = new ArrayList<String>();
        for (int i = 0; i < n; i++) {
            if (i == target) continue;
            // The archived code tests nt not in PI, where PI is a string, not a singleton collection.
            if (name.contains(covariance.names().get(i))) excluded.add(covariance.names().get(i));
            else eligible.add(i);
        }
        if (!excluded.isEmpty()) {
            warnings.add("The source excludes auxiliary labels contained within the target label: " + String.join(", ",excluded));
            if (count > eligible.size()) throw new IOException("The v1.0 substring exclusion leaves fewer eligible traits than --Q requests. Lower --Q or use unambiguous labels.");
        }
        double chosen = Double.NaN;
        List<Step> kept = List.of();
        if (count > 0) {
            for (double value : SHRINKAGE) {
                double[][] omega = shrink(covariance.matrix(),value);
                List<Step> trial = greedy(omega,target,eligible,count);
                double previous = 0;
                boolean valid = true;
                for (Step s : trial) {
                    if (!(s.r2 >= previous && s.r2 <= 1)) { valid = false; break; }
                    previous = s.r2;
                }
                if (!valid) continue;
                chosen = value;
                int end = 0;
                previous = 0;
                for (Step s : trial) {
                    if (!(s.r2 - previous > cutoff)) break;
                    previous = s.r2;
                    end++;
                }
                kept = trial.subList(0,end);
                break;
            }
            if (Double.isNaN(chosen)) throw new IOException("No shrinkage yielded a bounded nondecreasing R2 trajectory. Check the genetic covariance.");
        }
        if (kept.isEmpty()) warnings.add("No auxiliary trait passed the requested count and R2 threshold. The native selection lists only the target; v1.0 writes no selection files here.");
        var names = new ArrayList<>(List.of(name));
        try (var table = VariantScoreAnalysis.output(out,"r2_summary.tsv","TID","R2","COND")) {
            for (Step s : kept) {
                String trait = covariance.names().get(s.index);
                names.add(trait);
                table.printRecord(trait,s.r2,s.condition);
            }
        }
        Files.write(out.resolve("selected_traits.txt"),names);
        Files.writeString(out.resolve("shrinkage_value.txt"), LtpiNativeData.formatted(chosen) + "\n");
        manifest.put("target",name);
        manifest.put("eligible_auxiliary_traits",eligible.size());
        manifest.put("requested_Q_including_target",q);
        manifest.put("minimum_strict_increment",cutoff);
        manifest.put("selected_auxiliary_traits",kept.size());
    }

    private static double[][] shrink(double[][] g,double f) {
        int n = g.length;
        double trace = 0;
        for (int i = 0; i < n; i++) trace += g[i][i];
        double[][] result = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) result[i][j] = (1-f)*g[i][j];
            result[i][i] += f*(trace/n);
        }
        return result;
    }

    private static List<Step> greedy(double[][] omega,int target,List<Integer> eligible,int n) {
        var steps = new ArrayList<Step>();
        var selected = new int[n];
        var used = new boolean[omega.length];
        for (int i = 0; i < n; i++) {
            Step best = null;
            for (int candidate : eligible) {
                if (used[candidate]) continue;
                selected[i] = candidate;
                Step s = evaluate(omega,target,selected,i+1);
                if (best == null || s.r2 > best.r2) best = s;
            }
            selected[i] = best.index;
            used[best.index] = true;
            steps.add(best);
        }
        return steps;
    }

    private static Step evaluate(double[][] omega,int target,int[] chosen,int n) {
        double[][] sub = new double[n][n];
        double[] cross = new double[n];
        for (int i = 0; i < n; i++) {
            cross[i] = omega[target][chosen[i]];
            for (int j = 0; j < n; j++) sub[i][j] = omega[chosen[i]][chosen[j]];
        }
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(sub,false));
        double[] singular = svd.getSingularValues();
        double[] u = svd.getUT().operate(cross), v = svd.getVT().operate(cross);
        double explained = 0;
        for (int i = 0; i < n; i++)
            if (singular[i] > 1e-15*singular[0]) explained += u[i]*v[i]/singular[i];
        double h2 = omega[target][target];
        double r2 = 1 - (h2-explained)/h2;
        return new Step(chosen[n-1],r2,Math.log10(singular[0]/singular[n-1]));
    }
}
