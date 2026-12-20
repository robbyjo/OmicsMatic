/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

import static org.jlinalg.cli.ColocPriorMath.*;

/** Sensitivity bounds are extrema of passing grid points. Preserve holes and source failures. */
final class ColocIntervals {
    private ColocIntervals() {}

    record Run(int first, int last, double lower, double upper) {}

    record Scan(String status, int passed, int invalidGrid, int invalidPoints, List<Run> runs) {
        Double lower() { return runs.isEmpty() ? null : runs.get(0).lower(); }
        Double upper() { return runs.isEmpty() ? null : runs.get(runs.size()-1).upper(); }
        boolean evaluated() { return status.equals("EVALUATED"); }
        String admission() {
            return !evaluated() ? "UNAVAILABLE" : invalidPoints>0 ? "SOURCE_ONLY" : "OK";
        }
    }

    // The R helper rejects the entire vector when either rounded endpoint leaves the valid domain.
    // Keep this distinct from the endpoint-pinned grid in the general sensitivity command.
    static Scan scan(ColocPriorInput.Row row, ColocPriorRule rule, int steps) {
        if (row==null) return unavailable("NO_SHARED");
        if (row.n()==1) return unavailable("SINGLE_VARIANT");
        var p=row.original();
        sensitivity(p,2); // Validate source bounds before rebuilding the rounded grid.
        double low=p.p1()*p.p2(), high=p.p1();
        double start=Math.log10(low), end=Math.log10(high);
        if (Math.pow(10,start)<low || Math.pow(10,end)>Math.min(p.p1(),p.p2()))
            return unavailable("GRID_REJECTED");
        int first=-1, count=0, negative=0, invalid=0;
        double lower=0, previous=0;
        List<Run> runs=new ArrayList<>();
        for (int j=0;j<steps;j++) {
            double x=Math.pow(10, j==steps-1 ? end : start+j*((end-start)/(steps-1)));
            if (!(x>previous)) throw new IllegalArgumentException("Grid must be strictly increasing");
            var point=evaluate(row,new Priors(p.p1(),p.p2(),x),true,rule);
            if (point.prior()[0]<0) ++negative;
            if (!point.status().equals("OK")) ++invalid;
            if (point.pass()) {
                ++count;
                if (first<0) {first=j+1; lower=x;}
            } else if (first>=0) {
                runs.add(new Run(first,j,lower,previous));
                first=-1;
            }
            previous=x;
        }
        if (first>=0) runs.add(new Run(first,steps,lower,previous));
        return new Scan("EVALUATED",count,negative,invalid,List.copyOf(runs));
    }

    private static Scan unavailable(String status) {
        return new Scan(status,0,0,0,List.of());
    }

    static String match(Scan scan, ColocIntervalInput.Entry entry) {
        if (!scan.evaluated()) return "UNAVAILABLE";
        return close(scan.lower(),entry.lower()) && close(scan.upper(),entry.upper()) ? "MATCH" : "DIFFER";
    }

    private static boolean close(Double a, Double b) {
        return a==null || b==null ? a==b : Math.abs(a-b)<=1e-12*Math.max(a,b);
    }

    static Priors paper(int n, Priors p) {
        return new Priors(p.p1(),p.p2(),n*1e-6>=1 ? 1.0/(n+1.0) : 1e-6);
    }
}
