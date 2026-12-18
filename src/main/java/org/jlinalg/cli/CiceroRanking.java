/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import java.io.IOException;

/** Numerical analysis of already annotated human reports for the CICERO 0.3.0 profile. */
final class CiceroRanking {
    private CiceroRanking() {}

    record Pair(String left,String right) {
        static Pair of(String a,String b) { return a.compareTo(b)<=0?new Pair(a,b):new Pair(b,a); }
    }
    record Interval(long start,long end) {
        boolean contains(long pos) { return pos>start && pos<end; }
    }
    record Prior(Set<Pair> pairs,Set<String> partners,Map<String,Interval> intervals) {}
    record Side(String gene,String chr,long pos,String strand,String feature,long reads,
                double matches,double repeat,double coverage,double ratio) {}

    static final class Event {
        final int row;
        final Map<String,String> fields;
        final Side a,b;
        final String type,orientation,frame;
        final boolean supportedFrame;
        String initial="",rating="";
        int duplicateOf,rank,medal;
        double score;

        Event(int row,Map<String,String> fields,Side a,Side b) {
            this.row=row;
            this.fields=fields;
            this.a=a;
            this.b=b;
            type=fields.get("type");
            orientation=fields.get("sv_ort");
            frame=fields.get("sv_inframe");
            supportedFrame=frame.contains("1") || frame.contains("2");
        }

        long reads() { return a.reads+b.reads; }

        String effect() {
            if (type.contains("Internal_dup")) return "ITD";
            if (frame.contains("1")) return "Fusion";
            if (frame.contains("2")) return "upTSS";
            if (a.feature.equals("coding")) return b.feature.equals("coding")?"Fusion":"CLoss";
            return b.feature.equals("coding")?"NLoss":"other";
        }

        private int evidence(Prior prior) {
            Interval range=prior.intervals.get(a.gene);
            if (type.equals("Internal_dup") && range!=null && range.contains(a.pos) && range.contains(b.pos))
                return 4;
            if (prior.pairs.contains(Pair.of(a.gene,b.gene))) return 4;
            boolean left=prior.partners.contains(a.gene),right=prior.partners.contains(b.gene);
            if (left && right && !type.contains("Internal")) return 3;
            if (right && orientation.equals(">")) return 2;
            return left || (right && orientation.equals("?")) ? 1 : 0;
        }

        private static double contribution(Side here,Side other,double halfLength,double minimum) {
            // The positive exponent for a low, nonzero ratio is intentional in this release.
            double weight=here.ratio==0?0:here.ratio>=minimum?1:Math.exp(minimum/here.ratio);
            double match=Math.exp(Math.min(0,(other.matches-halfLength)/2));
            return here.coverage*weight*match*(1-other.repeat);
        }

        void assess(Prior prior,int length,double minimum) throws IOException {
            medal=evidence(prior);
            score=(contribution(a,b,length/2.0,minimum)+contribution(b,a,length/2.0,minimum))/2;
            if (orientation.equals(">")) score*=2;
            if (supportedFrame) score*=2;
            boolean tandem=type.equals("Internal_dup");
            if (type.equals("read_through") || !supportedFrame && (type.equals("DEL") || tandem)) score*=0.1;
            if (tandem && !prior.intervals.containsKey(a.gene)) score*=0.1;
            if (a.chr.equals(b.chr) && !a.strand.equals(b.strand)) {
                long separation=Math.abs(a.pos-b.pos);
                if (separation<40000) score*=0.1;
                if (separation<10000) score*=0.1;
            }
            if (!Double.isFinite(score))
                throw new IOException("Nonfinite score at row "+row+". Check the positive low-ratio exponent");
            boolean reject=reads()<=2 || (a.repeat>0.7 && b.repeat>0.7) ||
                    (a.ratio<minimum && b.ratio<minimum) || score<1;
            initial=medal==4?"HQ":reject?"bad":type.equals("read_through")?"RT":"LQ";
            rating=initial;
        }
    }

    private record Bin(String chrA,String chrB,long left,long right) {}

    /** Only an earlier nonduplicate with strictly more reads can suppress a later row.
     * Search adjacent ten-base bins and retain the earliest match across bin boundaries. */
    private static int duplicate(Event e,Map<Bin,List<Event>> bins) {
        int prior=0;
        long x=e.a.pos/10, y=e.b.pos/10;
        for (long i=x-1;i<=x+1;i++) {
            for (long j=y-1;j<=y+1;j++) {
                var bin=new Bin(e.a.chr,e.b.chr,i,j);
                for (Event p:bins.getOrDefault(bin,List.of())) {
                    if (p.reads()>e.reads() && Math.abs(p.a.pos-e.a.pos)<10 && Math.abs(p.b.pos-e.b.pos)<10) {
                        if (prior==0 || prior>p.row) prior=p.row;
                        break;
                    }
                }
            }
        }
        if (prior==0)
            bins.computeIfAbsent(new Bin(e.a.chr,e.b.chr,x,y),k->new ArrayList<>()).add(e);
        return prior;
    }

    static List<Event> rank(List<Event> input,Prior prior,int length,double minimum) throws IOException {
        List<Event> retained=new ArrayList<>();
        Map<Bin,List<Event>> bins=new HashMap<>();
        for (Event e:input) {
            e.duplicateOf=duplicate(e,bins);
            if (e.duplicateOf!=0) continue;
            e.assess(prior,length,minimum);
            if (!e.initial.equals("bad")) retained.add(e);
        }
        // Both sorts must be stable. Initial HQ rows count toward the rank budget.
        Comparator<Event> order=Comparator.comparing((Event e)->e.rating)
                .thenComparing(Comparator.comparingDouble((Event e)->e.score).reversed());
        retained.sort(order);
        int count=0;
        for (Event e:retained) {
            if (e.initial.equals("RT")) continue;
            if (e.initial.equals("LQ")) {
                boolean strong=e.a.reads>2 && e.b.reads>2;
                if ((strong && count<=10) || (e.supportedFrame && (!strong || e.medal>1)))
                    e.rating="HQ";
            }
            count++;
        }
        retained.sort(order);
        for (int i=0;i<retained.size();i++) retained.get(i).rank=i+1;
        return retained;
    }
}
