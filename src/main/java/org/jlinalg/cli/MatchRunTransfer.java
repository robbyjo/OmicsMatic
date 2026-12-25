/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.jlinalg.cli.MatchRunAlignment.Point;

/** Conservative transfers from measured, directly labelled features only. */
final class MatchRunTransfer {
    private MatchRunTransfer() {}

    record Label(String protein,String feature,int charge) {}
    record Row(String id,String sample,Point point,double intensity,Label label) {}
    record Decision(String status,int donor,int sources,int labels,double ppm,double minutes) {}
    private record Key(String run,Label label) {}
    private record Pool(int component,String set,int charge,int fraction) {}

    private static int lowerBound(List<Integer> donors,List<Row> rows,double lo) {
        int l=0,r=donors.size();
        while (l<r) {
            int mid=(l+r)>>>1;
            if (rows.get(donors.get(mid)).point.mass()<lo) l=mid+1;
            else r=mid;
        }
        return l;
    }

    static Decision[] match(List<Row> rows,MatchRunAlignment.Result aligned,double ppm,double window)
            throws IOException {
        var index=new HashMap<Pool,List<Integer>>();
        var present=new HashSet<Key>();
        int[] component=aligned.component();
        double[] time=aligned.aligned();
        Decision[] result=new Decision[rows.size()];
        for (int i=0;i<rows.size();i++) {
            Row row=rows.get(i);
            if (row.label==null) continue;
            var p=row.point;
            present.add(new Key(p.run(),row.label));
            var pool=new Pool(component[i],p.set(),p.charge(),p.fraction());
            index.computeIfAbsent(pool,k->new ArrayList<>()).add(i);
            result[i]=new Decision("DIRECT",-1,0,0,0,0);
        }
        for (var donors:index.values())
            donors.sort(Comparator.comparingDouble((Integer i)->rows.get(i).point.mass()).thenComparing(i->rows.get(i).id));
        long comparisons=0;
        Map<Key,Integer> requested=new HashMap<>();
        // Keep endpoints slightly wider than the exact ppm test.
        double factor=Math.nextUp(1+ppm*1e-6);
        for (int i=0;i<rows.size();i++) {
            if (result[i]!=null) continue;
            Point p=rows.get(i).point;
            double lo=Math.nextDown(p.mass()/factor), hi=Math.nextUp(p.mass()*factor);
            int best=-1, count=0;
            double bestScore=Double.POSITIVE_INFINITY, error=0, delta=0;
            var labels=new HashSet<Label>();
            for (int offset=-1;offset<=1;offset++) {
                var pool=new Pool(component[i],p.set(),p.charge(),p.fraction()+offset);
                List<Integer> donors=index.get(pool);
                if (donors==null) continue;
                for (int k=lowerBound(donors,rows,lo);k<donors.size();k++) {
                    int j=donors.get(k);
                    Row source=rows.get(j);
                    Point q=source.point;
                    if (q.mass()>hi) break;
                    if (++comparisons>50_000_000L)
                        throw new IOException("Too many mass candidates. Check mass units, set boundaries and --ppm");
                    if (p.run().equals(q.run())) continue;
                    double e=(p.mass()-q.mass())/Math.min(p.mass(),q.mass())*1e6;
                    double dt=time[i]-time[j];
                    if (Math.abs(e)>ppm || Math.abs(dt)>=window) continue;
                    count++;
                    labels.add(source.label);
                    double score=Math.hypot(e/ppm,dt/window);
                    if (best<0 || score<bestScore || score==bestScore && source.id.compareTo(rows.get(best).id)<0) {
                        best=j;
                        bestScore=score;
                        error=e;
                        delta=dt;
                    }
                }
            }
            String status;
            if (best<0) status="NO_MATCH";
            else if (labels.size()>1) status="AMBIGUOUS";
            else {
                var key=new Key(p.run(),rows.get(best).label);
                if (present.contains(key)) status="PRESENT";
                else {
                    status="TRANSFER";
                    requested.merge(key,1,Integer::sum);
                }
            }
            result[i]=new Decision(status,best,count,labels.size(),error,delta);
        }
        // A second pass makes the outcome independent of input order. Never use an
        // accepted target as a donor. Withhold all collisions instead of picking a peak.
        for (int i=0;i<rows.size();i++) {
            Decision d=result[i];
            if (!d.status.equals("TRANSFER")) continue;
            var key=new Key(rows.get(i).point.run(),rows.get(d.donor).label);
            if (requested.get(key)>1)
                result[i]=new Decision("COMPETING",d.donor,d.sources,d.labels,d.ppm,d.minutes);
        }
        return result;
    }
}
