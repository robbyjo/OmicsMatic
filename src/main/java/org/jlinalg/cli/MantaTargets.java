/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.OverlapDetector;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class MantaTargets {
    record Target(int ordinal,String chrom,int start,int end,String name) {}
    private final OverlapDetector<Target> index=new OverlapDetector<>(0,0);
    final Set<String> contigs=new LinkedHashSet<>();
    final int count;
    MantaTargets(Path path) throws IOException {
        int n=0;
        try (var in=FollowupSupport.textReader(path)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f=line.split("\t",-1);
                if (f.length<4 || f[0].isBlank() || f[3].isBlank()) throw new IOException("Expected a named BED4 interval: "+line);
                int start=Integer.parseInt(f[1]),end=Integer.parseInt(f[2]);
                if (start<0 || start>=end) throw new IOException("Invalid BED bounds in "+line);
                Target target=new Target(++n,f[0],start,end,f[3]);
                index.addLhs(target,new Interval(f[0],start+1,end));
                contigs.add(f[0]);
            }
        }
        if (n==0) throw new IOException("No named intervals in target BED");
        count=n;
    }
    Map<Target,String> matches(MantaVariant.End a,MantaVariant.End b,String type,boolean span,boolean ci) {
        Map<Target,String> result=new TreeMap<>(Comparator.comparingInt(Target::ordinal));
        int aStart=ci?a.low():a.pos(), aEnd=ci?a.high():a.pos();
        int bStart=ci?b.low():b.pos(), bEnd=ci?b.high():b.pos();
        for (Target t:index.getOverlaps(new Interval(a.chrom(),aStart,aEnd))) result.put(t,"end1");
        for (Target t:index.getOverlaps(new Interval(b.chrom(),bStart,bEnd)))
            result.merge(t,"end2",(left,right)->"both");
        if (span && a.chrom().equals(b.chrom()) && Set.of("DEL","DUP","INV").contains(type)) {
            var interval=new Interval(a.chrom(),Math.min(aStart,bStart),Math.max(aEnd,bEnd));
            for (Target t:index.getOverlaps(interval)) result.putIfAbsent(t,"span");
        }
        return result;
    }
}
