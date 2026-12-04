/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** RSeQC 3.0.1/4.0.0 transcript spans and disjoint BED12 annotation masks. */
public final class RseqcGeneModel {
    public static final List<String> FEATURES = List.of("CDS_Exons","5'UTR_Exons","3'UTR_Exons","Introns",
            "TSS_up_1kb","TSS_up_5kb","TSS_up_10kb","TES_down_1kb","TES_down_5kb","TES_down_10kb");
    private static final int[] FLANK = {1000,5000,10000};
    private record Span(long start, long end) {}
    private final Map<String, Spans[]> strands = new HashMap<>(), features = new HashMap<>();
    private final long[] bases = new long[FEATURES.size()];

    private static final class Spans {
        List<Span> values = new ArrayList<>();

        void add(long start, long end) {
            if (start < end) values.add(new Span(start,end));
        }

        void merge(boolean joinAdjacent) {
            values.sort(Comparator.comparingLong(Span::start).thenComparingLong(Span::end));
            List<Span> merged = new ArrayList<>();
            for (Span s : values) {
                int last = merged.size()-1;
                if (last < 0 || s.start > merged.get(last).end || (!joinAdjacent && s.start == merged.get(last).end))
                    merged.add(s);
                else if (s.end > merged.get(last).end)
                    merged.set(last,new Span(merged.get(last).start,s.end));
            }
            values = merged;
        }

        int firstEndingAfter(long start) {
            int low=0, high=values.size();
            while (low < high) {
                int mid=(low+high)>>>1;
                if (values.get(mid).end <= start) low=mid+1; else high=mid;
            }
            return low;
        }

        boolean overlaps(long start,long end) {
            int index=firstEndingAfter(start);
            return index<values.size() && values.get(index).start < end;
        }

        void subtract(Spans mask) {
            List<Span> remainder=new ArrayList<>();
            for (Span s : values) {
                long start=s.start;
                for (int j=mask.firstEndingAfter(start); j<mask.values.size(); j++) {
                    Span m=mask.values.get(j);
                    if (m.start>=s.end) break;
                    if (m.start>start) remainder.add(new Span(start,m.start));
                    start=Math.max(start,m.end);
                    if (start>=s.end) break;
                }
                if (start<s.end) remainder.add(new Span(start,s.end));
            }
            values=remainder;
        }
    }

    private static Spans[] groups(int n) {
        Spans[] sets=new Spans[n];
        Arrays.setAll(sets,i->new Spans());
        return sets;
    }

    /** BED6 is sufficient for strandness alone. Read distribution requires BED12. */
    public RseqcGeneModel(Path path, boolean distribution) throws IOException {
        try (BufferedReader in=Files.newBufferedReader(path)) {
            int lineNumber=0;
            for (String line; (line=in.readLine())!=null;) {
                lineNumber++;
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track") || line.startsWith("browser")) continue;
                try { add(line.trim().split("\\s+"),distribution); }
                catch (IllegalArgumentException error) { throw new IOException("Invalid BED annotation at line " + lineNumber + ": " + error.getMessage(),error); }
            }
        }
        if (strands.isEmpty()) throw new IOException("Gene annotation contains no transcripts");
        for (Spans[] pair : strands.values()) for (Spans side : pair) side.merge(false);
        // Subtract and measure features on the original chromosome names. Upstream
        // case-folds only its subsequent interval lookups.
        Map<String,Spans[]> originalNames=new HashMap<>(features);
        features.clear();
        for (var entry : originalNames.entrySet()) {
            Spans[] f=entry.getValue();
            for (Spans feature : f) feature.merge(true);
            f[1].subtract(f[0]);
            f[2].subtract(f[0]);
            for (int i=0; i<3; i++) f[3].subtract(f[i]);
            for (int flank=4; flank<f.length; flank++) for (int i=0; i<4; i++) f[flank].subtract(f[i]);
            Spans[] lookup=features.computeIfAbsent(entry.getKey().toUpperCase(Locale.ROOT),k->groups(FEATURES.size()));
            for (int i=0; i<f.length; i++) {
                for (Span s : f[i].values) bases[i]+=s.end-s.start;
                lookup[i].values.addAll(f[i].values);
            }
        }
        for (Spans[] lookup : features.values()) for (Spans spans : lookup) spans.merge(false);
    }

    private void add(String[] f, boolean distribution) {
        require(f.length >= (distribution ? 12 : 6),"expected " + (distribution ? "BED12" : "BED6 or BED12"));
        long start=Integer.parseInt(f[1]), end=Integer.parseInt(f[2]);
        require(start>=0 && end>start && (f[5].equals("+") || f[5].equals("-")),"invalid transcript coordinates or strand");
        int side=f[5].equals("+") ? 0 : 1;
        strands.computeIfAbsent(f[0],k->groups(2))[side].add(start,end);
        if (!distribution) return;
        long cdsStart=Integer.parseInt(f[6]), cdsEnd=Integer.parseInt(f[7]);
        int count=Integer.parseInt(f[9]);
        String[] lengths=f[10].split(","), offsets=f[11].split(",");
        require(start<=cdsStart && cdsStart<=cdsEnd && cdsEnd<=end && count>0 && lengths.length==count && offsets.length==count,
                "invalid coding boundaries or block count");
        Spans[] fs=features.computeIfAbsent(f[0],k->groups(FEATURES.size()));
        long previous=start;
        for (int i=0; i<count; i++) {
            long a=start+Integer.parseInt(offsets[i]), b=a+Integer.parseInt(lengths[i]);
            require(a>=previous && a<b && b<=end,"invalid exon position");
            fs[0].add(Math.max(a,cdsStart),Math.min(b,cdsEnd));
            fs[1+side].add(a,Math.min(b,cdsStart));
            fs[2-side].add(Math.max(a,cdsEnd),b);
            if (i>0) fs[3].add(previous,a);
            previous=b;
        }
        for (int i=0; i<FLANK.length; i++) {
            fs[4+i+3*side].add(Math.max(0,start-FLANK[i]),start);
            fs[7+i-3*side].add(end,end+FLANK[i]);
        }
    }

    private static void require(boolean value,String message) {
        if (!value) throw new IllegalArgumentException(message);
    }

    public int strands(String chrom,long start,long end) {
        Spans[] pair=strands.get(chrom);
        if (pair==null) return 0;
        return (pair[0].overlaps(start,end)?1:0) | (pair[1].overlaps(start,end)?2:0);
    }

    public long bases(int feature) { return bases[feature]; }

    /** bx's find(mid,mid) excludes both boundary coordinates. Flank categories are cumulative. */
    public boolean assign(String chromosome,long mid,long[] counts) {
        Spans[] f=features.get(chromosome.toUpperCase(Locale.ROOT));
        if (f==null) return false;
        if (f[0].overlaps(mid,mid)) { counts[0]++; return true; }
        boolean five=f[1].overlaps(mid,mid), three=f[2].overlaps(mid,mid);
        if (five || three) {
            if (five==three) return false;
            counts[five ? 1 : 2]++;
            return true;
        }
        if (f[3].overlaps(mid,mid)) { counts[3]++; return true; }
        boolean up=f[6].overlaps(mid,mid), down=f[9].overlaps(mid,mid);
        if (up==down) return false;
        int first=up ? 4 : 7;
        for (int i=first; i<first+3; i++) {
            if (f[i].overlaps(mid,mid)) {
                for (int j=i; j<first+3; j++) counts[j]++;
                return true;
            }
        }
        return false;
    }
}
