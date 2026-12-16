/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class BedopsMap {
    private static final Set<String> SCORES = Set.of("mean","wmean","sum","min","max","median");
    private static final Set<String> OTHER = Set.of("echo","echo-map-id","count","indicator","bases","bases-uniq","bases-uniq-f");
    private BedopsMap() {}

    static void map(Path work,Map<String,String> o,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path refFile=Path.of(FollowupSupport.required(o,"reference")), mapFile=Path.of(FollowupSupport.required(o,"map"));
        List<String> ops=Arrays.asList(FollowupSupport.required(o,"operations").split(",",-1));
        for (String op:ops)
            if (!SCORES.contains(op) && !OTHER.contains(op)) throw new IOException("Unsupported operation '"+op+"'. See bedops bedmap --help");
        boolean scores=ops.stream().anyMatch(SCORES::contains), ids=ops.contains("echo-map-id"), medians=ops.contains("median");
        if (o.containsKey("range") && o.containsKey("bp-ovr")) throw new IOException("Choose either --range or --bp-ovr");
        int range=FollowupSupport.integer(o,"range",0,0,Integer.MAX_VALUE);
        int minimum=FollowupSupport.integer(o,"bp-ovr",1,1,Integer.MAX_VALUE);
        int precision=FollowupSupport.integer(o,"precision",6,0,18);
        boolean skip=FollowupSupport.bool(o,"skip-unmapped",false);
        String delim=o.getOrDefault("delimiter","|");
        if (delim.equals("tab") || delim.equals("\\t")) delim="\t";
        if (delim.isEmpty() || delim.contains("\n") || delim.contains("\r")) throw new IOException("Use a nonempty, single-line --delimiter");
        var format=BedopsCli.fixedFormat(precision);
        manifest.put("reference_sha256",FollowupSupport.hash(refFile));
        manifest.put("map_sha256",FollowupSupport.hash(mapFile));
        long referenceCount=0,unmapped=0,emitted=0;
        var active=new ArrayList<Entry>();
        var rolling=new RunningSum();
        boolean needSum=ops.contains("sum") || ops.contains("mean");
        try (var refs=new BedopsRecords.Reader(refFile); var maps=new BedopsRecords.Reader(mapFile);
             var out=Files.newBufferedWriter(work.resolve("mapped.tsv"))) {
            BedopsRecords.Row pending=maps.next(), ref;
            while ((ref=refs.next())!=null) {
                referenceCount++;
                long left=Math.max(0,ref.start()-range);
                long right=ref.end()>Long.MAX_VALUE-range ? Long.MAX_VALUE : ref.end()+range;
                String chromosome=ref.chrom();
                active.removeIf(m->!m.row.chrom().equals(chromosome) || m.row.end()<=left);
                while (pending!=null) {
                    int order=BedopsRecords.compareText(pending.chrom(),0,chromosome,0);
                    if (order>0 || (order==0 && pending.start()>=right)) break;
                    if (order==0 && pending.end()>left) active.add(Entry.read(pending,scores,ids));
                    pending=maps.next();
                }
                var stats=new Summary(ids,medians,ref.end()-ref.start());
                for (Entry entry:active) {
                    var row=entry.row;
                    if (row.start()>=right) break;
                    long start=Math.max(ref.start(),row.start()), end=Math.min(ref.end(),row.end());
                    long overlap=Math.max(0,end-start);
                    if (range==0 && overlap<minimum) continue;
                    stats.add(entry,start,end,overlap);
                    if (needSum) rolling.select(entry,referenceCount);
                }
                if (needSum) stats.sum=rolling.finish(referenceCount);
                if (stats.count==0) { unmapped++; if (skip) continue; }
                for (int i=0;i<ops.size();i++) {
                    if (i>0) out.write(delim);
                    out.write(stats.value(ops.get(i),ref,format));
                }
                out.write('\n');
                emitted++;
            }
            while (pending!=null) pending=maps.next(); // Also validate the unused tail of the sorted map.
        }
        manifest.put("reference_rows",referenceCount); manifest.put("unmapped_reference_rows",unmapped);
        manifest.put("output_rows",emitted); manifest.put("operations",ops);
        if (referenceCount==0) warnings.add("The reference BED contained no records. Check the input.");
        else if (unmapped==referenceCount) warnings.add("No reference rows matched the map. Check chromosome labels, genome build and overlap settings.");
    }

    /** The sorted sweep removes all departing records before adding newly selected records. */
    private static final class RunningSum {
        private ArrayList<Entry> previous=new ArrayList<>(), current=new ArrayList<>();
        private double sum;

        void select(Entry entry,long index) {
            entry.selectedAt=index;
            current.add(entry);
        }
        double finish(long index) {
            for (Entry old:previous) {
                if (old.selectedAt!=index) {
                    sum-=old.score;
                    old.inSum=false;
                }
            }
            for (Entry entry:current) {
                if (!entry.inSum) {
                    sum+=entry.score;
                    entry.inSum=true;
                }
            }
            previous.clear();
            var empty=previous;
            previous=current;
            current=empty;
            return sum;
        }
    }

    private static final class Entry {
        final BedopsRecords.Row row;
        final String id;
        final double score;
        long selectedAt;
        boolean inSum;

        Entry(BedopsRecords.Row row,String id,double score) {
            this.row=row; this.id=id; this.score=score;
        }
        static Entry read(BedopsRecords.Row row,boolean scores,boolean ids) throws IOException {
            String id="", line=row.text();
            double score=0;
            if (ids || scores) {
                int start=row.suffix()+1;
                if (start>=line.length()) throw new IOException("Map ID operations and score summaries require a fourth BED column at " + line);
                int tab=line.indexOf('\t',start);
                if (ids) id=line.substring(start,tab<0 ? line.length() : tab);
                if (scores) {
                    if (tab<0) throw new IOException("Score summaries require a numeric fifth BED column at " + line);
                    int end=line.indexOf('\t',tab+1);
                    try { score=Double.parseDouble(line.substring(tab+1,end<0 ? line.length() : end)); }
                    catch (NumberFormatException ex) { throw new IOException("Invalid fifth-column BED score at "+line,ex); }
                    if (!Double.isFinite(score)) throw new IOException("Nonfinite map score at "+line);
                }
            }
            return new Entry(row,id,score);
        }
    }

    private static final class Summary {
        final ArrayList<Double> values;
        final StringBuilder ids;
        final long width;
        int count;
        long bases,unique,lastEnd;
        double sum,weighted,weightSum,minimum=Double.POSITIVE_INFINITY,maximum=Double.NEGATIVE_INFINITY;
        Summary(boolean wantIds,boolean median,long width) {
            this.width=width;
            values=median ? new ArrayList<>() : null;
            ids=wantIds ? new StringBuilder() : null;
        }
        void add(Entry entry,long start,long end,long overlap) {
            if (ids!=null) { if (count>0) ids.append(';'); ids.append(entry.id); }
            count++;
            if (values!=null) values.add(entry.score);
            minimum=Math.min(minimum,entry.score); maximum=Math.max(maximum,entry.score);
            bases=Math.addExact(bases,overlap);
            double fraction=(double)overlap/width;
            weighted+=fraction*entry.score;
            weightSum+=fraction;
            if (overlap>0) {
                unique+=Math.max(0,end-Math.max(start,lastEnd));
                lastEnd=Math.max(lastEnd,end);
            }
        }
        String value(String op,BedopsRecords.Row ref,DecimalFormat format) {
            return switch (op) {
                case "echo" -> ref.text();
                case "echo-map-id" -> ids.toString();
                case "count" -> Integer.toString(count);
                case "indicator" -> count>0 ? "1" : "0";
                case "bases" -> Long.toString(bases);
                case "bases-uniq" -> Long.toString(unique);
                case "bases-uniq-f" -> format.format((double)unique/(ref.end()-ref.start()));
                default -> count==0 ? "NAN" : statistic(op,format);
            };
        }
        private String statistic(String op,DecimalFormat format) {
            if (op.equals("wmean") && bases==0) return "-nan";
            double x=switch (op) {
                case "sum" -> sum;
                case "mean" -> sum/count;
                case "wmean" -> weighted/weightSum;
                case "min" -> minimum;
                case "max" -> maximum;
                case "median" -> {
                    values.sort(null);
                    int mid=count/2;
                    yield count%2==0 ? (values.get(mid-1)+values.get(mid))/2 : values.get(mid);
                }
                default -> throw new IllegalArgumentException("Unknown statistic "+op);
            };
            return format.format(x);
        }
    }
}
