/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

final class SnapAtacBins {
    private SnapAtacBins() {}
    record Input(List<SnapAtacLinks.Range> features,List<String> cells,SnapAtacMatrix matrix) {}
    static Input input(Map<String,String> opts) throws IOException {
        var features=SnapAtacLinks.features(Path.of(FollowupSupport.required(opts,"features")));
        var cells=SnapAtacMatrix.cells(Path.of(FollowupSupport.required(opts,"cells")));
        var matrix=SnapAtacMatrix.read(Path.of(FollowupSupport.required(opts,"matrix")),features.size(),cells.size());
        return new Input(features,cells,matrix);
    }
    private record Span(int start,int end) {}
    private static Map<String,List<Span>> blacklist(Path file,boolean bed) throws IOException {
        Map<String,List<Span>> intervals=new HashMap<>();
        try(var in=FollowupSupport.textReader(file)) {
            for(String line;(line=in.readLine())!=null;) {
                if(line.isBlank()||line.startsWith("#"))continue;
                String[] v=line.split("\t",-1);if(v.length<3)throw new IOException("Blacklist needs chromosome, start and end.");
                int first=Integer.parseInt(v[1]),last=Integer.parseInt(v[2]);
                if(first<0 || (bed?first>=last:first>last))throw new IOException("Invalid blacklist interval: "+line);
                intervals.computeIfAbsent(v[0],k->new ArrayList<>()).add(new Span(bed?Math.addExact(first,1):first,last));
            }
        }
        for(var e:intervals.entrySet()) {
            e.getValue().sort(Comparator.comparingInt(Span::start)); List<Span> merged=new ArrayList<>();
            for(Span s:e.getValue()) {
                if(!merged.isEmpty() && s.start<=merged.get(merged.size()-1).end) {
                    Span prev=merged.remove(merged.size()-1);merged.add(new Span(prev.start,Math.max(prev.end,s.end)));
                } else merged.add(s);
            }
            e.setValue(merged);
        }
        return intervals;
    }
    private static boolean overlaps(List<Span> spans,SnapAtacLinks.Range f) {
        if(spans==null)return false;
        int lo=0,hi=spans.size();
        while(lo<hi) {int mid=(lo+hi)>>>1;if(spans.get(mid).end<f.start())lo=mid+1;else hi=mid;}
        return lo<spans.size() && spans.get(lo).start<=f.end();
    }
    static void binarize(Map<String,String> opts,Path out) throws IOException {
        Input data=input(opts);SnapAtacMatrix m=data.matrix;
        boolean binary=FollowupSupport.bool(opts,"already-binary",false);
        double outlier=FollowupSupport.number(opts,"outlier-filter",0.001);
        if(outlier<0 || outlier>1 || binary && opts.containsKey("outlier-filter"))throw new IOException("Use an outlier probability in [0,1] for a count matrix.");
        double max=Arrays.stream(m.values).max().orElse(0),cutoff=1;
        if(binary && Arrays.stream(m.values).anyMatch(x->x!=0 && x!=1))throw new IOException("Declared binary matrix contains a different value.");
        if(!binary) {
            if(max==1)throw new IOException("Original makeBinary rejects a matrix whose maximum is 1. Set --already-binary true for an already binary matrix.");
            double[] sorted=m.values.clone();Arrays.sort(sorted);
            if(sorted.length==0)Files.writeString(out.resolve("bin-warning.txt"),"The source matrix contains no stored entries. Its original outlier quantile is undefined.\n");
            cutoff=sorted.length==0?Double.NaN:Math.max(1,SnapAtacMatrix.quantile(sorted,1-outlier));
        }
        String frame=opts.getOrDefault("blacklist-coordinates","source-closed");
        if(!Set.of("source-closed","bed").contains(frame) || opts.containsKey("blacklist-coordinates") && !opts.containsKey("blacklist"))
            throw new IOException("--blacklist-coordinates requires a blacklist and accepts source-closed or bed.");
        var blacklist=opts.containsKey("blacklist")?blacklist(Path.of(opts.get("blacklist")),frame.equals("bed")):Map.<String,List<Span>>of();
        Pattern exclude=opts.containsKey("exclude-chromosome")?Pattern.compile(opts.get("exclude-chromosome")):null;
        int[] coverage=new int[m.features],cellDepth=new int[m.cells],featureId=new int[m.features],cellId=new int[m.cells];
        String[] reason=new String[m.features];double[] positive=new double[m.features];int nPositive=0;long removedOutliers=0;
        for(int i=0;i<m.features;i++) {
            var f=data.features.get(i);
            if(overlaps(blacklist.get(f.chromosome()),f))reason[i]="blacklist";
            else if(exclude!=null && exclude.matcher(f.chromosome()).find())reason[i]="excluded_chromosome";
            for(int j=m.offsets[i];j<m.offsets[i+1];j++) {
                if(m.values[j]>cutoff) {m.values[j]=0;removedOutliers++;}
                if(m.values[j]>0) {m.values[j]=1;coverage[i]++;}
            }
            if(reason[i]==null && coverage[i]>0)positive[nPositive++]=Math.log10(1d+coverage[i]);
        }
        boolean filter=opts.containsKey("coverage-quantile");
        double binCutoff=Double.NaN;
        if(filter) {positive=Arrays.copyOf(positive,nPositive);Arrays.sort(positive);binCutoff=SnapAtacMatrix.quantile(positive,FollowupSupport.number(opts,"coverage-quantile",0.95));}
        int nf=0;
        try(var audit=Files.newBufferedWriter(out.resolve("bin-coverage.tsv"));var features=Files.newBufferedWriter(out.resolve("features.tsv"))) {
            audit.write("feature\tpositive_cells\tstatus\n");features.write("feature\tchromosome\tstart\tend\tstrand\n");
            for(int i=0;i<m.features;i++) {
                var f=data.features.get(i);
                if(reason[i]==null && filter && (coverage[i]==0 || Math.log10(1d+coverage[i])>binCutoff))reason[i]=coverage[i]==0?"zero_coverage":"high_coverage";
                if(reason[i]==null) {
                    featureId[i]=++nf;
                    FollowupSupport.row(features,new String[]{f.name(),f.chromosome(),Integer.toString(f.start()),Integer.toString(f.end()),f.strand()});
                    for(int j=m.offsets[i];j<m.offsets[i+1];j++)if(m.values[j]>0)cellDepth[m.indices[j]]++;
                }
                FollowupSupport.row(audit,new String[]{f.name(),Integer.toString(coverage[i]),reason[i]==null?"retained":reason[i]});
            }
        }
        int minimum=opts.containsKey("min-cell-bins")?FollowupSupport.integer(opts,"min-cell-bins",0,0,Integer.MAX_VALUE):-1,nc=0;
        try(var cells=Files.newBufferedWriter(out.resolve("cells.tsv"));var audit=Files.newBufferedWriter(out.resolve("cell-coverage.tsv"))) {
            cells.write("cell\n");audit.write("cell\tpositive_retained_bins\tretained\n");
            for(int i=0;i<m.cells;i++) {
                boolean keep=cellDepth[i]>minimum;
                if(keep){cellId[i]=++nc;cells.write(data.cells.get(i)+"\n");}
                FollowupSupport.row(audit,new String[]{data.cells.get(i),Integer.toString(cellDepth[i]),Boolean.toString(keep)});
            }
        }
        if(nf==0||nc==0)throw new IOException("Bin or cell filters eliminated the entire matrix.");
        long nnz=0;
        for(int i=0;i<m.features;i++)if(featureId[i]>0)
            for(int j=m.offsets[i];j<m.offsets[i+1];j++)if(cellId[m.indices[j]]>0)nnz++;
        try(var matrix=Files.newBufferedWriter(out.resolve("matrix.mtx"))){
            matrix.write("%%MatrixMarket matrix coordinate integer general\n"+nf+" "+nc+" "+nnz+"\n");
            for(int i=0;i<m.features;i++)if(featureId[i]>0)
                for(int j=m.offsets[i];j<m.offsets[i+1];j++)if(cellId[m.indices[j]]>0)
                    matrix.write(featureId[i]+" "+cellId[m.indices[j]]+" "+(int)m.values[j]+"\n");
        }
        Files.writeString(out.resolve("bin-summary.tsv"),"input_features\tinput_cells\tstored_counts\tcount_cutoff\toutliers_zeroed\tlog10_coverage_cutoff\tretained_features\tretained_cells\tstored_entries\n"+
                m.features+"\t"+m.cells+"\t"+m.values.length+"\t"+cutoff+"\t"+removedOutliers+"\t"+(filter?Double.toString(binCutoff):"")+"\t"+nf+"\t"+nc+"\t"+nnz+"\n");
    }
    private static int[] selection(List<String> ids,String file) throws IOException {
        if(file==null)return java.util.stream.IntStream.range(0,ids.size()).toArray();
        List<String> subset=SnapAtacMatrix.cells(Path.of(file));Map<String,Integer> index=new HashMap<>();
        for(int i=0;i<ids.size();i++)index.put(ids.get(i),i);
        int[] selection=new int[subset.size()];
        for(int i=0;i<selection.length;i++) {
            Integer id=index.get(subset.get(i));if(id==null)throw new IOException("Unknown selected cell "+subset.get(i));
            selection[i]=id;
        }
        return selection;
    }
    static void jaccard(Map<String,String> opts,Path out) throws IOException {
        Input data=input(opts);SnapAtacMatrix m=data.matrix;
        int[] query=selection(data.cells,opts.get("query-cells")),reference=selection(data.cells,opts.get("reference-cells"));
        int[] depth=new int[m.cells];int positives=0;
        for(int i=0;i<m.values.length;i++) {
            if(m.values[i]==1){depth[m.indices[i]]++;positives++;}
            else if(m.values[i]!=0)throw new IOException("Jaccard requires a binary input. Run snapatac binarize first.");
        }
        int[] offsets=new int[m.cells+1],refIndex=new int[m.cells];
        Arrays.fill(refIndex,-1);
        for(int j=0;j<reference.length;j++)refIndex[reference[j]]=j;
        for(int i=0;i<m.cells;i++)offsets[i+1]=offsets[i]+depth[i];
        int[] cursor=offsets.clone(),indices=new int[positives];
        for(int f=0;f<m.features;f++)for(int k=m.offsets[f];k<m.offsets[f+1];k++)if(m.values[k]>0)indices[cursor[m.indices[k]]++]=f;
        long undefined=0;
        try(var matrix=Files.newBufferedWriter(out.resolve("jaccard.tsv"));var cov=Files.newBufferedWriter(out.resolve("coverage.tsv"))) {
            matrix.write("cell");for(int r:reference)matrix.write("\t"+data.cells.get(r));matrix.write("\n");
            cov.write("axis\tcell\tpositive_bins\ttotal_bins\tp\n");
            for(String axis:List.of("query","reference"))for(int r:axis.equals("query")?query:reference)
                cov.write(axis+"\t"+data.cells.get(r)+"\t"+depth[r]+"\t"+m.features+"\t"+(depth[r]/(double)m.features)+"\n");
            int[] shared=new int[reference.length];
            for(int q:query) {
                Arrays.fill(shared,0);
                for(int j=offsets[q];j<offsets[q+1];j++) {
                    int f=indices[j];
                    for(int k=m.offsets[f];k<m.offsets[f+1];k++)if(m.values[k]>0 && refIndex[m.indices[k]]>=0)shared[refIndex[m.indices[k]]]++;
                }
                matrix.write(data.cells.get(q));
                for(int j=0;j<reference.length;j++) {
                    long union=(long)depth[q]+depth[reference[j]]-shared[j]; if(union==0)undefined++;
                    matrix.write("\t"+(union==0?"NaN":Double.toString(shared[j]/(double)union)));
                }
                matrix.write("\n");
            }
        }
        if(undefined>0)Files.writeString(out.resolve("jaccard-warning.txt"),undefined+" pairs have no accessible bin in either cell. Their 0/0 Jaccard values are NaN. Remove empty cells before running diffusion maps.\n");
    }
}
