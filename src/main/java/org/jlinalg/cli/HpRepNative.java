/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.DataInputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Chromosome-wise HPRep similarity between normalized PLAC-seq or HiChIP samples. */
final class HpRepNative {
    static final String HELP = "score --samples SAMPLES.tsv --resolution BP --range BP --chromosomes N "
            + "[--include-chromosomes chr1,chr21] (--smooth H | --tune-first SAMPLE --tune-second SAMPLE --seed INT) --out NEW_DIR";
    private static final Set<Integer> RESOLUTIONS = Set.of(5000,10000,20000,25000,40000,50000,80000,100000);
    private HpRepNative() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        var args = Arrays.stream(raw).filter(v -> !Set.of("--no-config","--no-log").contains(v)).toArray(String[]::new);
        if (args.length==0 || Arrays.stream(args).anyMatch(v -> Set.of("help","--help","-h").contains(v))) {
            out.println("hprep " + HELP);
            out.println("The manifest has sample, normalized and anchors columns. Supply an upstream normalized contact "
                    + "file and matching anchor list for every sample. Paths may be relative to the manifest.");
            return 0;
        }
        if (!args[0].equals("score")) { err.println("FAIL2. See hprep score --help."); return 2; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("samples","resolution","range","chromosomes","smooth","tune-first","tune-second","seed","out","include-chromosomes"));
            return VariantScoreAnalysis.execute("HPRep","score",options,out,err,
                    (work,manifest,warnings) -> analyze(work,options,manifest,warnings));
        } catch (RuntimeException ex) { err.println("FAIL2. " + ex.getMessage() + ". See hprep score --help."); return 2; }
    }

    private static void analyze(Path work, Map<String,String> options, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        int resolution = Integer.parseInt(FollowupSupport.required(options,"resolution"));
        int range = Integer.parseInt(FollowupSupport.required(options,"range"));
        int count = Integer.parseInt(FollowupSupport.required(options,"chromosomes"));
        if (!RESOLUTIONS.contains(resolution)) throw new IOException("Use an HPRep bin resolution: " + RESOLUTIONS);
        if (range<=0 || range%resolution!=0) throw new IOException("Supply a positive range divisible by the resolution");
        if (count<1) throw new IOException("Supply a positive autosome count");
        int half = range/resolution;
        boolean tune = options.containsKey("tune-first") || options.containsKey("tune-second") || options.containsKey("seed");
        if (tune == options.containsKey("smooth"))
            throw new IOException("Choose either --smooth H or all of --tune-first, --tune-second and --seed");
        Path sampleManifest = Path.of(FollowupSupport.required(options,"samples"));
        var samples = HpRepInputs.samples(sampleManifest);
        int first = -1, second = -1, seed = 0, h = 0;
        if (tune) {
            first = sampleIndex(samples,FollowupSupport.required(options,"tune-first"));
            second = sampleIndex(samples,FollowupSupport.required(options,"tune-second"));
            seed = Integer.parseInt(FollowupSupport.required(options,"seed"));
        } else {
            h = Integer.parseInt(options.get("smooth"));
            if (h<0) throw new IOException("Supply a nonnegative smoothing half-width in bins");
        }
        var chromosomes = chromosomes(count,options.get("include-chromosomes"));
        String[] names = chromosomes.keySet().toArray(String[]::new);
        if (tune && !chromosomes.containsKey("chr1"))
            throw new IOException("Include chr1 when tuning, or supply the previously selected smoothing width with --smooth");
        int[][] anchors = HpRepInputs.anchors(samples,chromosomes);
        for (int chr=0; chr<anchors.length; chr++) if (anchors[chr].length==0)
            throw new IOException("No union anchor rows for " + names[chr]
                    + ". Supply anchor lists for every requested autosome or correct --chromosomes");
        var sampleHashes = new ArrayList<Map<String,String>>();
        Path cache = Files.createDirectory(work.resolve("contact-cache"));
        try {
            for (int i=0; i<samples.size(); i++) {
                var s = samples.get(i);
                HpRepInputs.partition(s,cache.resolve(String.valueOf(i)),chromosomes);
                sampleHashes.add(Map.of("sample",s.name(),"normalized_sha256",FollowupSupport.hash(s.counts()),
                        "anchors_sha256",FollowupSupport.hash(s.anchors())));
            }
            if (tune) {
                if (anchors[0].length<2) throw new IOException("Original tuning requires at least two chr1 anchor rows");
                var a = HpRepInputs.matrix(partition(cache,first,0),anchors[0],resolution,half).values();
                var b = HpRepInputs.matrix(partition(cache,second,0),anchors[0],resolution,half).values();
                var result = HpRepTuning.select(a,b,seed);
                h = result.h();
                result.write(work.resolve("tuning.tsv"));
            }
            writeScores(work,cache,samples,anchors,names,resolution,half,h,warnings);
        } finally { FollowupSupport.removeTree(cache); }
        manifest.put("sample_manifest_sha256",FollowupSupport.hash(sampleManifest));
        manifest.put("sample_inputs",sampleHashes);
        manifest.put("resolution_bp",resolution);
        manifest.put("range_bp",range);
        manifest.put("chromosomes_in_output_order",List.of(names));
        manifest.put("smooth_half_width_bins",h);
        manifest.put("smoothing_selection",tune ? "chr1 tuning" : "caller supplied");
        if (tune) {
            manifest.put("tuning_seed",seed);
            manifest.put("tune_first",samples.get(first).name());
            manifest.put("tune_second",samples.get(second).name());
        }
    }

    private static Map<String,Integer> chromosomes(int count, String include) throws IOException {
        var result=new LinkedHashMap<String,Integer>();
        if (include==null) {
            for (int i=1; i<=count; i++) result.put("chr"+i,i-1);
            return result;
        }
        var selected=new java.util.TreeSet<Integer>();
        for (String name:include.split(",",-1)) {
            if (!name.matches("chr[1-9][0-9]*")) throw new IOException("Invalid autosome " + name
                    + " in --include-chromosomes; use names such as chr1,chr21");
            int index=Integer.parseInt(name.substring(3));
            if (index>count || !selected.add(index))
                throw new IOException("Duplicate autosome or number above --chromosomes in --include-chromosomes: " + name);
        }
        for (int index:selected) result.put("chr"+index,result.size());
        return result;
    }

    private static Path partition(Path cache, int s, int chr) {
        return cache.resolve(Integer.toString(s)).resolve(Integer.toString(chr));
    }

    private static int sampleIndex(List<HpRepInputs.Sample> samples, String name) throws IOException {
        for (int i=0; i<samples.size(); i++) if (samples.get(i).name().equals(name)) return i;
        throw new IOException("Unknown tuning sample " + name + "; use an identifier from the sample manifest");
    }

    private static void writeScores(Path work, Path cache, List<HpRepInputs.Sample> samples, int[][] anchors,
                                    String[] names, int resolution, int half, int h, List<String> warnings) throws IOException {
        int pairCount = Math.toIntExact((long)samples.size()*(samples.size()-1)/2);
        var pairs = new int[pairCount][2];
        int next=0;
        for (int a=0; a<samples.size(); a++) for (int b=a+1; b<samples.size(); b++) pairs[next++]=new int[]{a,b};
        var wide = new double[pairCount][anchors.length];
        int empty=0;
        try (var output=VariantScoreAnalysis.output(work,"scores.tsv","sample1","sample2","chromosome","scc",
                "anchor_rows","informative_strata","retained_entries");
             var strata=VariantScoreAnalysis.output(work,"strata.tsv","sample1","sample2","chromosome","distance_bp",
                     "retained_entries","pearson","weight_before_normalization")) {
            for (int chr=0; chr<anchors.length; chr++) {
                if (h>0 && anchors[chr].length==1)
                    throw new IOException("Original row smoothing requires at least two anchor rows on " + names[chr]
                            + "; supply the complete anchor lists or use --smooth 0");
                Path smoothed=Files.createDirectory(cache.resolve("matrix-"+chr));
                long repeated=0;
                for (int s=0; s<samples.size(); s++) {
                    var matrix=HpRepInputs.matrix(partition(cache,s,chr),anchors[chr],resolution,half);
                    repeated+=matrix.repeatedAssignments();
                    double[] rowOutput=new double[2*half];
                    try (var stream=HpRepInputs.out(smoothed.resolve(Integer.toString(s)))) {
                        for (var row:matrix.values()) {
                            smoothRow(row,h,rowOutput);
                            for (double value:rowOutput) stream.writeDouble(value);
                        }
                    }
                }
                if (repeated>0) warnings.add(names[chr] + " had " + repeated + " repeated contact assignments. "
                        + "HPRep gives priority to the first input row with the anchor in Bin1, then the first in Bin2.");
                var results=compareFiles(smoothed,samples.size(),pairs,anchors[chr].length,half);
                for (int p=0; p<pairs.length; p++) {
                    Summary summary=summarize(results[p]);
                    wide[p][chr]=summary.score;
                    if (summary.informative==0) empty++;
                    String a=samples.get(pairs[p][0]).name(), b=samples.get(pairs[p][1]).name(), chromosome=names[chr];
                    output.printRecord(a,b,chromosome,summary.score,anchors[chr].length,summary.informative,summary.retained);
                    for (int k=0; k<half; k++) {
                        Moment m=results[p][k];
                        strata.printRecord(a,b,chromosome,(long)(k+1)*resolution,m.n,
                                formatted(m.pearson()),formatted(m.weight()));
                    }
                }
                FollowupSupport.removeTree(smoothed);
            }
        }
        if (empty>0) warnings.add(empty + " sample-pair/chromosome results have no informative strata. "
                + "HPRep returns zero for these results. Consult retained_entries and strata.tsv before interpreting them.");
        try (var output=new VariantScoreAnalysis.TableWriter(Files.newBufferedWriter(work.resolve("results.tsv")))) {
            for (int p=0; p<pairs.length; p++) {
                Object[] row=new Object[anchors.length+2];
                row[0]=samples.get(pairs[p][0]).name(); row[1]=samples.get(pairs[p][1]).name();
                for (int chr=0; chr<anchors.length; chr++) row[chr+2]=wide[p][chr];
                output.printRecord(row);
            }
        }
    }

    private static Moment[][] compareFiles(Path directory, int nSamples, int[][] pairs, int rows, int half) throws IOException {
        var moments=new Moment[pairs.length][];
        for (int i=0; i<pairs.length; i++) moments[i]=moments(half);
        var streams=new ArrayList<DataInputStream>();
        var data=new double[nSamples][2*half];
        try {
            for (int s=0; s<nSamples; s++) streams.add(HpRepInputs.in(directory.resolve(Integer.toString(s))));
            for (int i=0; i<rows; i++) {
                for (int s=0; s<nSamples; s++) for (int j=0; j<data[s].length; j++) data[s][j]=streams.get(s).readDouble();
                for (int p=0; p<pairs.length; p++) addRow(moments[p],data[pairs[p][0]],data[pairs[p][1]]);
            }
        } finally {
            IOException last=null;
            for (var stream:streams) { try { stream.close(); } catch (IOException ex) { last=ex; } }
            if (last!=null) throw last;
        }
        return moments;
    }

    /** Local row means across signed offsets; the zero-distance column was never inserted. */
    static double[][] smooth(double[][] matrix, int h) {
        if (h==0) return matrix;
        double[][] result=new double[matrix.length][];
        for (int i=0; i<matrix.length; i++) {
            result[i]=new double[matrix[i].length];
            smoothRow(matrix[i],h,result[i]);
        }
        return result;
    }

    private static void smoothRow(double[] input, int h, double[] result) {
        if (h==0) { System.arraycopy(input,0,result,0,input.length); return; }
        int radius=Math.min(h,input.length-1);
        for (int i=0; i<input.length; i++) {
            int low=Math.max(0,i-radius), high=(int)Math.min(input.length-1L,(long)i+radius);
            double sum=0;
            for (int k=low; k<=high; k++) sum+=input[k];
            result[i]=sum/(high-low+1);
        }
    }

    static double correlation(double[][] a, double[][] b) {
        if (a.length==0) return 0;
        var values=moments(a[0].length/2);
        for (int i=0; i<a.length; i++) addRow(values,a[i],b[i]);
        return summarize(values).score;
    }

    private static Moment[] moments(int half) {
        var values=new Moment[half];
        Arrays.setAll(values,i -> new Moment());
        return values;
    }

    private static void addRow(Moment[] values, double[] a, double[] b) {
        int half=values.length;
        for (int k=0; k<half; k++) {
            values[k].add(a[half-1-k],b[half-1-k]);
            values[k].add(a[half+k],b[half+k]);
        }
    }

    /** Use the source's uncentered population moments for weights and centered moments for Pearson r. */
    private static final class Moment {
        long n;
        double meanX,meanY,xx,yy,xy;
        final Sum xSum=new Sum(), ySum=new Sum(), xSquared=new Sum(), ySquared=new Sum();
        void add(double x, double y) {
            if (x==0 && y==0) return;
            ++n;
            xSum.add(x); ySum.add(y); xSquared.add(x*x); ySquared.add(y*y);
            double dx=x-meanX, dy=y-meanY;
            meanX+=dx/n; meanY+=dy/n;
            xx+=dx*(x-meanX); yy+=dy*(y-meanY); xy+=dx*(y-meanY);
        }
        double weight() {
            if (n==0) return Double.NaN;
            double x=xSum.total()/n, y=ySum.total()/n;
            double vx=xSquared.total()/n-x*x, vy=ySquared.total()/n-y*y;
            return n*Math.sqrt(vx*vy);
        }
        double pearson() {
            double denom=Math.sqrt(xx)*Math.sqrt(yy);
            return denom>0 ? Math.max(-1,Math.min(1,xy/denom)) : Double.NaN;
        }
    }

    /** Preserve the low-order part of accumulated nonnegative counts and their squares. */
    private static final class Sum {
        double value, correction;
        void add(double x) {
            double next=value+x;
            correction+=value>=x ? (value-next)+x : (x-next)+value;
            value=next;
        }
        double total() { return value+correction; }
    }

    private record Summary(double score, int informative, long retained) {}
    private static Summary summarize(Moment[] moments) {
        long retained=0; int informative=0;
        double numerator=0, denominator=0;
        for (Moment m:moments) {
            retained+=m.n;
            double weight=m.weight(), r=m.pearson();
            if (Double.isFinite(weight)) denominator+=weight;
            if (weight>0 && Double.isFinite(weight) && Double.isFinite(r)) { numerator+=weight*r; informative++; }
        }
        return new Summary(denominator>0 ? numerator/denominator : 0,informative,retained);
    }
    private static String formatted(double x) { return Double.isFinite(x) ? Double.toString(x) : "NA"; }
}
