/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;

/** Genotype LD partitioning by row ordinal, allowing repeated positions and IDs. */
final class LavaPartition {
    private LavaPartition() {}

    record Settings(int minimum, int window, double maf, double proportion,
                    double tolerance, double maximum, boolean refine) {
        static Settings study() { return new Settings(2500,200,.01,.1,.01,.25,true); }
        Settings {
            if (minimum<50 || window<1 || !(maf>=0 && maf<=.4) || !(proportion>=0 && proportion<=.4)
                    || !(tolerance>=0 && tolerance<=.1) || !(maximum>0 && Double.isFinite(maximum)))
                throw new IllegalArgumentException("Use --min-size >=50, --window >=1, --maf and --split-prop in [0,0.4], "
                        +"--margin in [0,0.1] and positive --maximum");
            if (maf==0) refine = false;
        }
    }

    record Cut(int rank, double score, double minimum, int filtered, int raw, int bp, int lower, int upper) {}
    record Result(String chromosome, int samples, int female, int missingSites, int first, int last,
                  int variants, int retained, List<Cut> cuts, double[] metrics) {}
    private record Span(int start, int end, int sequence) { int size() { return end-start; } }
    private record Scores(int[] ordinal, double[] value, int missing) {}
    private record Sites(String chromosome, int[] bp, int first, int last) {}

    private static Sites sites(Path prefix, int size) throws IOException {
        int[] bp = new int[size];
        int first = 0, last = 0, n = 0;
        String chromosome = null;
        try (var input = Files.newBufferedReader(Path.of(prefix+".bim"))) {
            for (String line; (line=input.readLine())!=null;) {
                if (line.isBlank() || n>=size) throw new IOException("Check blank or excess BIM rows");
                String[] cells = line.strip().split("\\s+");
                if (cells.length!=6) throw new IOException("Use six BIM columns at row "+(n+1));
                if (chromosome==null) chromosome = cells[0];
                if (!chromosome.equals(cells[0])) throw new IOException("Partition one chromosome or region at a time");
                int pos = Integer.parseInt(cells[3]);
                if (pos>0) {
                    if (pos<last) throw new IOException("Sort the complete PLINK set by position before partitioning");
                    if (first==0) first=pos;
                    last=pos;
                }
                bp[n++] = pos;
            }
        }
        if (n!=size || first==0) throw new IOException("Check BIM count and positive coordinates");
        return new Sites(chromosome,bp,first,last);
    }

    // Allele 2 counts. The reference estimates frequency using called samples,
    // centers using the total sample count and sets missing z-scores to zero.
    static boolean normalize(byte[] bed, float[] z, float maf) {
        int het = 0, hom = 0, missing = 0;
        for (int i=0; i<z.length; i++) {
            int code = (bed[i>>>2] >>> (2*(i&3))) & 3;
            z[i] = code;
            if (code==2) het++;
            if (code==3) hom++;
            if (code==1) missing++;
        }
        int called = z.length-missing;
        if (het==called || hom==called || het+hom==0) return false;
        float sum = het + 2f*hom, freq = sum/(2f*called);
        if (Math.min(freq,1-freq)<maf) return false;
        float center = sum/z.length;
        float squares = het+4f*hom+missing*center*center;
        float scale = (float)Math.sqrt((squares-center*sum)/(z.length-1));
        if (!(scale>0)) return false;
        float a = -center/scale, b = (1-center)/scale, c = (2-center)/scale;
        for (int i=0; i<z.length; i++) {
            z[i] = switch ((int)z[i]) {
                case 0 -> a;
                case 2 -> b;
                case 3 -> c;
                default -> 0;
            };
        }
        return true;
    }

    private static float ld(float[] x, float[] y) {
        double dot = 0;
        for (int i=0; i<x.length; i++) dot += x[i]*y[i];
        float r = (float)(dot/(x.length-1));
        return r*r;
    }

    /**
     * Each new marker contributes a prefix of its LD row to each preceding cut.
     * A ring of standardized markers replaces an n x window correlation matrix.
     * For refinement the requested span counts passing sites from the raw offset.
     */
    private static Scores scan(PlinkBedDataset data, int[] bp, int[] selection, int start,
                               int limit, float maf, int depth) throws IOException {
        int size = Math.min(limit,(selection==null ? bp.length : selection.length)-start);
        int n = data.samples().size(), width = Math.min(size,depth);
        if (4L*n*(width+1L)+32L*size>Runtime.getRuntime().maxMemory()*0.72)
            throw new IOException("Insufficient heap for the selected LD window. Increase the JVM -Xmx setting");
        float[][] ring = new float[width+1][n];
        double[] total = new double[size];
        long[] pairs = new long[size];
        int[] raw = new int[size];
        int count = 0, missing = 0;
        for (int k=start; count<size && k<(selection==null ? bp.length : selection.length); k++) {
            int v = selection==null ? k : selection[k];
            if (bp[v]<=0) continue;
            float[] current = ring[count%ring.length];
            byte[] packed = data.readPackedRow(v);
            if (!normalize(packed,current,maf)) continue;
            if (selection==null) {
                for (int i=0; i<n; i++) {
                    if (((packed[i>>>2]>>>(2*(i&3)))&3)==1) { missing++; break; }
                }
            }
            raw[count] = v;
            double prefix = 0;
            int low = Math.max(0,count-width);
            for (int j=low; j<count; j++) {
                prefix += ld(current,ring[j%ring.length]);
                total[j] += prefix;
                pairs[j] += j-low+1L;
            }
            count++;
        }
        int length = Math.max(0,count-1);
        for (int i=0; i<length; i++) total[i] /= pairs[i];
        return new Scores(Arrays.copyOf(raw,count),Arrays.copyOf(total,length),missing);
    }

    private record Choice(int index, double score, double minimum) {}

    /** Ties at the minimum favor the first cut. Apply the central preference
     * inside the source's open score band, using indices rather than counts. */
    private static Choice choose(double[] values, int offset, int n, int edge, Settings s) {
        int best = edge;
        for (int j=edge+1; j<n-edge; j++)
            if (values[offset+j]<values[offset+best]) best = j;
        double min = values[offset+best];
        if (min>=s.maximum) return null;
        int chosen = best;
        if (s.tolerance>0) {
            double ceiling = Math.min(s.maximum,min+s.tolerance);
            int start = 1+Math.min(best,n-best);
            int bound = n-start;
            for (int i=start; i<bound; i++) {
                double score = values[offset+i];
                if (score>=ceiling) continue;
                if (i>=n/2) {
                    if (i+1<bound || score<values[offset+chosen]) chosen = i;
                    break;
                }
                chosen = i;
                bound = n-i;
            }
        }
        return new Choice(chosen,values[offset+chosen],min);
    }

    private static int location(PlinkBedDataset data, int[] bp, int lo, int hi, Settings s)
            throws IOException {
        if (!s.refine || lo+1==hi) return (int)(((long)bp[lo]+bp[hi]+1)/2);
        int start = Math.max(0,lo-s.window);
        int read = (int)Math.min(bp.length,(long)hi+s.window-start);
        Scores local = scan(data,bp,null,start,read,0,s.window);
        int left = Arrays.binarySearch(local.ordinal,lo), right = Arrays.binarySearch(local.ordinal,hi);
        if (left<0 || right<=left) throw new IOException("Refinement lost a flanking marker. Check input stability");
        int at = left;
        for (int i=left+1; i<right; i++) if (local.value[i]<local.value[at]) at = i;
        return (int)(((long)bp[local.ordinal[at]]+bp[local.ordinal[at+1]])/2);
    }

    private static List<Cut> partition(PlinkBedDataset data, int[] bp, Scores scores, Settings s)
            throws IOException {
        var pending = new PriorityQueue<>(Comparator.comparingInt(Span::size)
                .thenComparingInt(Span::sequence).reversed());
        var cuts = new ArrayList<Cut>();
        int seq = 0;
        pending.add(new Span(0,scores.ordinal.length,seq++));
        while (!pending.isEmpty()) {
            Span part = pending.remove();
            int n = part.size(), edge = Math.max(s.minimum,(int)Math.ceil(s.proportion*n));
            if (edge>n/2) continue;
            // A parent cut affects a child's scores only within one window of
            // that boundary. Study-sized margins leave all candidates unchanged.
            Choice split;
            if (edge<s.window && n<scores.ordinal.length) {
                var local = scan(data,bp,scores.ordinal,part.start,n,(float)s.maf,s.window);
                split = choose(local.value,0,n,edge,s);
            } else split = choose(scores.value,part.start,n,edge,s);
            if (split==null) continue;
            int index = part.start+split.index;
            int lo = scores.ordinal[index], hi = scores.ordinal[index+1];
            int pos = location(data,bp,lo,hi,s);
            cuts.add(new Cut(cuts.size()+1,split.score,split.minimum,index,lo,pos,bp[lo],bp[hi]));
            pending.add(new Span(part.start,index+1,seq++));
            pending.add(new Span(index+1,part.end,seq++));
        }
        cuts.sort(Comparator.comparingInt(Cut::filtered));
        return List.copyOf(cuts);
    }

    static Result run(Path prefix, Settings settings) throws IOException {
        try (var data = PlinkBedDataset.open(prefix,Set.of())) {
            int n = data.samples().size();
            if (n<2) throw new IOException("Supply at least two samples");
            int size = Math.toIntExact(data.variantCount());
            var sites = sites(prefix,size);
            var scores = scan(data,sites.bp,null,0,size,(float)settings.maf,settings.window);
            var cuts = partition(data,sites.bp,scores,settings);
            int female = (int)data.samples().stream().filter(sample -> sample.sex()==2).count();
            return new Result(sites.chromosome,n,female,scores.missing,sites.first,sites.last,size,
                    scores.ordinal.length,cuts,scores.value);
        }
    }
}
