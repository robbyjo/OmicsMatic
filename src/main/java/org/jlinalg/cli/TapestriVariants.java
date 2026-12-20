/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import java.io.*;
import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.TapestriH5.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Reconstruct the Tapestri 2.0.2 genotype quality and recurrence screens from unfiltered layers. */
final class TapestriVariants {
    private TapestriVariants() {}

    record Limits(double dp, double gq, double af, double missingCells, double missingVariants, double mutated) {
        boolean low(int call, long depth, long quality, double frequency) {
            return depth < dp || quality < gq || (call != 0 && frequency < af);
        }
    }

    private static double scalar(Group metadata,String key) throws IOException {
        if (!(numeric(metadata,key,true).getData() instanceof Number value)
                || !Double.isFinite(value.doubleValue()) || value.doubleValue()<0)
            throw new IOException("Check nonnegative scalar " + key);
        return value.doubleValue();
    }

    private static double cutoff(Group metadata,String key,Map<String,Number> info) throws IOException {
        double v = scalar(metadata,key);
        if (v > 100 && !key.equals("dp_cutoff") && !key.equals("gq_cutoff"))
            throw new IOException("Use percentages in [0,100] for " + key);
        info.put(key,v);
        return v;
    }

    private static double median(int[] values) {
        int[] copy=values.clone();
        Arrays.sort(copy);
        return (copy[(copy.length-1)/2]+copy[copy.length/2])/2.0;
    }

    static final class Screen {
        final int n, p;
        final byte[] gt;
        final BitSet mask;
        final int[] raw, rawCell, bad, maskedFirst, mutated, passingRaw, differences;
        final boolean[] candidate, first, cells, keep;
        int candidates, firstCount, cellCount, variantCount;
        final Limits limits;

        Screen(int n, int p, Limits limits) {
            this.n=n;
            this.p=p;
            this.limits=limits;
            gt=new byte[Math.multiplyExact(n,p)];
            mask=new BitSet(gt.length);
            raw=new int[p];
            rawCell=new int[n];
            bad=new int[p];
            maskedFirst=new int[n];
            mutated=new int[p];
            passingRaw=new int[n];
            differences=new int[p];
            candidate=new boolean[p];
            first=new boolean[p];
            cells=new boolean[n];
            keep=new boolean[p];
        }

        private boolean mutation(int k) { return gt[k]==1 || gt[k]==2; }

        void screen(BitSet stored) {
            for (int i=0,k=0;i<n;i++) for (int j=0;j<p;j++,k++) {
                if (mutation(k)) { raw[j]++; rawCell[i]++; }
            }
            for (int j=0;j<p;j++) {
                candidate[j]=100L*raw[j] >= n*limits.mutated;
                if (candidate[j]) candidates++;
            }
            // In the original file noncandidate columns have zero mask bits, even at zero depth.
            for (int i=0,k=0;i<n;i++) for (int j=0;j<p;j++,k++) {
                if (!candidate[j]) mask.clear(k);
                if (mask.get(k)) bad[j]++;
                if (stored!=null && mask.get(k)!=stored.get(k)) differences[j]++;
            }
            for (int j=0;j<p;j++) {
                first[j]=candidate[j] && 100L*bad[j]<=n*limits.missingCells;
                if (first[j]) firstCount++;
            }
            for (int i=0;i<n;i++) {
                for (int j=0;j<p;j++) if (first[j] && mask.get(i*p+j)) maskedFirst[i]++;
                cells[i]=firstCount>0 && 100L*maskedFirst[i]<=firstCount*limits.missingVariants;
                if (cells[i]) {
                    cellCount++;
                    for (int j=0,k=i*p;j<p;j++,k++) if (mutation(k) && !mask.get(k)) mutated[j]++;
                }
            }
            for (int j=0;j<p;j++) {
                keep[j]=first[j] && cellCount>0 && 100L*mutated[j]>=cellCount*limits.mutated;
                if (keep[j]) {
                    variantCount++;
                    for (int i=0;i<n;i++) if (mutation(i*p+j)) passingRaw[i]++;
                }
            }
        }

        private void load(Group layers) throws IOException {
            Dataset calls=numeric(layers,"NGT",false,n,p);
            Dataset dp=numeric(layers,"DP",false,n,p);
            Dataset gq=numeric(layers,"GQ",false,n,p);
            Dataset af=numeric(layers,"AF",true,n,p);
            Dataset reference=layers.getChildren().containsKey("FILTER_MASK")
                    ? numeric(layers,"FILTER_MASK",false,n,p) : null;
            BitSet stored=reference==null ? null : new BitSet(gt.length);
            int slab=64*Math.max(1,32768/p);
            for (int i=0;i<n;i+=slab) {
                int rows=Math.min(slab,n-i);
                Object x=block(calls,i,rows,p), depth=block(dp,i,rows,p), quality=block(gq,i,rows,p);
                Object frequency=block(af,i,rows,p);
                Object flags=reference==null ? null : block(reference,i,rows,p);
                for (int j=0,k=i*p;j<rows*p;j++,k++) {
                    long call=integer(x,j), d=integer(depth,j), q=integer(quality,j);
                    double f=Array.getDouble(frequency,j);
                    if (call<0 || call>3 || d<0 || q<0 || !Double.isFinite(f) || f<0 || f>100)
                        throw new IOException("Check raw NGT, DP, GQ and percent AF at cell " + (k/p+1)
                                + ", variant " + (k%p+1));
                    gt[k]=(byte)call;
                    if (limits.low(gt[k],d,q,f)) mask.set(k);
                    if (stored!=null) {
                        long flag=integer(flags,j);
                        if (flag<0 || flag>1) throw new IOException("Expected binary FILTER_MASK");
                        if (flag==1) stored.set(k);
                    }
                }
            }
            screen(stored);
        }

        private void matrix(Path dir,String[] barcodes,String[] markers) throws IOException {
            if (cellCount==0 || variantCount==0) return;
            String[] header=new String[variantCount+1];
            header[0]="cell";
            for (int j=0,k=1;j<p;j++) if (keep[j]) header[k++]=markers[j];
            try (var original=output(dir,"cells.tsv",header); var filtered=output(dir,"masked.tsv",header)) {
                Object[] a=new Object[header.length], b=new Object[header.length];
                for (int i=0;i<n;i++) if (cells[i]) {
                    a[0]=b[0]=barcodes[i];
                    for (int j=0,k=1;j<p;j++) if (keep[j]) {
                        int index=i*p+j;
                        a[k]=gt[index]==3 ? "NA" : Byte.toString(gt[index]);
                        b[k]=mask.get(index) ? "NA" : a[k];
                        k++;
                    }
                    original.printRecord(a);
                    filtered.printRecord(b);
                }
            }
        }

        private void report(Group assay,Path dir,Map<String,Number> info,List<String> warnings) throws IOException {
            Group ra=group(assay,"ra"),ca=group(assay,"ca");
            String[] barcodes=ids(ra,"barcode",n), markers=ids(ca,"id",p);
            if (Arrays.asList(markers).contains("cell")) throw new IOException("Marker ID cell collides with matrix header");
            byte[] row=flags(ra,"filtered",n), col=flags(ca,"filtered",p);
            boolean stored=group(assay,"layers").getChildren().containsKey("FILTER_MASK");
            int rows=0, cols=0;
            try (var t=output(dir,"variants.tsv","marker","raw_mutated","candidate","masked",
                    "first_pass","passing_mutated","retained","stored_filtered","mask_differences")) {
                for (int j=0;j<p;j++) {
                    t.printRecord(markers[j],raw[j],candidate[j],bad[j],first[j],mutated[j],keep[j],
                            col==null ? "" : col[j],stored ? differences[j] : "");
                    if (col!=null && (col[j]==0)!=keep[j]) cols++;
                }
            }
            int[] med=new int[cellCount];
            try (var t=output(dir,"cell_qc.tsv","cell","raw_mutated","masked_first","retained",
                    "stored_filtered","passing_raw_mutated")) {
                for (int i=0,k=0;i<n;i++) {
                    t.printRecord(barcodes[i],rawCell[i],maskedFirst[i],cells[i],row==null ? "" : row[i],passingRaw[i]);
                    if (cells[i]) med[k++]=passingRaw[i];
                    if (row!=null && (row[i]==0)!=cells[i]) rows++;
                }
            }
            info.put("cells",n);
            info.put("variants",p);
            info.put("genotypes",gt.length);
            info.put("candidates",candidates);
            info.put("masked",mask.cardinality());
            info.put("first_pass",firstCount);
            info.put("n_passing_cells",cellCount);
            info.put("n_passing_variants",variantCount);
            info.put("n_variants_per_cell",median(rawCell));
            if (cellCount>0) info.put("n_passing_variants_per_cell",median(med));
            if (row!=null) info.put("cell_differences",rows);
            if (col!=null) info.put("variant_differences",cols);
            int bits=Arrays.stream(differences).sum();
            if (stored) info.put("mask_differences",bits);
            if (row==null || col==null || !stored)
                warnings.add("Stored QC flags are incomplete. Blank comparisons indicate missing reference data.");
            if (bits+rows+cols>0)
                warnings.add("Stored QC differences include " + bits + " mask positions, " + rows + " cell flags and "
                        + cols + " variant flags. Check for a reduced assay or a different release.");
            Group meta=group(assay,"metadata");
            for (String key : List.of("n_passing_cells","n_passing_variants","n_variants_per_cell","n_passing_variants_per_cell")) {
                if (meta.getChildren().containsKey(key) && info.containsKey(key)) {
                    double recorded=scalar(meta,key);
                    info.put("stored_"+key,recorded);
                    if (recorded!=info.get(key).doubleValue())
                        warnings.add(key + " differs from stored metadata. Check the original assay before interpretation.");
                }
            }
            if (cellCount==0 || variantCount==0)
                warnings.add("NO_RESULT. No retained cell and variant matrix. Check the recorded filters.");
            else {
                matrix(dir,barcodes,markers);
                warnings.add("cells.tsv contains raw calls on the retained rectangle. masked.tsv also excludes low-quality "
                        + "calls. Use separate runs with independently reviewed marker metadata for clone-tracking cells.");
            }
        }
    }

    static void filter(Group assay, Path dir, Map<String,Number> info, List<String> warnings) throws IOException {
        Group meta=group(assay,"metadata");
        Limits limits=new Limits(cutoff(meta,"dp_cutoff",info),cutoff(meta,"gq_cutoff",info),cutoff(meta,"af_cutoff",info),
                cutoff(meta,"missing_cells_cutoff",info),cutoff(meta,"missing_variants_cutoff",info),
                cutoff(meta,"mutated_cells_cutoff",info));
        var layers=group(assay,"layers");
        int[] shape=dimensions(dataset(layers,"NGT"),200_000,100_000,100_000_000L);
        Screen screen=new Screen(shape[0],shape[1],limits);
        screen.load(layers);
        screen.report(assay,dir,info,warnings);
    }
}
