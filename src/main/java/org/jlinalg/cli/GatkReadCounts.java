/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.GatkDenoise.Interval;
import static org.jlinalg.cli.GatkReadCountPanel.*;

/** One GATK CollectReadCounts sample and optional target annotations. */
record GatkReadCounts(List<Interval> intervals, int[] counts, String sample, List<String> header,
                      Map<String,GatkCopyTable.Contig> contigs, boolean hdf5) {
    private static final byte[] SIGNATURE = {(byte)137,'H','D','F',13,10,26,10};

    static GatkReadCounts read(Path file) throws IOException {
        try (var input = Files.newInputStream(file)) {
            if (Arrays.equals(input.readNBytes(8),SIGNATURE)) return binary(file);
        }
        var intervals = new ArrayList<Interval>();
        int[] counts = new int[256];
        try (var t = new GatkCopyTable(file,GatkCopyTable.LOCUS+"COUNT")) {
            for (String[] row; (row=t.next())!=null;) {
                if (intervals.size()==counts.length) counts=Arrays.copyOf(counts,Math.multiplyExact(counts.length,2));
                counts[intervals.size()]=t.integer(row[3]);
                intervals.add(new Interval(row[0],t.start,t.end));
            }
            if (intervals.isEmpty()) throw t.bad("No read counts");
            return new GatkReadCounts(intervals,Arrays.copyOf(counts,intervals.size()),t.sample,t.metadata,t.contigs,false);
        }
    }

    private static GatkReadCounts binary(Path path) throws IOException {
        try (var h=new HdfFile(path.toFile())) {
            String sample=strings(group(h,"/sample_metadata"),"sample_name",1)[0];
            if (sample.chars().anyMatch(Character::isISOControl))
                throw new IOException("Invalid HDF5 sample ID");
            String dictionary=strings(group(h,"/locatable_metadata"),"sequence_dictionary",1)[0];
            var contigs=GatkCopyTable.dictionary(path,dictionary);
            var intervals=GatkReadCountPanel.intervals(h,"/intervals");
            var ds=dataset(group(h,"/counts"),"values");
            if (intervals.isEmpty() || !Arrays.equals(ds.getDimensions(),new int[]{1,intervals.size()}))
                throw new IOException("Expected one count per interval for a single sample");
            double[] values=doubles(ds,ds.getDataFlat(),intervals.size());
            int[] counts=new int[intervals.size()];
            int rank=-1;
            for (int i=0;i<counts.length;i++) {
                Interval row=intervals.get(i);
                var chr=contigs.get(row.contig());
                if (chr==null || row.end()>chr.size() || chr.rank()<rank)
                    throw new IOException("Invalid or out-of-order HDF5 interval at row "+(i+1));
                rank=chr.rank();
                counts[i]=integer(values[i],0,Integer.MAX_VALUE,"/counts/values row "+(i+1));
            }
            var header=new ArrayList<>(dictionary.lines().toList());
            header.add("@RG\tID:GATKCopyNumber\tSM:"+sample);
            return new GatkReadCounts(intervals,counts,sample,header,contigs,true);
        } catch (RuntimeException ex) {
            throw new IOException("Cannot decode GATK HDF5 read counts. Check the file and format.",ex);
        }
    }

    double[] annotations(Path file) throws IOException {
        if (file==null) return null;
        try (var t=new GatkCopyTable(file,GatkCopyTable.GC)) {
            t.match(contigs,null);
            double[] gc=new double[counts.length];
            for (int i=0;i<gc.length;i++) {
                String[] row=t.next();
                if (row==null || !intervals.get(i).equals(new Interval(row[0],t.start,t.end)))
                    throw t.bad("GC annotations must match all count intervals in the same order");
                try {
                    gc[i]=Double.parseDouble(row[t.gcColumn]);
                } catch (NumberFormatException ex) {
                    throw t.bad("Invalid GC_CONTENT");
                }
                if (!(gc[i]>=0 && gc[i]<=1)) throw t.bad("GC_CONTENT must be between 0 and 1");
            }
            if (t.next()!=null) throw t.bad("Extra annotations after the last count interval");
            return gc;
        }
    }
}
