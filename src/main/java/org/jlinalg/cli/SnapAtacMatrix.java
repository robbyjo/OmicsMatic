/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Features by cells in CSR order. Explicit stored zeros are observations for makeBinary's quantile. */
final class SnapAtacMatrix {
    final int features,cells;
    final int[] offsets,indices;
    final double[] values;

    private SnapAtacMatrix(int features,int cells,int[] offsets,int[] indices,double[] values) {
        this.features=features; this.cells=cells; this.offsets=offsets; this.indices=indices; this.values=values;
    }
    static List<String> cells(Path file) throws IOException {
        List<String> cells=new ArrayList<>(); Set<String> seen=new HashSet<>();
        try(var in=FollowupSupport.textReader(file)){
            if(!"cell".equals(in.readLine()))throw new IOException("Expected a one-column TSV with header cell: "+file);
            for(String name;(name=in.readLine())!=null;) {
                if(name.isBlank() || name.indexOf('\t')>=0 || !seen.add(name))throw new IOException("Invalid or duplicate cell ID in "+file+": "+name);
                cells.add(name);
            }
        }
        if(cells.isEmpty())throw new IOException("Cell table is empty: "+file);
        return cells;
    }
    static SnapAtacMatrix read(Path file,int expectedFeatures,int expectedCells) throws IOException {
        try(var in=FollowupSupport.textReader(file)){
            String header=in.readLine();
            if(header==null || !header.toLowerCase(Locale.ROOT).matches("%%matrixmarket\\s+matrix\\s+coordinate\\s+(real|integer|pattern)\\s+general\\s*"))
                throw new IOException("Expected general coordinate integer, real or pattern Matrix Market input.");
            boolean pattern=header.toLowerCase(Locale.ROOT).contains("pattern"),integer=header.toLowerCase(Locale.ROOT).contains("integer");
            String line=next(in); if(line==null) throw new IOException("Missing Matrix Market dimensions.");
            var d=new StringTokenizer(line); if(d.countTokens()!=3)throw new IOException("Expected three Matrix Market dimensions.");
            int rows=Integer.parseInt(d.nextToken()),cols=Integer.parseInt(d.nextToken()),n=Integer.parseInt(d.nextToken());
            if(rows!=expectedFeatures || cols!=expectedCells || rows<1 || cols<1 || n<0)throw new IOException("Matrix dimensions disagree with feature and cell tables.");
            int[] row=new int[n],col=new int[n],ends=new int[rows+1]; double[] data=new double[n];
            for(int i=0;i<n;i++) {
                line=next(in); if(line==null)throw new IOException("Matrix ended before entry "+(i+1));
                var fields=new StringTokenizer(line);
                if(fields.countTokens()!=(pattern?2:3))throw new IOException("Invalid sparse entry "+(i+1));
                int r=Integer.parseInt(fields.nextToken())-1,c=Integer.parseInt(fields.nextToken())-1;
                if(r<0 || r>=rows || c<0 || c>=cols)throw new IOException("Sparse coordinate outside matrix at entry "+(i+1));
                double v=pattern?1:Double.parseDouble(fields.nextToken());
                if(!Double.isFinite(v) || v<0 || integer && Math.rint(v)!=v)throw new IOException("Expected finite nonnegative accessibility counts at entry "+(i+1));
                row[i]=r;col[i]=c;data[i]=v;ends[r+1]++;
            }
            if(next(in)!=null)throw new IOException("Matrix contains more entries than declared.");
            for(int r=0;r<rows;r++)ends[r+1]+=ends[r];
            int[] write=ends.clone();long[] order=new long[n];
            for(int i=0;i<n;i++)order[write[row[i]]++]=((long)col[i]<<32)|(i&0xffffffffL);
            int size=0;
            for(int r=0;r<rows;r++) {
                int start=ends[r],stop=ends[r+1];Arrays.sort(order,start,stop);ends[r]=size;
                for(int j=start;j<stop;) {
                    long packed=order[j++];int c=(int)(packed>>>32);
                    double value=data[(int)packed];
                    while(j<stop && (int)(order[j]>>>32)==c)value+=data[(int)order[j++]];
                    if(!Double.isFinite(value))throw new IOException("Summed accessibility exceeds the numeric range.");
                    col[size]=c;order[size]=Double.doubleToRawLongBits(value);size++;
                }
            }
            ends[rows]=size;
            double[] values=size==n?data:new double[size];
            for(int i=0;i<size;i++)values[i]=Double.longBitsToDouble(order[i]);
            return new SnapAtacMatrix(rows,cols,ends,size==n?col:Arrays.copyOf(col,size),values);
        }
    }
    private static String next(BufferedReader in) throws IOException {
        String line;
        while((line=in.readLine())!=null)if(!line.isBlank() && !line.startsWith("%"))return line;
        return null;
    }
    static double quantile(double[] sorted,double p) throws IOException {
        if(sorted.length==0 || !Double.isFinite(p) || p<0 || p>1)throw new IOException("Quantile needs observations and a probability in [0,1].");
        double ix=(sorted.length-1)*p;
        int lo=(int)Math.floor(ix);double h=ix-lo;
        return h==0?sorted[lo]:(1-h)*sorted[lo]+h*sorted[lo+1];
    }
}
