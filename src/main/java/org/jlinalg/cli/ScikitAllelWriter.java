/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import eu.hoefel.nujan.hdf.HdfException;
import eu.hoefel.nujan.hdf.HdfFileWriter;
import eu.hoefel.nujan.hdf.HdfGroup;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Set;

/** Stream compressed, fixed ASCII metadata and numeric call tensors in bounded variant tiles. */
final class ScikitAllelWriter implements AutoCloseable {
    static final class Widths {
        int chrom=1,id=1,ref=1,alt=1;
        void see(String line) {
            int start=0;
            for (int c=0;c<5;c++) {
                int end=line.indexOf('\t',start);
                if (end<0) throw new IllegalArgumentException("Expected at least five VCF metadata columns");
                if (c!=1) {
                    for (int i=start;i<end;i++) if (line.charAt(i)>127 || line.charAt(i)==0)
                        throw new IllegalArgumentException("Use convert-original for non-ASCII VCF labels");
                }
                int width=end-start;
                switch(c) {
                    case 0 -> chrom=Math.max(chrom,width);
                    case 2 -> id=Math.max(id,width);
                    case 3 -> ref=Math.max(ref,width);
                    case 4 -> {
                        int alleleStart=start;
                        for (int a=0;a<3 && alleleStart<=end;a++) {
                            int next=alleleStart;
                            while (next<end && line.charAt(next)!=',') next++;
                            alt=Math.max(alt,next-alleleStart);
                            alleleStart=next+1;
                        }
                    }
                    default -> { }
                }
                start=end+1;
            }
        }
        long bytesPerMarker() { return (long)chrom+id+ref+3L*alt+4; }
    }
    static int chunkRows(int rows,int samples,Widths widths) {
        long bytes=Math.max(16L*samples,widths.bytesPerMarker());
        int n=(int)Math.max(1,Math.min(Math.min(1024,rows),2_097_152L/bytes));
        long chunks=(1+(rows-1L)/n)*(1+(samples-1L)/64);
        if (chunks>32767)
            throw new IllegalArgumentException("Projected array requires "+chunks+" chunks, exceeding the native HDF5 writer limit. Split the region or sample list, or use convert-original.");
        return n;
    }

    final HdfGroup gt,gp;
    final String[] chromData,idData,refData;
    final String[] altData;
    final int[] posData;
    private final HdfFileWriter hdf;
    private final HdfGroup chrom,pos,id,ref,alt;
    private final int chunkRows;

    ScikitAllelWriter(Path dest,int rows,String[] samples,Widths widths,int chunkRows,int chunkSamples,Set<String> fields) throws HdfException {
        this.chunkRows=chunkRows;
        chromData=new String[chunkRows]; idData=new String[chunkRows]; refData=new String[chunkRows];
        altData=new String[Math.multiplyExact(3,chunkRows)]; posData=new int[chunkRows];
        int sampleWidth=1;
        for (String s:samples) {
            if (s.chars().anyMatch(c->c>127 || c==0)) throw new IllegalArgumentException("Use convert-original for non-ASCII sample names");
            sampleWidth=Math.max(sampleWidth,s.length());
        }
        hdf=new HdfFileWriter(dest,0);
        try {
            var root=hdf.getRootGroup();
            var ids=root.addVariable("samples",HdfGroup.DTYPE_STRING_FIX,sampleWidth,new int[]{samples.length},null,null,0);
            var variants=root.addGroup("variants");
            int[] dims={rows}, tile={chunkRows};
            chrom=variants.addVariable("CHROM",HdfGroup.DTYPE_STRING_FIX,widths.chrom,dims,tile,null,1);
            pos=variants.addVariable("POS",HdfGroup.DTYPE_FIXED32,0,dims,tile,null,1);
            id=variants.addVariable("ID",HdfGroup.DTYPE_STRING_FIX,widths.id,dims,tile,null,1);
            ref=variants.addVariable("REF",HdfGroup.DTYPE_STRING_FIX,widths.ref,dims,tile,null,1);
            alt=variants.addVariable("ALT",HdfGroup.DTYPE_STRING_FIX,widths.alt,new int[]{rows,3},new int[]{chunkRows,3},null,1);
            var cal=root.addGroup("calldata");
            gt=fields.contains("GT") ? cal.addVariable("GT",HdfGroup.DTYPE_SFIXED08,0,new int[]{rows,samples.length,2},
                    new int[]{chunkRows,chunkSamples,2},null,1) : null;
            gp=fields.contains("GP") ? cal.addVariable("GP",HdfGroup.DTYPE_FLOAT32,0,new int[]{rows,samples.length,3},
                    new int[]{chunkRows,chunkSamples,3},null,1) : null;
            hdf.endDefine();
            ids.writeData(null,samples,false);
        } catch (HdfException | RuntimeException ex) {
            try { hdf.close(); } catch (Exception close) { ex.addSuppressed(close); }
            throw ex;
        }
    }
    void marker(int row,String[] col,String[] alternatives) {
        int r=row%chunkRows;
        chromData[r]=col[0]; posData[r]=Integer.parseInt(col[1]); idData[r]=col[2]; refData[r]=col[3];
        for (int a=0;a<3;a++) altData[3*r+a]=a<alternatives.length ? alternatives[a] : "";
    }
    void metadata(int start,int n) throws HdfException {
        int[] origin={start};
        // Historical Nujan expects explicitly supplied fixed-string padding at an edge chunk.
        Arrays.fill(chromData,n,chunkRows,""); Arrays.fill(idData,n,chunkRows,"");
        Arrays.fill(refData,n,chunkRows,""); Arrays.fill(altData,3*n,3*chunkRows,"");
        chrom.writeData(origin,chromData,false);
        pos.writeData(origin,posData,false);
        id.writeData(origin,idData,false);
        ref.writeData(origin,refData,false);
        alt.writeData(new int[]{start,0},altData,true);
    }
    @Override public void close() throws HdfException { hdf.close(); }
}
