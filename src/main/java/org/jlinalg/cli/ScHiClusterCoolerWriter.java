package org.jlinalg.cli;

import eu.hoefel.nujan.hdf.HdfException;
import eu.hoefel.nujan.hdf.HdfFileWriter;
import eu.hoefel.nujan.hdf.HdfGroup;
import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.BufferedOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.time.Instant;
import java.util.Arrays;
import java.util.List;
import org.jlinalg.hic.ScHiClusterImputation;

/** Stages one chromosome at a time, then writes the Cooler v3 symmetric-upper index and pixel columns. */
final class ScHiClusterCoolerWriter implements AutoCloseable {
    private static final int CHUNK=32768,RECORD=12;
    private final Path spool;
    private final DataOutputStream out;
    private final List<ScHiClusterCooler.Chromosome> chromosomes;
    private final long[] rowOffsets;
    private int currentChromosome,binBase,pixels;
    private double sum;

    ScHiClusterCoolerWriter(Path spool,List<ScHiClusterCooler.Chromosome> selected) throws IOException {
        this.spool=spool;
        chromosomes=List.copyOf(selected);
        int n=0;
        for (var chrom:selected) n=Math.addExact(n,chrom.bins());
        rowOffsets=new long[Math.addExact(n,1)];
        out=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(spool,StandardOpenOption.CREATE_NEW)));
    }

    void append(ScHiClusterCooler.Chromosome chrom,ScHiClusterImputation.Result result) throws IOException {
        if (!chromosomes.get(currentChromosome).equals(chrom)) throw new IOException("Chromosome output order differs.");
        int[] rows=result.row(),cols=result.col();
        var values=result.values();
        if (rows.length!=cols.length || rows.length!=values.length) throw new IOException("Incomplete imputed pixel columns.");
        if ((long)pixels+rows.length>Integer.MAX_VALUE-8L) throw new IOException("Cooler pixel count exceeds the native writer capacity. Run the selected chromosomes individually.");
        for (int i=0;i<rows.length;i++) {
            int row=rows[i],col=cols[i];
            float value=values[i];
            if (row<0 || col<row || col>=chrom.bins() || !Float.isFinite(value) || value<0 ||
                    (i>0 && (rows[i-1]>row || (rows[i-1]==row && cols[i-1]>=col))))
                throw new IOException("Invalid imputed upper triangle on "+chrom.name()+" at pixel "+i);
            out.writeInt(binBase+row);
            out.writeInt(binBase+col);
            out.writeFloat(value);
            rowOffsets[binBase+row+1]++;
            sum+=value;
        }
        pixels+=rows.length;
        binBase+=chrom.bins();
        currentChromosome++;
    }

    int pixels() { return pixels; }
    @Override public void close() throws IOException { out.close(); }

    void finish(Path target,int resolution,String assembly) throws IOException {
        close();
        if (currentChromosome!=chromosomes.size() || Files.size(spool)!=(long)pixels*RECORD)
            throw new IOException("Incomplete chromosome pixel staging.");
        for (int i=1;i<rowOffsets.length;i++) rowOffsets[i]+=rowOffsets[i-1];
        String[] names=new String[chromosomes.size()];
        long[] lengths=new long[names.length],chromOffsets=new long[names.length+1];
        int[] binChrom=new int[binBase];
        long[] starts=new long[binBase],ends=new long[binBase];
        int bin=0;
        for (int c=0;c<names.length;c++) {
            var chr=chromosomes.get(c);
            names[c]=chr.name();lengths[c]=chr.length();chromOffsets[c]=bin;
            for (int i=0;i<chr.bins();i++,bin++) {
                binChrom[bin]=c;
                starts[bin]=(long)i*resolution;
                ends[bin]=Math.min(chr.length(),starts[bin]+resolution);
            }
        }
        chromOffsets[names.length]=bin;
        if (!java.nio.charset.StandardCharsets.US_ASCII.newEncoder().canEncode(assembly) ||
                Arrays.stream(names).anyMatch(name->!java.nio.charset.StandardCharsets.US_ASCII.newEncoder().canEncode(name)))
            throw new IOException("Use ASCII chromosome and assembly names for Cooler export.");
        // Cooler clients compare these attributes as text. Fixed-length HDF5 attributes
        // decode to bytes in h5py and can make the client skip lower-triangle reconstruction.
        try (var hdf=new HdfFileWriter(target,0)) {
            HdfGroup root=hdf.getRootGroup();
            text(root,"format","HDF5::Cooler");
            text(root,"storage-mode","symmetric-upper");
            text(root,"bin-type","fixed");
            text(root,"genome-assembly",assembly);
            text(root,"metadata","{}");
            text(root,"generated-by","OmicsMatic scHiCluster");
            text(root,"creation-date",Instant.now().toString());
            root.addAttribute("format-version",HdfGroup.DTYPE_FIXED32,0,3,false);
            root.addAttribute("bin-size",HdfGroup.DTYPE_FIXED32,0,resolution,false);
            root.addAttribute("nchroms",HdfGroup.DTYPE_FIXED32,0,names.length,false);
            root.addAttribute("nbins",HdfGroup.DTYPE_FIXED32,0,bin,false);
            root.addAttribute("nnz",HdfGroup.DTYPE_FIXED64,0,(long)pixels,false);
            root.addAttribute("sum",HdfGroup.DTYPE_FLOAT64,0,sum,false);
            var chroms=root.addGroup("chroms");
            int width=Arrays.stream(names).mapToInt(String::length).max().orElseThrow();
            var chromName=chroms.addVariable("name",HdfGroup.DTYPE_STRING_FIX,width,new int[]{names.length},null,null,0);
            var chromLength=vector(chroms,"length",HdfGroup.DTYPE_FIXED64,names.length);
            var bins=root.addGroup("bins");
            var chrom=vector(bins,"chrom",HdfGroup.DTYPE_FIXED32,bin);
            var start=vector(bins,"start",HdfGroup.DTYPE_FIXED64,bin);
            var end=vector(bins,"end",HdfGroup.DTYPE_FIXED64,bin);
            var index=root.addGroup("indexes");
            var chromOffset=vector(index,"chrom_offset",HdfGroup.DTYPE_FIXED64,chromOffsets.length);
            var rowOffset=vector(index,"bin1_offset",HdfGroup.DTYPE_FIXED64,rowOffsets.length);
            var group=root.addGroup("pixels");
            int chunk=(int)Math.min(pixels,Math.max(CHUNK,(pixels+32766L)/32767));
            var first=pixelColumn(group,"bin1_id",HdfGroup.DTYPE_FIXED64,chunk);
            var second=pixelColumn(group,"bin2_id",HdfGroup.DTYPE_FIXED64,chunk);
            var count=pixelColumn(group,"count",HdfGroup.DTYPE_FLOAT32,chunk);
            hdf.endDefine();
            chromName.writeData(null,names,false);
            chromLength.writeData(null,lengths,false);
            chrom.writeData(null,binChrom,false);
            start.writeData(null,starts,false);
            end.writeData(null,ends,false);
            chromOffset.writeData(null,chromOffsets,false);
            rowOffset.writeData(null,rowOffsets,false);
            try (var input=new DataInputStream(new BufferedInputStream(Files.newInputStream(spool)))) {
                for (int at=0;at<pixels;) {
                    int n=Math.min(chunk,pixels-at);
                    long[] a=new long[n],b=new long[n];
                    float[] values=new float[n];
                    for (int i=0;i<n;i++) {
                        a[i]=input.readInt();
                        b[i]=input.readInt();
                        values[i]=input.readFloat();
                    }
                    int[] offset={at};
                    first.writeData(offset,a,false);
                    second.writeData(offset,b,false);
                    count.writeData(offset,values,false);
                    at+=n;
                }
            }
        } catch (HdfException failure) {
            throw new IOException("Cannot write Cooler HDF5: "+failure.getMessage(),failure);
        }
    }

    private static void text(HdfGroup group,String name,String value) throws HdfException {
        group.addAttribute(name,HdfGroup.DTYPE_STRING_VAR,0,value,false);
    }

    private static HdfGroup vector(HdfGroup group,String name,int type,int size) throws HdfException {
        return group.addVariable(name,type,0,new int[]{size},null,null,0);
    }

    private HdfGroup pixelColumn(HdfGroup group,String name,int type,int chunk) throws HdfException {
        if (pixels==0) return vector(group,name,type,0);
        return group.addVariable(name,type,0,new int[]{pixels},new int[]{chunk},null,3);
    }
}
