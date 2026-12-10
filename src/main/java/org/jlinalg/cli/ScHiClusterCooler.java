package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import java.io.IOException;
import java.lang.reflect.Array;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

/** Reads unbalanced cis counts in the selected Cooler group, including scool cells and mcool resolutions. */
final class ScHiClusterCooler {
    record Chromosome(String name,long length,int startBin,int bins,int ordinal) {}
    record Pixels(int[] rows,int[] columns,double[] counts) {}
    private static final int BLOCK=65536;
    private final Group group;
    final List<Chromosome> chromosomes;
    final int resolution;
    final boolean symmetricUpper;
    final String assembly;
    private final Dataset bin1,bin2,count,offsets;
    private final int totalBins;

    ScHiClusterCooler(HdfFile hdf,String path) throws IOException {
        var node=path.equals("/") ? hdf : hdf.getByPath(path);
        if (!(node instanceof Group selected)) throw new IOException("Select a Cooler group, for example sample.scool::/cells/CELL.");
        group=selected;
        if (!attribute("format","").equals("HDF5::Cooler"))
            throw new IOException("The selected group is not a Cooler. Select the cell or resolution with FILE::/group.");
        int version=Integer.parseInt(attribute("format-version","0"));
        if (version<2 || version>3) throw new IOException("Supported Cooler format versions are 2 and 3.");
        if (!attribute("bin-type","fixed").equals("fixed")) throw new IOException("scHiCluster requires fixed-width genomic bins.");
        resolution=Integer.parseInt(attribute("bin-size","0"));
        if (resolution<=0) throw new IOException("Missing positive Cooler bin-size.");
        String mode=attribute("storage-mode",version==2?"symmetric-upper":"");
        if (!mode.equals("square") && !mode.equals("symmetric-upper")) throw new IOException("Missing or unsupported Cooler storage-mode.");
        symmetricUpper=mode.equals("symmetric-upper");
        assembly=attribute("genome-assembly","unknown");
        Object names=data("chroms/name").getDataFlat(),lengths=data("chroms/length").getDataFlat();
        Object boundaries=data("indexes/chrom_offset").getDataFlat();
        int n=Array.getLength(names);
        if (n==0 || Array.getLength(lengths)!=n || Array.getLength(boundaries)!=n+1 || integral(boundaries,0)!=0)
            throw new IOException("Invalid Cooler chromosome index.");
        var list=new ArrayList<Chromosome>();
        var seen=new HashSet<String>();
        for (int i=0;i<n;i++) {
            Object label=Array.get(names,i);
            if (!(label instanceof String name) || name.isEmpty() || !seen.add(name) || name.chars().anyMatch(Character::isISOControl))
                throw new IOException("Invalid or repeated Cooler chromosome label at index "+i);
            long bases=integral(lengths,i);
            if (bases<1) throw new IOException("Nonpositive chromosome size for "+name);
            int first=Math.toIntExact(integral(boundaries,i)),last=Math.toIntExact(integral(boundaries,i+1));
            if (last-first!=1+(bases-1)/resolution) throw new IOException("Fixed-width chromosome geometry disagrees for "+name);
            list.add(new Chromosome(name,bases,first,last-first,i));
        }
        chromosomes=List.copyOf(list);
        totalBins=Math.toIntExact(integral(boundaries,n));
        for (String key:List.of("bins/start","bins/end","bins/chrom")) requireLength(data(key),totalBins);
        bin1=data("pixels/bin1_id"); bin2=data("pixels/bin2_id"); count=data("pixels/count");
        offsets=data("indexes/bin1_offset");
        requireLength(offsets,1L+totalBins);
        long nnz=bin1.getSize();
        requireLength(bin1,nnz); requireLength(bin2,nnz); requireLength(count,nnz);
        if (integral(slice(offsets,0,1),0)!=0 || integral(slice(offsets,totalBins,1),0)!=nnz)
            throw new IOException("Pixel count and bin1 index disagree.");
    }
    private String attribute(String name,String fallback) {
        var attr=group.getAttribute(name);
        if (attr==null) return fallback;
        Object value=attr.getData();
        if (value.getClass().isArray() && Array.getLength(value)==1) value=Array.get(value,0);
        return String.valueOf(value);
    }
    private Dataset data(String name) throws IOException {
        var result=group.getDatasetByPath(name);
        if (result==null) throw new IOException("Missing Cooler dataset "+name);
        return result;
    }
    private static void requireLength(Dataset ds,long length) throws IOException {
        long[] shape=ds.getDimensionsAsLong();
        if (shape.length!=1 || shape[0]!=length) throw new IOException("Unexpected vector length at "+ds.getPath());
    }
    private static Object slice(Dataset ds,long offset,int size) {
        return ds.getDataFlat(new long[]{offset},new int[]{size});
    }
    private static long integral(Object vector,int i) throws IOException {
        Object value=Array.get(vector,i);
        if (value instanceof Byte || value instanceof Short || value instanceof Integer || value instanceof Long)
            return ((Number)value).longValue();
        if (value instanceof java.math.BigInteger v) return v.longValueExact();
        throw new IOException("Expected an integer Cooler coordinate or index");
    }
    private void verifyBins(Chromosome chrom) throws IOException {
        Object labels=slice(data("bins/chrom"),chrom.startBin(),chrom.bins());
        Object starts=slice(data("bins/start"),chrom.startBin(),chrom.bins());
        Object ends=slice(data("bins/end"),chrom.startBin(),chrom.bins());
        for (int i=0;i<chrom.bins();i++) {
            long lo=(long)i*resolution;
            Object label=Array.get(labels,i);
            boolean matches=label instanceof String ? chrom.name().equals(label) : integral(labels,i)==chrom.ordinal();
            if (!matches || integral(starts,i)!=lo || integral(ends,i)!=Math.min(lo+resolution,chrom.length()))
                throw new IOException("Cooler bin coordinates disagree with fixed width at "+chrom.name()+":"+lo);
        }
    }
    /** Subset a per-bin numeric annotation on precisely the selected chromosome. */
    double[] binAnnotation(Chromosome chrom, String name) throws IOException {
        if (!name.matches("[A-Za-z0-9_.-]+")) throw new IOException("Invalid Cooler bin annotation name: " + name);
        var column = data("bins/" + name);
        requireLength(column, totalBins);
        Object vector = slice(column, chrom.startBin(), chrom.bins());
        double[] values = new double[chrom.bins()];
        for (int i = 0; i < values.length; i++) {
            if (!(Array.get(vector, i) instanceof Number number))
                throw new IOException("Expected numeric Cooler bins/" + name);
            values[i] = number.doubleValue();
        }
        return values;
    }

    @FunctionalInterface
    interface CisPixelConsumer {
        void accept(int row, int column, double count) throws IOException;
    }

    /** Streams validated raw cis pixels in storage order without materializing a chromosome matrix. */
    void forEachCis(Chromosome chrom, CisPixelConsumer consumer) throws IOException {
        verifyBins(chrom);
        Object index=slice(offsets,chrom.startBin(),chrom.bins()+1);
        long start=integral(index,0),end=integral(index,chrom.bins());
        for (int i=0;i<chrom.bins();i++) {
            long left=integral(index,i),right=integral(index,i+1);
            if (left<0 || left>right || right>bin1.getSize()) throw new IOException("Invalid Cooler row index for "+chrom.name());
        }
        int row=0;
        long previous=-1;
        for (long offset=start;offset<end;) {
            int size=(int)Math.min(end-offset,BLOCK);
            Object first=slice(bin1,offset,size),second=slice(bin2,offset,size),raw=slice(count,offset,size);
            for (int k=0;k<size;k++) {
                while (row+1<chrom.bins() && offset+k>=integral(index,row+1)) {row++;previous=-1;}
                long global1=integral(first,k),global2=integral(second,k);
                if (global1!=(long)chrom.startBin()+row || global2<0 || global2>=totalBins || global2<previous
                        || (symmetricUpper && global2<global1)) throw new IOException("Invalid or unsorted Cooler pixel at offset "+(offset+k));
                previous=global2;
                if (global2<chrom.startBin() || global2>=(long)chrom.startBin()+chrom.bins()) continue;
                Object entry=Array.get(raw,k);
                if (!(entry instanceof Number number) || !Double.isFinite(number.doubleValue()) || number.doubleValue()<0)
                    throw new IOException("Expected finite nonnegative raw contacts at pixel "+(offset+k));
                consumer.accept(row, (int)(global2-chrom.startBin()), number.doubleValue());
            }
            offset+=size;
        }
    }

    Pixels cis(Chromosome chrom) throws IOException {
        class Buffer implements CisPixelConsumer {
            int[] rows=new int[16], cols=new int[16];
            double[] values=new double[16];
            int used;
            public void accept(int row, int column, double count) throws IOException {
                if (used == rows.length) {
                    int next=(int)Math.min(Integer.MAX_VALUE-8L, used+used/2L);
                    if (next<=used) throw new IOException("Selected chromosome exceeds Java array capacity.");
                    rows=Arrays.copyOf(rows,next);
                    cols=Arrays.copyOf(cols,next);
                    values=Arrays.copyOf(values,next);
                }
                rows[used]=row;
                cols[used]=column;
                values[used++]=count;
            }
        }
        var buffer=new Buffer();
        forEachCis(chrom,buffer);
        return new Pixels(Arrays.copyOf(buffer.rows,buffer.used), Arrays.copyOf(buffer.cols,buffer.used),
                Arrays.copyOf(buffer.values,buffer.used));
    }
}
