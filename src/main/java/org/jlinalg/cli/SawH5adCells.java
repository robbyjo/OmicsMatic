/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.*;
import java.io.*;
import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.*;

final class SawH5adCells {
    private SawH5adCells() {}

    static SawCellSummary.Counts read(Path file, Map<String,String> opts, BufferedWriter matrix) throws IOException {
        String selection=opts.getOrDefault("matrix","X");
        if (!(selection.equals("X") || selection.equals("raw/X") || selection.matches("layers/[^/]+"))
                || selection.endsWith("/.") || selection.endsWith("/.."))
            throw new IOException("Select --matrix X, raw/X or layers/NAME");
        try (var hdf=new HdfFile(file)) {
            Group obs=group(hdf.getChild("obs"),"/obs");
            Group var=group(hdf.getByPath(selection.equals("raw/X") ? "/raw/var" : "/var"),"var");
            Object[] cells=GsMapObs.index(obs), genes=GsMapObs.index(var);
            var counts=new SawCellSummary.Counts(cells.length,genes.length,matrix);
            for (int i=0;i<cells.length;i++) counts.cells[i]=SawCellSummary.field(cells[i]);
            for (int i=0;i<genes.length;i++) counts.genes[i]=SawCellSummary.field(genes[i]);
            coordinates(hdf,obs,opts,counts);
            Node x=hdf.getByPath("/"+selection);
            if (x instanceof Dataset dense) {
                dense(dense,counts);
                counts.report.put("matrix_encoding","dense");
            } else if (x instanceof Group sparse) {
                String encoding=stringAttribute(sparse,"encoding-type","h5sparse_format");
                boolean csr=Set.of("csr_matrix","csr").contains(encoding);
                if (!csr && !Set.of("csc_matrix","csc").contains(encoding))
                    throw new IOException("Unsupported AnnData sparse encoding "+encoding);
                var shape=sparse.getAttribute("shape");
                if (shape==null) shape=sparse.getAttribute("h5sparse_shape");
                if (shape==null) throw new IOException("Missing AnnData sparse shape");
                checkShape(SawCellSummary.indices(shape.getData()),counts);
                Dataset data=dataset(sparse,"data"), idx=dataset(sparse,"indices"), ptr=dataset(sparse,"indptr");
                long length=SawNativeGef.vectorSize(data);
                long major=csr ? cells.length : genes.length;
                if (SawNativeGef.vectorSize(idx)!=length || SawNativeGef.vectorSize(ptr)!=major+1)
                    throw new IOException("Sparse data, index and pointer lengths disagree with the axes");
                counts.sparse(csr,SawCellSummary.indices(ptr.getDataFlat()),length,new SawCellSummary.Entries() {
                    final Values indices=new Values(idx,length), values=new Values(data,length);
                    public int minor(long p) throws IOException { return Math.toIntExact(indices.get(p)); }
                    public long count(long p) throws IOException { return values.get(p); }
                });
                counts.report.put("matrix_encoding",encoding);
            } else throw new IOException("Expected a dense or sparse count matrix at /"+selection);
            counts.report.put("source_matrix","/"+selection);
            return counts;
        }
    }

    private static String stringAttribute(Group g,String current,String legacy) throws IOException {
        Attribute attr=g.getAttribute(current);
        if (attr==null) attr=g.getAttribute(legacy);
        if (attr==null) throw new IOException("Missing matrix encoding at "+g.getPath());
        Object value=attr.getData();
        return (value.getClass().isArray() ? Array.get(value,0) : value).toString();
    }

    private static Group group(Node n,String name) throws IOException {
        if (n instanceof Group g) return g;
        throw new IOException("Expected an AnnData group at "+name);
    }

    private static Dataset dataset(Group g,String name) throws IOException {
        if (g.getChild(name) instanceof Dataset d) return d;
        throw new IOException("Missing dataset "+g.getPath()+"/"+name);
    }

    private static void checkShape(long[] shape,SawCellSummary.Counts c) throws IOException {
        if (shape.length!=2 || shape[0]!=c.cells.length || shape[1]!=c.genes.length)
            throw new IOException("Expression shape differs from the selected cell and gene axes");
    }

    private static final class Values {
        final Dataset ds;
        final long length;
        Object tile;
        long from=-1, end=-1;
        Values(Dataset ds,long length) { this.ds=ds; this.length=length; }
        long get(long p) throws IOException {
            if (p<from || p>=end) {
                from=p; end=p+Math.min(262144,length-p);
                tile=ds.getDataFlat(new long[]{from},new int[]{(int)(end-from)});
            }
            return SawCellSummary.integer(Array.get(tile,(int)(p-from)));
        }
    }

    private static void dense(Dataset ds,SawCellSummary.Counts c) throws IOException {
        checkShape(ds.getDimensionsAsLong(),c);
        if (c.genes.length==0) return;
        int rowsPerBlock=Math.max(1,262144/c.genes.length);
        for (int r=0;r<c.cells.length;) {
            int n=Math.min(rowsPerBlock,c.cells.length-r);
            Object a=ds.getDataFlat(new long[]{r,0},new int[]{n,c.genes.length});
            for (int j=0;j<n;j++) for (int g=0;g<c.genes.length;g++)
                c.add(r+j,g,SawCellSummary.integer(Array.get(a,j*c.genes.length+g)));
            r+=n;
        }
    }

    private static void coordinates(HdfFile hdf,Group obs,Map<String,String> opts,SawCellSummary.Counts c) throws IOException {
        boolean x=opts.containsKey("x-column"), y=opts.containsKey("y-column");
        String key=opts.get("spatial-key");
        if (x!=y || x && key!=null) throw new IOException("Choose both --x-column and --y-column, or select --spatial-key");
        Group obsm=hdf.getChild("obsm") instanceof Group g ? g : null;
        if (!x && key==null && obsm!=null) {
            for (String candidate : List.of("spatial","X_spatial")) {
                if (obsm.getChild(candidate)!=null) {
                    if (key!=null) throw new IOException("Multiple spatial embeddings present. Select one with --spatial-key");
                    key=candidate;
                }
            }
        }
        if (key!=null) {
            if (key.isEmpty() || key.contains("/") || obsm==null) throw new IOException("Provide the name of a dataset in /obsm");
            Dataset coords=dataset(obsm,key);
            long[] dimensions=coords.getDimensionsAsLong();
            if (dimensions.length!=2 || dimensions[0]!=c.cells.length || dimensions[1]<2)
                throw new IOException("Spatial coordinates must contain one row per cell and at least two columns");
            for (int r=0;r<c.cells.length;) {
                int n=Math.min(65536,c.cells.length-r);
                Object a=coords.getDataFlat(new long[]{r,0},new int[]{n,2});
                for (int i=0;i<n;i++) {
                    c.x[r+i]=coordinate(Array.get(a,2*i)); c.y[r+i]=coordinate(Array.get(a,2*i+1));
                }
                r+=n;
            }
            c.report.put("coordinate_source","/obsm/"+key+" columns 0,1");
        } else {
            String xn=opts.getOrDefault("x-column","x"), yn=opts.getOrDefault("y-column","y");
            if (xn.equals(yn)) throw new IOException("Select distinct spatial coordinate columns");
            if (obs.getChild(xn)==null || obs.getChild(yn)==null)
                throw new IOException("Supply --spatial-key for an /obsm embedding or --x-column and --y-column for /obs coordinates");
            Object[] xs=GsMapObs.column(obs,xn), ys=GsMapObs.column(obs,yn);
            if (xs.length!=c.cells.length || ys.length!=c.cells.length) throw new IOException("Coordinate lengths differ from cell count");
            for (int i=0;i<xs.length;i++) { c.x[i]=coordinate(xs[i]); c.y[i]=coordinate(ys[i]); }
            c.report.put("coordinate_source",List.of("/obs/"+xn,"/obs/"+yn));
        }
    }

    private static double coordinate(Object o) throws IOException {
        if (o instanceof Number n && Double.isFinite(n.doubleValue())) return n.doubleValue();
        throw new IOException("Missing or nonfinite spatial coordinate. Select valid physical coordinates");
    }
}