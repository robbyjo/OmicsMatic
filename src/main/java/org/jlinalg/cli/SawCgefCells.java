/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.*;
import java.io.*;
import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.Map;

/** Reads CellBin gene and cell identities and the cell-major sparse matrix. */
final class SawCgefCells {
    private SawCgefCells() {}
    private static final int BLOCK=65536;

    static SawCellSummary.Counts read(Path file,BufferedWriter matrix) throws IOException {
        try (var h=new HdfFile(file)) {
            if (!(h.getChild("cellBin") instanceof Group g))
                throw new IOException("Supply a cellbin.gef or adjusted.cellbin.gef containing /cellBin");
            Dataset cells=ds(g,"cell"), genes=ds(g,"gene"), expression=ds(g,"cellExp");
            int nc=Math.toIntExact(SawNativeGef.vectorSize(cells)), ng=Math.toIntExact(SawNativeGef.vectorSize(genes));
            long length=SawNativeGef.vectorSize(expression);
            var c=new SawCellSummary.Counts(nc,ng,matrix);
            c.geneNames=new String[ng]; c.storedCells=new long[ng]; c.storedGeneUmi=new long[ng];
            c.storedGenes=new long[nc]; c.storedCellUmi=new long[nc]; c.area=new long[nc]; c.dnb=new long[nc];
            long[] offsets=new long[Math.addExact(nc,1)];
            for (int start=0;start<nc;) {
                int n=Math.min(BLOCK,nc-start);
                var data=SawNativeGef.compound(cells,start,n);
                for (int j=0;j<n;j++) {
                    int i=start+j;
                    c.cells[i]=Long.toString(number(data,"id",j)); c.x[i]=number(data,"x",j); c.y[i]=number(data,"y",j);
                    offsets[i]=number(data,"offset",j);
                    c.storedGenes[i]=number(data,"geneCount",j); c.storedCellUmi[i]=number(data,"expCount",j);
                    c.area[i]=number(data,"area",j); c.dnb[i]=number(data,"dnbCount",j);
                }
                start+=n;
            }
            offsets[nc]=length;
            // Legacy CellBin producers may store offset zero for an empty axis entry.
            for (int i=nc-1;i>=0;i--)
                if (c.storedGenes[i]==0 && offsets[i]==0) offsets[i]=offsets[i+1];
            for (int start=0;start<ng;) {
                int n=Math.min(BLOCK,ng-start);
                var data=SawNativeGef.compound(genes,start,n);
                for (int j=0;j<n;j++) {
                    int i=start+j;
                    c.geneNames[i]=SawNativeGef.string(data.get("geneName"),j);
                    c.genes[i]=data.containsKey("geneID") ? SawNativeGef.string(data.get("geneID"),j) : c.geneNames[i];
                    c.storedCells[i]=number(data,"cellCount",j);
                    c.storedGeneUmi[i]=number(data,"expCount",j);
                }
                start+=n;
            }
            c.sparse(true,offsets,length,new SawCellSummary.Entries() {
                long from=-1, end=-1;
                Object gene, umi;
                public int minor(long p) throws IOException {
                    if (p<from || p>=end) {
                        from=p; end=p+Math.min(BLOCK,length-p);
                        Map<String,Object> a=SawNativeGef.compound(expression,from,(int)(end-from));
                        gene=a.get("geneID"); umi=a.get("count");
                    }
                    return Math.toIntExact(SawNativeGef.number(gene,(int)(p-from)));
                }
                public long count(long p) throws IOException { return SawNativeGef.number(umi,(int)(p-from)); }
            });
            c.report.put("source_matrix","/cellBin/cellExp");
            c.report.put("coordinate_source","Stored /cellBin/cell x,y centroid coordinates");
            for (String key : new String[]{"offsetX","offsetY","resolution","version"}) {
                Attribute a=h.getAttribute(key);
                if (a!=null) {
                    Object v=a.getData();
                    c.report.put(key,SawCellSummary.integer(v.getClass().isArray() ? Array.get(v,0) : v));
                }
            }
            return c;
        }
    }

    private static Dataset ds(Group group,String name) throws IOException {
        if (group.getChild(name) instanceof Dataset ds) return ds;
        throw new IOException("Cell GEF lacks /cellBin/"+name);
    }

    private static long number(Map<String,Object> fields,String key,int i) throws IOException {
        if (!fields.containsKey(key)) throw new IOException("Missing CellBin compound field "+key);
        return SawNativeGef.number(fields.get(key),i);
    }
}