/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import io.jhdf.api.Node;
import io.jhdf.api.dataset.ContiguousDataset;
import io.jhdf.object.datatype.*;
import java.io.IOException;
import java.io.InterruptedIOException;
import java.lang.reflect.Array;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.*;

/** Raw original PRS-CS blocks, restricted to the model in reference order.
 * The sampler receives target-allele LD before its positive-semidefinite projection. */
final class PrsCsNativeLd {
    private PrsCsNativeLd() { }

    /** Pass the same diagnostics map for each chromosome. Publish counts only on success. */
    static List<double[][]> read(PrsCsInputs.Prepared input, int chromosome, double tolerance,
                                 Map<String,Object> diagnostics) throws Exception {
        if (!(tolerance>=0 && tolerance<=.01))
            throw new IllegalArgumentException("Require LD audit tolerance in [0,0.01]");
        var model=input.model().get(chromosome);
        if (model==null || model.isEmpty()) throw new IOException("No model SNPs for chromosome "+chromosome);
        var limits=input.limits();
        String key="reference_chr_"+chromosome;
        var source=input.sources().get(key);
        if (source==null || !Files.isRegularFile(source)) throw new IOException("Missing LD reference for "+key);
        long bytes=include(count(diagnostics,"source_bytes"),Files.size(source),limits.inputBytes(),"source bytes");
        String expected=input.sourceHashes().get(key);
        if (!FollowupSupport.hash(source).equals(expected)) throw new IOException("LD source changed before reading "+key);
        long blocks=count(diagnostics,"source_blocks"), snps=count(diagnostics,"source_snp_entries");
        long cells=count(diagnostics,"source_ld_cells"), selectedCells=count(diagnostics,"selected_ld_cells");
        long selectedBlocks=count(diagnostics,"selected_blocks");
        var matrices=new ArrayList<double[][]>();
        var seen=new HashSet<String>();
        int cursor=0;
        long budget=limits.retainedBytes()-input.estimatedRetained();
        // The generic seekable channel keeps read-only files free of mapped sections on Windows.
        try (var channel=Files.newByteChannel(source);
             HdfFile file=new HdfFile(channel,source.toUri())) {
            int total=file.getChildren().size();
            blocks=include(blocks,total,limits.blocks(),"block count");
            if (total==0) throw new IOException("Empty LD reference for "+key);
            for (int ordinal=1; ordinal<=total; ordinal++) {
                if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("Interrupted reading "+key);
                String name="blk_"+ordinal;
                if (!(local(file,name) instanceof Group group)) throw new IOException("Expected LD group "+name);
                Dataset ld=dataset(group,"ldblk"), ids=dataset(group,"snplist");
                long[] shape=ld.getDimensionsAsLong();
                if (shape.length!=2 || shape[0]!=shape[1] || shape[0]<0 || shape[0]>limits.blockSnps()
                        || !Arrays.equals(ids.getDimensionsAsLong(),new long[]{shape[0]}))
                    throw new IOException("Expected bounded square LD and matching SNP vector at "+group.getPath());
                int n=(int)shape[0];
                long size=(long)n*n;
                snps=include(snps,n,Math.min(limits.variants(),limits.rows()),"SNP count");
                cells=include(cells,size,limits.ldCells(),"source LD cells");
                checkTypes(ld,ids);
                if (n==0) continue;
                if (ld.isEmpty() || ids.isEmpty()) throw new IOException("Missing LD or ID storage at "+group.getPath());
                // Charge every source cell and SNP, even where only one marker is selected.
                if (cells>(budget-256L*snps)/64 || size>(Integer.MAX_VALUE-8L)/8)
                    throw new IOException("LD matrices exceed the native retained-memory ceiling");
                int[] keep=new int[n];
                int first=cursor;
                Object names=ids.isVariableLength() ? null : ids.getDataFlat();
                for (int i=0; i<n; i++) {
                    Object raw=names==null ? Array.get(ids.getDataFlat(new long[]{i},new int[]{1}),0) : Array.get(names,i);
                    if (!(raw instanceof String id) || id.isEmpty() || id.getBytes(StandardCharsets.UTF_8).length>8192
                            || id.indexOf('\uFFFD')>=0 || id.codePoints().anyMatch(c->Character.isWhitespace(c)
                                || Character.isSpaceChar(c) || Character.isISOControl(c)))
                        throw new IOException("Invalid LD SNP identifier in "+name);
                    if (!seen.add(id)) throw new IOException("Duplicate LD SNP identifier "+id);
                    var variant=input.byId().get(id);
                    if (variant==null || variant.chromosome()!=chromosome) continue;
                    if (cursor>=model.size() || !id.equals(model.get(cursor).id()))
                        throw new IOException("LD SNP order differs from reference-info model at "+id);
                    keep[cursor++-first]=i;
                }
                int k=cursor-first;
                if (k==0) continue;
                selectedCells=Math.addExact(selectedCells,(long)k*k);
                selectedBlocks++;
                var values=ld.getDataFlat();
                if (Array.getLength(values)!=size) throw new IOException("Incomplete LD data in "+name);
                double[][] matrix=new double[k][k];
                for (int i=0; i<k; i++) for (int j=0; j<k; j++) {
                    int idx=keep[i]*n+keep[j];
                    double x=number(values,idx);
                    if (!Double.isFinite(x) || Math.abs(x)>1+tolerance || (i==j && Math.abs(x-1)>tolerance))
                        throw new IOException("Invalid LD correlation or diagonal in "+name);
                    matrix[i][j]=x*model.get(first+i).referenceSign()*model.get(first+j).referenceSign();
                    if (j<i && Math.abs(matrix[i][j]-matrix[j][i])>tolerance)
                        throw new IOException("Asymmetric LD in "+name);
                }
                matrices.add(matrix);
            }
        } catch (RuntimeException ex) {
            throw new IOException("Cannot read PRS-CS HDF5 "+key+": "+ex.getMessage(),ex);
        }
        if (cursor!=model.size()) throw new IOException("Missing LD for model SNP "+model.get(cursor).id());
        if (!FollowupSupport.hash(source).equals(expected)) throw new IOException("LD source changed while reading "+key);
        diagnostics.put("source_bytes",bytes);
        diagnostics.put("source_blocks",blocks);
        diagnostics.put("source_snp_entries",snps);
        diagnostics.put("source_ld_cells",cells);
        diagnostics.put("selected_ld_cells",selectedCells);
        diagnostics.put("selected_blocks",selectedBlocks);
        return List.copyOf(matrices);
    }

    private static long count(Map<String,Object> report, String name) {
        return ((Number)report.getOrDefault(name,0L)).longValue();
    }

    private static long include(long prior, long added, long maximum, String label) throws IOException {
        if (prior<0 || added<0 || added>maximum-prior) throw new IOException("Combined HDF5 "+label+" ceiling exceeded");
        return prior+added;
    }

    private static Node local(Group parent, String name) throws IOException {
        Node member=parent.getChildren().get(name);
        if (member==null || member.isLink()) throw new IOException("Expected local hard-linked HDF5 member "+name);
        return member;
    }

    private static Dataset dataset(Group parent, String name) throws IOException {
        if (!(local(parent,name) instanceof Dataset ds)) throw new IOException("Expected LD dataset "+name);
        if (ds instanceof ContiguousDataset local && ds.getSize()>0 && local.getDataAddress()<0)
            throw new IOException("Missing local storage for "+name);
        for (var filter:ds.getFilters()) if (!Set.of(1,2,3,6,32000).contains(filter.getId()))
            throw new IOException("Unsupported LD filter "+filter.getId());
        return ds;
    }

    private static void checkTypes(Dataset ld, Dataset ids) throws IOException {
        DataType id=ids.getDataType(), dt=ld.getDataType();
        if (!(id instanceof StringData && id.getSize()>0 && id.getSize()<=8192)
                && !(id instanceof VariableLength v && v.isVariableLengthString()))
            throw new IOException("Expected a bounded HDF5 SNP string vector");
        if (!(dt instanceof FloatingPoint && (dt.getSize()==4 || dt.getSize()==8))
                && !(dt instanceof FixedPoint && dt.getSize()>0 && dt.getSize()<=8)
                && !(dt instanceof EnumDataType e && e.getEnumMapping().equals(Map.of(0,"FALSE",1,"TRUE"))))
            throw new IOException("Expected real numeric HDF5 LD");
    }

    private static double number(Object data, int i) throws IOException {
        if (data instanceof double[] d) return d[i];
        if (data instanceof float[] f) return f[i];
        Object value=Array.get(data,i);
        if (value instanceof Number n) return n.doubleValue();
        if ("FALSE".equals(value) || Boolean.FALSE.equals(value)) return 0;
        if ("TRUE".equals(value) || Boolean.TRUE.equals(value)) return 1;
        throw new IOException("Unsupported LD value");
    }
}
