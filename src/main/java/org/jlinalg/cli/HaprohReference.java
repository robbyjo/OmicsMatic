/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import java.io.*;
import java.lang.reflect.Array;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.HaprohInference.*;

/** Align a target against one phased biallelic autosomal hapROH/1000 Genomes HDF5 reference. */
final class HaprohReference {
    private HaprohReference() {}
    private record Aligned(int row, long position, double map, int observation) {}
    private static String string(Object array,int i) {
        Object v=Array.get(array,i);
        return v instanceof byte[] b ? new String(b,StandardCharsets.UTF_8) : v.toString();
    }
    private static List<Integer> select(Path meta,Object samples,Map<String,String> opts) throws IOException {
        var included=new ArrayList<Integer>();
        int limit=Integer.parseInt(opts.getOrDefault("n-ref","2504"));
        if (limit<1) throw new IOException("--n-ref must be positive");
        Set<String> exclude=new HashSet<>(Arrays.asList(opts.getOrDefault("exclude-pops","").split(",")));
        exclude.remove("");
        try (var reader=FollowupSupport.textReader(meta)) {
            String head=reader.readLine();
            if (head==null) throw new IOException("Empty reference metadata");
            var header=Arrays.asList(head.split("\t",-1));
            int id=header.indexOf("sample"), pop=header.indexOf("pop"), superPop=header.indexOf("super_pop");
            if (id<0 || pop<0 || superPop<0) throw new IOException("Expected sample, pop and super_pop columns in tab-delimited reference metadata");
            int i=0;
            for (String line; (line=reader.readLine())!=null; i++) {
                String[] f=line.split("\t",-1);
                if (i>=Array.getLength(samples) || f.length!=header.size() || !f[id].equals(string(samples,i)))
                    throw new IOException("Sample order differs between reference metadata and HDF5 at row "+(i+2));
                if (!exclude.contains(f[pop]) && !exclude.contains(f[superPop]) && included.size()<limit) included.add(i);
            }
            if (i!=Array.getLength(samples)) throw new IOException("Reference metadata is missing samples");
        }
        if (included.isEmpty()) throw new IOException("No reference samples remain after population filtering");
        return included;
    }

    static Panel read(Path reference,Path meta,Map<String,String> opts,Mode mode,Map<String,Object> manifest) throws IOException {
        var target=HaprohEigenstrat.read(opts.get("target"),opts.get("iid"),opts.get("chrom"));
        long seed=Long.parseLong(opts.getOrDefault("seed","0"));
        if (seed<0 || seed>0xffffffffL) throw new IOException("Expected --seed in 0..4294967295");
        SpageRandomState rng=new SpageRandomState(seed);
        boolean phase=FollowupSupport.bool(opts,"random-allele",true);
        boolean diploid=FollowupSupport.bool(opts,"diploid-ref",true);
        try (var h=new HdfFile(reference.toFile())) {
            Dataset gt=h.getDatasetByPath("/calldata/GT"), alt=h.getDatasetByPath("/variants/ALT");
            int[] dims=gt.getDimensions(), altDims=alt.getDimensions();
            Object samples=h.getDatasetByPath("/samples").getDataFlat();
            Object pos=h.getDatasetByPath("/variants/POS").getDataFlat(), map=h.getDatasetByPath("/variants/MAP").getDataFlat();
            Object refs=h.getDatasetByPath("/variants/REF").getDataFlat(), alts=alt.getDataFlat();
            if (dims.length!=3 || dims[2]!=2 || dims[1]!=Array.getLength(samples)
                    || dims[0]!=Array.getLength(pos) || dims[0]!=Array.getLength(refs) || dims[0]!=Array.getLength(map)
                    || altDims.length<1 || altDims.length>2 || altDims[0]!=dims[0] || (altDims.length==2 && altDims[1]<1))
                throw new IOException("Inconsistent GT, samples and variant dimensions in reference");
            int altStride=altDims.length==1?1:altDims[1];
            List<Integer> selected=select(meta,samples,opts);
            var aligned=new ArrayList<Aligned>();
            int intersect=0, matched=0, flipped=0;
            long prev=-1;
            for (int i=0; i<dims[0]; i++) {
                long bp=((Number)Array.get(pos,i)).longValue();
                if (bp<prev) throw new IOException("Unsorted HDF5 reference positions at "+bp);
                if (bp==prev) continue; // np.intersect1d returns the first occurrence.
                prev=bp;
                var site=target.get(bp);
                if (site==null) continue;
                intersect++;
                String ref=string(refs,i), alternate=string(alts,i*altStride);
                boolean same=ref.equals(site.ref()) && alternate.equals(site.alt());
                boolean flip=alternate.equals(site.ref()) && ref.equals(site.alt());
                if (!same && !flip) continue;
                matched++;
                if (site.code()==3) continue;
                if (flip) flipped++;
                int dosage=2-site.code();
                // NumPy RandomState.randint(2) consumes one uint32 per aligned locus, even for homozygotes.
                int alleleIndex=mode==Mode.HAPLOID && phase ? rng.nextInt()&1 : 0;
                int observation=mode==Mode.HAPLOID ? (dosage==1 ? 1-alleleIndex : dosage/2) : dosage;
                if (flip) observation=(mode==Mode.HAPLOID?1:2)-observation;
                aligned.add(new Aligned(i,bp,((Number)Array.get(map,i)).doubleValue(),observation));
            }
            if (intersect==0 || matched<=.9*intersect)
                throw new IOException("Only "+matched+"/"+intersect+" intersecting positions match REF/ALT including swaps; check chromosome and genome assembly (source requires >90%)");
            if (aligned.isEmpty()) throw new IOException("Target has no called genotypes at the matched positions");
            manifest.put("position_intersection",intersect); manifest.put("allele_matches",matched);
            manifest.put("called_allele_swaps",flipped); manifest.put("selected_reference_samples",selected.size());
            manifest.put("numpy_random_seed",seed); manifest.put("random_allele",phase); manifest.put("diploid_reference",diploid);
            return extract(gt,dims,aligned,selected,diploid,mode,manifest);
        }
    }

    private static Panel extract(Dataset gt,int[] dims,List<Aligned> aligned,List<Integer> samples,boolean diploid,Mode mode,Map<String,Object> manifest) throws IOException {
        int ploidy=diploid?2:1, nhap=samples.size()*ploidy;
        long[][] bits=new long[aligned.size()][(nhap+63)>>>6];
        BitSet missing=new BitSet(nhap);
        // The 1240K archive uses chunks spanning many loci and 64 samples. Tile along that same axis.
        for (int start=0;start<dims[1];start+=64) {
            int stop=Math.min(start+64,dims[1]);
            int first=Collections.binarySearch(samples,start);
            if (first<0) first=-first-1;
            if (first==samples.size() || samples.get(first)>=stop) continue;
            int stride=(stop-start)*2;
            Object data=gt.getDataFlat(new long[]{0,start,0},new int[]{dims[0],stop-start,2});
            byte[] bytes=data instanceof byte[] b ? b : null;
            for (int m=0;m<aligned.size();m++) {
                int base=aligned.get(m).row*stride;
                for (int idx=first;idx<samples.size() && samples.get(idx)<stop;idx++) {
                    int k=base+2*(samples.get(idx)-start);
                    for (int a=0;a<ploidy;a++) {
                        int j=idx*ploidy+a, value=bytes!=null ? bytes[k+a] : ((Number)Array.get(data,k+a)).intValue();
                        if (value==1) bits[m][j>>>6]|=1L<<(j&63);
                        else if (value==-1 && diploid) missing.set(j);
                        else if (value!=0) throw new IOException("Invalid or incomplete reference haplotype at "+aligned.get(m).position);
                    }
                }
            }
        }
        int complete=nhap-missing.cardinality();
        var markers=new ArrayList<Marker>(aligned.size());
        for (int m=0;m<aligned.size();m++) {
            var site=aligned.get(m);
            long[] packed=bits[m];
            if (!missing.isEmpty()) {
                long[] kept=new long[(complete+63)>>>6];
                for (int j=missing.nextClearBit(0),i=0;j<nhap;j=missing.nextClearBit(j+1),i++)
                    if ((packed[j>>>6]&(1L<<(j&63)))!=0) kept[i>>>6]|=1L<<(i&63);
                packed=kept;
            }
            int count=0;
            for (long word:packed) count+=Long.bitCount(word);
            HaprohPanel.append(markers,new Marker(site.position,site.map,packed,count,site.observation,mode==Mode.READCOUNTS?2:0));
        }
        manifest.put("incomplete_reference_haplotypes_removed",missing.cardinality());
        return new Panel(markers,complete);
    }
}
