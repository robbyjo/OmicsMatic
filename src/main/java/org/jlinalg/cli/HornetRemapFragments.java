/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMRecord;
import java.io.IOException;
import java.util.*;
import org.jlinalg.sequence.HornetAlleles;

final class HornetRemapFragments {
    private HornetRemapFragments() {}
    static HornetAlleles.Result sequences(SAMRecord first,SAMRecord second,HornetRemapSites index,
                                          boolean phased,boolean studyPaired) throws IOException {
        if(second!=null && (first.getReadUnmappedFlag()||second.getReadUnmappedFlag()))
            return drop("unmapped read");
        // Both upstream pair functions look up both mates using the first mate's chromosome.
        String chrom=first.getReferenceName();
        var firstHits=index.hits(chrom,first);
        var secondHits=second==null?List.<HornetRemapSites.Hit>of():index.hits(chrom,second);
        var rows=new ArrayList<HornetAlleles.Variant>();
        for(var hits:List.of(firstHits,secondHits)) for(var hit:hits) {
            var v=hit.variant();rows.add(v);
            if(studyPaired) {
                String joined=v.reference()+v.alternate();
                if(joined.contains("-")) return drop("toss_indel");
                if(joined.length()>2) return drop("toss_multi_allele_snps");
            }
        }
        // A source no-hit read can carry absent sequence, including an unmapped SAM record.
        if(rows.isEmpty()) {
            var result=new ArrayList<List<String>>();result.add(List.of(first.getReadString()));
            if(second!=null) result.add(List.of(second.getReadString()));
            return new HornetAlleles.Result(result,Map.of("no_snps",1L));
        }
        if(studyPaired && phased) return studyPhase(first,second,firstHits,secondHits);
        var subset=new HornetAlleles.Variants(rows);
        var read=read(first,chrom);
        if(second==null) return HornetAlleles.single(read,subset,phased);
        return HornetAlleles.paired(read,read(second,chrom),subset,phased);
    }
    private static HornetAlleles.Read read(SAMRecord r,String chrom) {
        return new HornetAlleles.Read(chrom,Math.max(0,r.getAlignmentStart()-1),r.getReadString(),
                r.getCigarString(),r.getReadUnmappedFlag());
    }
    private record Site(String alleles,int[] offsets) {}
    /** P007 bypasses the unphased 32-combination limit for a single flipped haplotype pair. */
    private static HornetAlleles.Result studyPhase(SAMRecord one,SAMRecord two,List<HornetRemapSites.Hit> first,
                                                   List<HornetRemapSites.Hit> second) throws IOException {
        var sites=new TreeMap<Integer,Site>();
        var ends=List.of(first,second);
        for(int mate=0;mate<2;mate++) for(var hit:ends.get(mate)) {
            var v=hit.variant();var site=sites.computeIfAbsent(v.position(),k->new Site(v.reference()+v.alternate(),new int[]{-1,-1}));
            site.offsets()[mate]=hit.offset();
        }
        String[] original={one.getReadString(),two.getReadString()};
        char[][] swapped={original[0].toCharArray(),original[1].toCharArray()};
        for(var site:sites.values()) {
            int[] pos=site.offsets();
            for(int mate=0;mate<2;mate++) if(pos[mate]>=0) {
                if(pos[mate]>=original[mate].length()) throw new IOException("CIGAR exceeds read sequence");
                int which=site.alleles().indexOf(original[mate].charAt(pos[mate]));
                if(which<0) return new HornetAlleles.Result(List.of(List.of(),List.of()),Map.of());
                swapped[mate][pos[mate]]=site.alleles().charAt(1-which);
            }
            if(pos[0]>=0 && pos[1]>=0 && original[0].charAt(pos[0])!=original[1].charAt(pos[1]))
                return drop("toss_anomalous_phase");
        }
        return new HornetAlleles.Result(List.of(List.of(original[0],new String(swapped[0])),
                List.of(original[1],new String(swapped[1]))),Map.of("has_snps",1L));
    }
    private static HornetAlleles.Result drop(String reason) {
        return new HornetAlleles.Result(List.of(List.of(),List.of()),Map.of(reason,1L));
    }
}
