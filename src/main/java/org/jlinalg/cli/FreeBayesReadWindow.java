/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.util.*;

/** Streams coordinate-sorted alignments and keeps only reads overlapping current target intervals. */
final class FreeBayesReadWindow {
    record Read(String sample,SAMRecord alignment) {}
    final List<String> samples;
    private final Map<String,String> groups=new HashMap<>();
    private final SAMRecordIterator iterator;
    private final int mapq;
    private final boolean duplicates;
    private final List<Read> active=new ArrayList<>();
    private SAMRecord next;
    private int lastContig=-1,lastPos=0;

    FreeBayesReadWindow(SAMFileHeader header,SAMRecordIterator iterator,int mapq,boolean duplicates) throws IOException {
        var names=new LinkedHashSet<String>();
        for(var rg:header.getReadGroups()) {
            if(rg.getSample()==null || rg.getSample().isBlank()) throw new IOException("Read group without SM: "+rg.getId());
            String old=groups.putIfAbsent(rg.getId(),rg.getSample());
            if(old!=null && !old.equals(rg.getSample())) throw new IOException("Read group associated with multiple samples: "+rg.getId());
            names.add(rg.getSample());
        }
        if(names.isEmpty()) names.add("unknown");
        this.samples=List.copyOf(names);
        this.iterator=iterator;this.mapq=mapq;this.duplicates=duplicates;
        advance();
    }

    private void advance() throws IOException {
        next=null;
        while(iterator.hasNext()) {
            var r=iterator.next();
            if(r.getReadUnmappedFlag() || r.getReferenceIndex()<0) continue;
            int chrom=r.getReferenceIndex(), pos=r.getAlignmentStart();
            if(chrom<lastContig || chrom==lastContig && pos<lastPos) throw new IOException("Alignment records out of coordinate order at "+r.getReadName());
            lastContig=chrom;lastPos=pos;
            if(r.isSecondaryAlignment() || !duplicates && r.getDuplicateReadFlag() || r.getMappingQuality()<mapq || r.getReadLength()==0) continue;
            next=r;break;
        }
    }

    List<Read> at(int chrom,int pos,int end) throws IOException {
        active.removeIf(r->r.alignment().getReferenceIndex()!=chrom || r.alignment().getAlignmentEnd()<pos);
        while(next!=null && (next.getReferenceIndex()<chrom || next.getReferenceIndex()==chrom && next.getAlignmentStart()<=end)) {
            if(next.getReferenceIndex()==chrom && next.getAlignmentEnd()>=pos) {
                String tag=next.getStringAttribute("RG");
                String sample=tag==null && groups.isEmpty()?"unknown":groups.get(tag);
                if(sample==null) throw new IOException("Missing or unknown RG on read "+next.getReadName()+"; synchronize BAM @RG IDs and SM fields");
                active.add(new Read(sample,next));
            }
            advance();
        }
        return active;
    }
}
