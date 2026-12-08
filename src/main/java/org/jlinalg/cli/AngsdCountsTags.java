/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BAMRecord;
import htsjdk.samtools.SAMRecord;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;

final class AngsdCountsTags {
    private AngsdCountsTags() {}
    static boolean unique(SAMRecord r,String version,AngsdCounts.Metrics m) {
        if(version.equals("0.944")) {
            Object tag=r.getAttribute("X0");
            if(tag==null) {m.noX0++;return true;}
            return tag instanceof Number n && !(n instanceof Float || n instanceof Double) && n.longValue()==1;
        }
        // In 0.935 getNumBest scans tags in wire order and returns 1 at the first Z/H tag.
        BAMRecord bam=(BAMRecord)r;
        byte[] raw=bam.getVariableBinaryRepresentation();
        int tags=bam.getAttributesBinarySize();
        if(raw==null || tags<0) throw new IllegalArgumentException("The 0.935 uniqueness filter requires original binary BAM tags");
        var b=ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN);
        int i=raw.length-tags;
        while(i<raw.length) {
            boolean x0=raw[i]=='X' && raw[i+1]=='0';
            char kind=(char)raw[i+2];i+=3;
            if(kind=='Z'||kind=='H') return true;
            if(kind=='B') throw new IllegalArgumentException("ANGSD 0.935 cannot reliably scan a BAM array before X0. Use --unique-only false or select 0.944 for its revised uniqueness filter.");
            int width=switch(kind) {
                case 'A','c','C'->1; case 's','S'->2; case 'i','I','f'->4; case 'd'->8;
                default->throw new IllegalArgumentException("Unsupported BAM auxiliary type in the 0.935 uniqueness scan");
            };
            if(x0 && kind!='f' && kind!='d') return switch(width) {
                case 1->b.get(i)==1; case 2->b.getShort(i)==1; default->b.getInt(i)==1;
            };
            i+=width;
        }
        throw new IllegalArgumentException("ANGSD 0.935 stopped at a read without an X0 or string tag. Use --unique-only false or select 0.944 for its revised uniqueness filter.");
    }
}
