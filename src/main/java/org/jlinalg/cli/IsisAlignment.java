/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** Banded local alignment on one human panel target. Scores are in ten-thousandths. */
final class IsisAlignment {
    private IsisAlignment() {}

    static final int MATCH=100000, MISMATCH=90000, OPEN=150000, EXTEND=66667;
    private static final int NEG=Integer.MIN_VALUE/2;
    private static final int DIAG=1, INS=2, DEL=3, LONG_I=4, LONG_D=8;

    record Hit(int score, int offset, int span, String cigar, int edits, int substitutions,
               int events, int longest, int internalClip, int alignedRead) {}

    /** Query is in sequencing orientation and includes the synthetic leader. */
    static Hit align(String query, int leader, String forward, boolean reverse, int band) {
        String ref=reverse ? IsisManifest.rc(forward) : forward;
        int m=query.length()-leader, n=ref.length();
        if (m<=0) return null;
        // At column d, target index j = i + d - (band + 1). Keep both outer sentinels.
        int stride=2*band+3;
        int[] h=new int[stride], next=new int[stride], ins=new int[stride];
        byte[] trace=new byte[(m+1)*stride];
        Arrays.fill(ins,NEG);
        int best=0, lastI=0, lastJ=0;
        for (int i=1;i<=m;i++) {
            int del=NEG;
            Arrays.fill(next,0);
            int lo=Math.max(1,i-band), hi=Math.min(i+band,n);
            for (int j=lo;j<=hi;j++) {
                int d=j-i+band+1;
                int extendI=ins[d+1]-EXTEND, openI=h[d+1]-OPEN;
                int extendD=del-EXTEND, openD=next[d-1]-OPEN;
                ins[d]=Math.max(extendI,openI);
                del=Math.max(extendD,openD);
                char q=query.charAt(leader+i-1);
                int value=h[d]+(q!='N' && q==ref.charAt(j-1) ? MATCH : -MISMATCH);
                int move=DIAG;
                if (ins[d]>value) { value=ins[d]; move=INS; }
                if (del>value) { value=del; move=DEL; }
                next[d]=Math.max(value,0);
                trace[i*stride+d]=(byte)((value>0 ? move : 0) |
                        (extendI>openI ? LONG_I : 0) | (extendD>openD ? LONG_D : 0));
                if (value>best) { best=value; lastI=i; lastJ=j; }
            }
            // The first possible insertion on the next row can be just beyond this row.
            if (hi>=lo) ins[hi-i+band+2]=NEG;
            int[] swap=h; h=next; next=swap;
        }
        if (best==0) return null;
        int i=lastI,j=lastJ,state=0;
        StringBuilder path=new StringBuilder();
        while (i>0 && j>0) {
            int code=trace[i*stride+j-i+band+1];
            if (state==0) state=code&3;
            if (state==0) break;
            if (state==DIAG) {
                i--; j--; path.append('M'); state=0;
            } else if (state==INS) {
                i--; path.append('I'); state=(code&LONG_I)==0 ? 0 : INS;
            } else {
                j--; path.append('D'); state=(code&LONG_D)==0 ? 0 : DEL;
            }
        }
        // Trace in reference-forward order. Clip lengths in BAM also follow reference orientation.
        int left=reverse ? m-lastI : leader+i, right=reverse ? leader+i : m-lastI;
        int offset=reverse ? n-lastJ : j;
        String read=reverse ? IsisManifest.rc(query) : query;
        if (!reverse) path.reverse();
        normalize(path,read,left,forward,offset);
        int r=left,t=offset,events=0,longest=0,edits=0,subs=0;
        StringBuilder cigar=new StringBuilder();
        if (left>0) cigar.append(left).append('S');
        for (int k=0;k<path.length();) {
            int end=k+1;
            char op=path.charAt(k);
            while (end<path.length() && path.charAt(end)==op) end++;
            int len=end-k;
            cigar.append(len).append(op);
            if (op=='M') {
                for (int z=0;z<len;z++,r++,t++)
                    if (read.charAt(r)=='N' || read.charAt(r)!=forward.charAt(t)) subs++;
            } else {
                events++; edits+=len; longest=Math.max(longest,len);
                if (op=='I') r+=len; else t+=len;
            }
            k=end;
        }
        if (right>0) cigar.append(right).append('S');
        int clipped=i+Math.min(m-lastI,n-lastJ);
        return new Hit(best,offset,lastJ-j,cigar.toString(),edits+subs,subs,events,longest,clipped,lastI-i);
    }

    // Shift repeat gaps without changing flanking matches or merging distinct gap events.
    private static void normalize(StringBuilder path,String read,int r,String ref,int t) {
        for (int k=0;k<path.length();) {
            char op=path.charAt(k);
            if (op=='M') { r++; t++; k++; continue; }
            int stop=k;
            while (stop<path.length() && path.charAt(stop)==op) stop++;
            int size=stop-k;
            for (int s=k;s>=2 && path.charAt(s-1)=='M' && path.charAt(s-2)=='M';s--) {
                int qr=r-(k-s)-1, tr=t-(k-s)-1;
                char base=read.charAt(qr);
                if (base=='N' || base!=ref.charAt(tr) ||
                        base!=(op=='I' ? read.charAt(qr+size) : ref.charAt(tr+size))) break;
                path.setCharAt(s-1,op);
                path.setCharAt(s+size-1,'M');
            }
            if (op=='I') r+=size; else t+=size;
            k=stop;
        }
    }
}
