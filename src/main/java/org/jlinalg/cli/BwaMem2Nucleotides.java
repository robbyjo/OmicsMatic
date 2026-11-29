/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Original nucleotide table and identifier rules: BWA-MEM2 bntseq.cpp/bwa.cpp,
 * MIT; full original notices in org/jlinalg/omics/bwa-mem2/. */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/** Literal original projections for audits only. Original input bytes are never rewritten. */
final class BwaMem2Nucleotides {
    private BwaMem2Nucleotides() { }
    static int nt4(int value) {
        if(value<0||value>255)throw new IllegalArgumentException("Original nt4 table takes an unsigned byte");
        return switch(value){case 'A','a'->0;case 'C','c'->1;case 'G','g'->2;case 'T','t'->3;case '-'->5;default->4;};
    }
    static boolean space(int b){return b==32||(b>=9&&b<=13);}
    static String sourceName(byte[] header)throws IOException {
        if(header.length<2||header[0]!='@'||space(header[1]&255))throw new IOException("Require a complete original FASTQ name; no identifier repair");
        int end=1;while(end<header.length&&!space(header[end]&255)){if(header[end]==0)throw new IOException("Original NUL name cannot be losslessly represented in SAM");end++;}
        byte[] token=Arrays.copyOfRange(header,1,end);
        // Original trim_readno removes ANY terminal /digit, only when name length >2.
        if(token.length>2&&token[token.length-2]=='/'&&token[token.length-1]>='0'&&token[token.length-1]<='9')token=Arrays.copyOf(token,token.length-2);
        return NextflowFiles.utf8(token);
    }
    static String samSequence(byte[] sequence)throws IOException {
        var result=new StringBuilder(sequence.length);
        for(byte raw:sequence){int value=raw&255;if(value>127||value<33)throw new IOException("Original FASTQ base is outside the source's ASCII DNA contract; preserve it, no conversion");int code=nt4(value);if(code==5)throw new IOException("Original '-' read base has no valid source SAM nucleotide projection; preserve the input, no gap removed or repaired");result.append("ACGTN".charAt(code));}
        return result.toString();
    }
    static String reverseComplement(String projected){var result=new StringBuilder(projected.length());for(int i=projected.length()-1;i>=0;i--)result.append(switch(projected.charAt(i)){case'A'->'T';case'C'->'G';case'G'->'C';case'T'->'A';case'N'->'N';default->throw new IllegalArgumentException("Require original projected SAM DNA");});return result.toString();}
}
