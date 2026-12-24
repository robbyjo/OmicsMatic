/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.AouPrs.Mode;

/** Read one hard-call row at a time. Skip genotype decoding outside the requested loci. */
final class AouPrsVcf {
    private AouPrsVcf() {}
    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final int[] LENGTH = {0,248956422,242193529,198295559,190214555,181538259,170805979,
            159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,
            90338345,83257441,80373285,58617616,64444167,46709983,50818468,156040895,57227415,16569};

    static long locus(String contig, String position, long row) throws IOException {
        int chr = switch (contig) {
            case "chrX" -> 23;
            case "chrY" -> 24;
            case "chrM" -> 25;
            default -> 0;
        };
        if (chr == 0 && contig.startsWith("chr") && contig.length() <= 5) {
            int n = index(contig,3,contig.length());
            if (n > 0 && n <= 22 && contig.charAt(3) != '0') chr = n;
        }
        int pos = index(position,0,position.length());
        if (chr == 0 || pos <= 0 || pos > LENGTH[chr])
            throw new IOException("Check GRCh38 coordinate at row " + row + ". Use chr1..chr22, chrX, chrY or chrM");
        return ((long) chr << 32) | pos;
    }

    private static final java.util.regex.Pattern OTHER_BUILD = java.util.regex.Pattern.compile(
            "(?i)grch37|hg19|hs37d5|human_g1k_v37|(?:^|[^a-z0-9])b37(?:$|[^a-z0-9])");
    private static final java.util.regex.Pattern CONTIG = java.util.regex.Pattern.compile(
            "(?:<|,)ID=(chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M))[,>]");
    private static final java.util.regex.Pattern SIZE = java.util.regex.Pattern.compile(
            "(?:<|,)length=([0-9]+)[,>]",java.util.regex.Pattern.CASE_INSENSITIVE);

    private static void checkBuild(String line, long row) throws IOException {
        if (line.startsWith("##reference=") || line.startsWith("##contig=")) {
            if (OTHER_BUILD.matcher(line).find())
                throw new IOException("VCF declares an incompatible reference. Supply aligned GRCh38 inputs");
            var chromosome=CONTIG.matcher(line);
            var length=SIZE.matcher(line);
            if (chromosome.find() && length.find()) {
                int chr=(int)(locus(chromosome.group(1),"1",row) >>> 32);
                if (index(length.group(1),0,length.group(1).length())!=LENGTH[chr])
                    throw new IOException("VCF contig length disagrees with GRCh38 at header row "+row);
            }
        }
    }

    static boolean invalidAllele(String s) {
        return s.isEmpty() || s.equals(".") || s.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c));
    }

    private static int index(String s, int start, int end) {
        if (start >= end || end-start > 9) return -1;
        int v = 0;
        for (int j=start; j<end; j++) {
            int c = s.charAt(j)-'0';
            if (c < 0 || c > 9) return -1;
            v = 10*v+c;
        }
        return v;
    }

    private static IOException invalid(long row, int sample) {
        return new IOException("Check diploid hard calls and allele indices at VCF row "+row+", sample column "+(sample+10)
                +". Supply two valid indices or a fully missing call. For LGT supply its LA map");
    }

    private static int field(String line, int start, int end, int number) {
        for (int i=0; i<number; i++) {
            while (start<end && line.charAt(start)!=':') start++;
            if (start == end) return -1;
            start++;
        }
        return start;
    }

    private static int stop(String line, int start, int end) {
        while (start<end && line.charAt(start)!=':') start++;
        return start;
    }

    private static void decode(String line, int start, int stop, int gt, int la, int n, int[] first, int[] second,
                               int sample, long row) throws IOException {
        int i = field(line,start,stop,gt);
        int end = stop(line,i<0 ? stop : i,stop);
        if (i<0 || end==i) throw invalid(row,sample);
        if (line.charAt(i)=='.' && (end-i==1 || end-i==3 && line.charAt(i+2)=='.'
                && (line.charAt(i+1)=='/' || line.charAt(i+1)=='|'))) {
            first[sample] = second[sample] = -1;
            return;
        }
        int split=i;
        while (split<end && line.charAt(split)!='/' && line.charAt(split)!='|') split++;
        int a=index(line,i,split), b=index(line,split+1,end);
        if (a<0 || b<0 || a>=n || b>=n) throw invalid(row,sample);
        if (la >= 0) {
            int k=field(line,start,stop,la);
            if (k<0) throw invalid(row,sample);
            int left=-1, right=-1;
            long mask=0;
            BitSet large=n>64 ? new BitSet(n) : null;
            for (int j=0;;j++) {
                int p=k;
                while (p<stop && line.charAt(p)!=':' && line.charAt(p)!=',') p++;
                int global=index(line,k,p);
                if (global<0 || global>=n || j==0 && global!=0) throw invalid(row,sample);
                if (large==null) {
                    if ((mask & (1L << global))!=0) throw invalid(row,sample);
                    mask |= 1L << global;
                } else {
                    if (large.get(global)) throw invalid(row,sample);
                    large.set(global);
                }
                if (j==a) left=global;
                if (j==b) right=global;
                if (p==stop || line.charAt(p)==':') break;
                k=p+1;
            }
            if (left<0 || right<0) throw invalid(row,sample);
            a=left;
            b=right;
        }
        first[sample]=a;
        second[sample]=b;
    }

    interface Visitor {
        void roster(String[] samples) throws IOException;
        boolean contains(long locus);
        void accept(long locus, List<String> alleles, int[] first, int[] second) throws IOException;
    }

    static long scan(Path vcf, Mode mode, Visitor visitor) throws IOException {
        try (var in=FollowupSupport.textReader(vcf)) {
            long row=0;
            String line;
            while ((line=in.readLine())!=null) {
                row++;
                if (!line.startsWith("##")) break;
                checkBuild(line,row);
            }
            if (line==null || !line.startsWith(HEADER)) throw new IOException("VCF needs #CHROM through FORMAT and sample IDs");
            String[] ids=line.substring(HEADER.length()).split("\t",-1);
            var seen=new HashSet<String>();
            for (int j=0; j<ids.length; j++) {
                String id=ids[j];
                if (id.isEmpty() || id.length()>256 || id.equals("NA") || id.equals(".") || !seen.add(id)
                        || id.chars().anyMatch(c->Character.isWhitespace(c) || Character.isISOControl(c)))
                    throw new IOException("Missing, duplicate or invalid sample ID in VCF column "+(10+j));
            }
            visitor.roster(ids);
            int[] first=new int[ids.length], second=new int[ids.length];
            long records=0;
            while ((line=in.readLine())!=null) {
                row++;
                int a=line.indexOf('\t'), b=line.indexOf('\t',a+1);
                if (a<=0 || b<=a) throw new IOException("Invalid VCF record at row "+row);
                long key=locus(line.substring(0,a),line.substring(a+1,b),row);
                records++;
                if (!visitor.contains(key)) continue;
                int start=b+1;
                String ref=null,alt=null,format=null;
                for (int j=2; j<=8; j++) {
                    int end=line.indexOf('\t',start);
                    if (end<=start) throw new IOException("Invalid VCF columns at row "+row);
                    if (j==3) ref=line.substring(start,end);
                    if (j==4) alt=line.substring(start,end);
                    if (j==8) format=line.substring(start,end);
                    start=end+1;
                }
                var alleles=new ArrayList<String>();
                alleles.add(ref);
                Collections.addAll(alleles,alt.split(",",-1));
                if (new HashSet<>(alleles).size()!=alleles.size() || alleles.stream().anyMatch(AouPrsVcf::invalidAllele))
                    throw new IOException("Invalid or repeated alleles at VCF row "+row);
                List<String> fields=Arrays.asList(format.split(":",-1));
                int gt=fields.indexOf("GT"), la=-1;
                if (mode==Mode.VDS_LOCAL && gt>=0 && fields.contains("LGT"))
                    throw new IOException("Ambiguous GT and LGT at VCF row "+row+". Supply projected GT alone or LGT with LA");
                if (mode==Mode.VDS_LOCAL && gt<0) {
                    gt=fields.indexOf("LGT");
                    la=fields.indexOf("LA");
                    if (la<0) throw new IOException("Supply LA with local LGT calls at VCF row "+row);
                }
                if (gt<0 || fields.contains("") || new HashSet<>(fields).size()!=fields.size())
                    throw new IOException("Check FORMAT and provide hard calls at VCF row "+row);
                for (int i=0; i<ids.length; i++) {
                    int end=line.indexOf('\t',start);
                    if ((end<0)!=(i==ids.length-1))
                        throw new IOException("Sample count differs from the VCF header at row "+row);
                    if (end<0) end=line.length();
                    decode(line,start,end,gt,la,alleles.size(),first,second,i,row);
                    start=end+1;
                }
                visitor.accept(key,alleles,first,second);
            }
            if (records==0) throw new IOException("VCF has no genotype rows");
            return records;
        }
    }
}
