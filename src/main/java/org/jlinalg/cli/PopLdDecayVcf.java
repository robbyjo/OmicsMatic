/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.TreeMap;

/** VCF admission and allele encoding of the PopLDdecay 3.42 FileDeal.h readers. */
final class PopLdDecayVcf {
    record Site(long position, long[] called, long[] minor) {}
    record Region(String chromosome, long start, long end, double minHwe) {}
    record Detail(String id, String ref, String alt, String major, String minor, int called,
                  int heterozygotes, double maf, double hwe) {}
    final TreeMap<Long,Detail> details = new TreeMap<>();
    long regionRows, hweFilter, allMissing;
    final TreeMap<String,TreeMap<Long,Site>> chromosomes = new TreeMap<>();
    final List<String> samples = new ArrayList<>();
    long records, retained, multiBase, missingFilter, hetFilter, alleleFilter, mafFilter, duplicates, mixedPhase, partial;
    boolean phased;

    static PopLdDecayVcf read(Path path, Path roster, double maf, double maxHet, double maxMiss, boolean legacy) throws IOException {
        return read(path, roster, maf, maxHet, maxMiss, legacy, null);
    }

    static PopLdDecayVcf read(Path path, Path roster, double maf, double maxHet, double maxMiss,
                              boolean legacy, Region region) throws IOException {
        var data = new PopLdDecayVcf();
        Set<String> wanted = null;
        if (roster != null) {
            wanted = new HashSet<>();
            try (var in = FollowupSupport.textReader(roster)) {
                String line;
                while ((line = in.readLine()) != null) {
                    if (!line.isBlank() && !line.startsWith("#")) wanted.addAll(Arrays.asList(line.strip().split("\\s+")));
                }
            }
        }
        try (var in = FollowupSupport.textReader(path)) {
            String line;
            do { line = in.readLine(); } while (line != null && (line.isBlank() || line.startsWith("##")));
            if (line == null || !line.startsWith("#CHROM\t")) throw new IOException("Supply a tab-delimited VCF with a #CHROM sample header");
            String[] header = line.split("\t",-1);
            if (header.length < 10 || !header[8].equals("FORMAT")) throw new IOException("Expected VCF FORMAT and sample columns");
            var names = new HashSet<String>();
            int[] selected = new int[header.length-9];
            int n = 0;
            for (int col = 9; col < header.length; col++) {
                String name = header[col];
                if (name.isBlank() || !names.add(name)) throw new IOException("Blank or duplicate VCF sample: " + name);
                if (wanted == null || wanted.contains(name)) {
                    selected[n++] = col;
                    data.samples.add(name);
                }
            }
            if (wanted != null) {
                wanted.removeAll(names);
                if (!wanted.isEmpty()) throw new IOException("Subpopulation includes an absent sample: " + wanted.iterator().next() + ". Check the sample roster");
                if (n < 3) throw new IOException("The original subpopulation reader requires at least three selected VCF samples");
            }
            int[] offsets = new int[header.length+1];
            byte[] first = new byte[n], second = new byte[n];
            int[] counts = new int[11]; // '.' at index 0 and VCF alleles 0..9 at indices 1..10
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                data.records++;
                int fields = 1;
                for (int i=0;i<line.length();i++) if (line.charAt(i)=='\t') {
                    if (fields >= header.length) throw data.invalid("too many VCF fields");
                    offsets[fields++] = i+1;
                }
                if (fields != header.length) throw data.invalid("sample column count differs from #CHROM");
                offsets[fields] = line.length()+1;
                if (data.records == 1) data.phased = offsets[9]+1 < offsets[10]-1 && line.charAt(offsets[9]+1) == '|';
                if (region != null) {
                    if (!field(line,offsets,0).equals(region.chromosome())) continue;
                    long coordinate = position(line, offsets, data);
                    if (coordinate < region.start() || coordinate > region.end()) continue;
                    data.regionRows++;
                }
                String ref = field(line,offsets,3), alt = field(line,offsets,4);
                String[] alternatives = alt.split(",",-1);
                if (ref.length()!=1 || Arrays.stream(alternatives).anyMatch(a->a.length()!=1)) {
                    data.multiBase++; continue;
                }
                String format = field(line,offsets,8);
                if (!format.equals("GT") && !format.startsWith("GT:"))
                    throw data.invalid("Expected GT first in FORMAT");
                Arrays.fill(counts,0);
                int missing = 0, het = 0;
                for (int s=0;s<n;s++) {
                    int at = offsets[selected[s]], end = offsets[selected[s]+1]-1;
                    if (end>at && line.charAt(at)=='.' && (end-at==1 || line.charAt(at+1)==':')) {
                        first[s]=second[s]=-1; missing++; continue;
                    }
                    if (end-at<3 || (end-at>3 && line.charAt(at+3)!=':'))
                        throw data.invalid("expected two single-digit allele indices or missing values for sample " + data.samples.get(s)
                                + ". Supply diploid-coded calls or use the original runtime with its input conventions");
                    char sep = line.charAt(at+1);
                    if (sep!='/' && sep!='|') throw data.invalid("expected / or | in GT");
                    int a = index(line.charAt(at),alternatives.length), b = index(line.charAt(at+2),alternatives.length);
                    if (a<0 || b<0) throw data.invalid("GT contains an invalid allele index");
                    if (a!=b && (a==0 || b==0)) data.partial++;
                    if ((sep=='|')!=data.phased) data.mixedPhase++;
                    if (a==0) { first[s]=second[s]=-1; missing++; }
                    else {
                        first[s]=(byte)a; second[s]=(byte)b;
                        if (a!=b) het++;
                        counts[a]++; counts[b]++;
                    }
                }
                if (missing/(double)n>maxMiss) { data.missingFilter++; continue; }
                if (het/(double)n>maxHet) { data.hetFilter++; continue; }
                int major = -1, minor = -1, distinct = 0;
                for (int a=0;a<counts.length;a++) {
                    if (counts[a]==0) continue;
                    distinct++;
                    if (major<0 || counts[a]>counts[major]) { minor=major; major=a; }
                    else minor=a;
                }
                if (region != null && distinct == 0) { data.allMissing++; continue; }
                if (distinct==1 || distinct>2) { data.alleleFilter++; continue; }
                if (distinct==2) {
                    double frequency=legacy ? 1-counts[major]*0.5/n : counts[minor]/(double)(counts[minor]+counts[major]);
                    if (frequency<maf) { data.mafFilter++; continue; }
                }
                String chr = field(line,offsets,0);
                long pos = position(line, offsets, data);
                Detail detail = null;
                if (region != null) {
                    double hwe = org.jlinalg.genetics.HardyWeinberg.exactStrict(
                            (counts[major]-het)/2, het, (counts[minor]-het)/2);
                    if (hwe < region.minHwe()) { data.hweFilter++; continue; }
                    detail = new Detail(field(line,offsets,2),ref,alt,allele(major,ref,alternatives),
                            allele(minor,ref,alternatives),n-missing,het,counts[minor]/(2.0*(n-missing)),hwe);
                }
                if (pos<1 || chr.isEmpty()) throw data.invalid("a chromosome and positive position are required");
                var sites = data.chromosomes.computeIfAbsent(chr,key->new TreeMap<>());
                if (sites.containsKey(pos)) { data.duplicates++; continue; }
                int words = (int)((2L*n+63)/64);
                long[] called = new long[words], minorBits = new long[words];
                for (int s=0;s<n;s++) {
                    int shift = (s%32)*2;
                    if (first[s]<0 && distinct!=0) continue;
                    called[s/32] |= 3L<<shift;
                    if (first[s]<0) continue; // entirely missing site with Miss=1: original encodes N as major
                    if (!legacy && !data.phased && first[s]!=second[s]) minorBits[s/32] |= 2L<<shift;
                    else {
                        if (first[s]==minor) minorBits[s/32] |= 1L<<shift;
                        if (second[s]==minor) minorBits[s/32] |= 2L<<shift;
                    }
                }
                sites.put(pos,new Site(pos,called,minorBits));
                if (detail != null) data.details.put(pos,detail);
                data.retained++;
            }
        }
        return data;
    }

    private static long position(String line, int[] offsets, PopLdDecayVcf data) throws IOException {
        try { return Long.parseLong(field(line,offsets,1)); }
        catch (NumberFormatException e) { throw data.invalid("expected a positive integer POS"); }
    }

    private static String allele(int index, String ref, String[] alt) {
        return switch (index) { case 0 -> "."; case 1 -> ref; default -> alt[index-2]; };
    }

    private static int index(char c,int alternateCount) {
        if (c=='.') return 0;
        int allele=c-'0';
        return allele>=0 && allele<10 && allele<=alternateCount ? allele+1 : -1;
    }

    private static String field(String line,int[] offsets,int ix) { return line.substring(offsets[ix],offsets[ix+1]-1); }
    private IOException invalid(String detail) { return new IOException("VCF data row " + records + ": " + detail); }
}
