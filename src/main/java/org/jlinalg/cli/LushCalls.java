/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Strict subset emitted by the pinned diploid callers. Never infer sample names from paths. */
final class LushCalls {
    private LushCalls() {}
    record Info(String sample, long rows, Map<String,Integer> contigs) {}
    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String NONREF = "<NON_REF>";
    private static final Pattern CONTIG = Pattern.compile("##contig=<ID=([^,>\\s]+),length=([1-9][0-9]*)(?:,.*)?>");

    static Info read(Path path, boolean gvcf) throws IOException {
        if (!Files.isRegularFile(path) || BlockCompressedInputStream.checkTermination(path)
                != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Expected complete BGZF file with EOF block");
        try (var stream = new BlockCompressedInputStream(path.toFile());
             var in = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8.newDecoder()))) {
            stream.setCheckCrcs(true);
            return scan(in,gvcf);
        } catch (RuntimeException e) {
            throw new IOException("Invalid compressed calls. "+e.getMessage(),e);
        }
    }

    static Info scan(BufferedReader in, boolean gvcf) throws IOException {
        String line = in.readLine();
        check(line != null && line.matches("##fileformat=VCFv4\\.[0-9]+"),"Expected VCFv4.x");
        Map<String,Integer> contigs = new LinkedHashMap<>();
        while ((line = in.readLine()) != null && line.startsWith("##")) {
            check(!line.startsWith("##fileformat="),"Duplicate VCF header");
            if (line.startsWith("##contig=")) {
                var m = CONTIG.matcher(line);
                check(m.matches() && contigs.put(m.group(1),number(m.group(2))) == null,"Invalid contig declaration");
            }
        }
        check(!contigs.isEmpty() && line != null && line.startsWith(HEADER),"Expected contigs and FORMAT");
        String sample = line.substring(HEADER.length());
        check(!sample.equals(".") && sample.matches("[^\\s\\p{Cntrl}]+"),"Supply exactly one named sample");
        long count = 0;
        Map<String,Integer> order = new HashMap<>();
        for (String name : contigs.keySet()) order.put(name,order.size());
        int chrom = -1, last = 0;
        while ((line = in.readLine()) != null) {
            String[] f = line.split("\t",-1);
            check(f.length == 10 && contigs.containsKey(f[0]),"Invalid call row "+(count+1));
            for (String v : f) check(!v.isEmpty() && v.chars().noneMatch(Character::isWhitespace),"Invalid call field");
            int index = order.get(f[0]), pos = number(f[1]), length = contigs.get(f[0]);
            check(pos > 0 && (index > chrom || index == chrom && pos > last),"Unsorted or overlapping call block");
            check(f[3].matches("[ACGTNacgtn]+") && pos+(long)f[3].length()-1 <= length,"Invalid REF or position");
            chrom = index;
            last = pos;
            String[] alts = f[4].split(",",-1);
            check(gvcf == alts[alts.length-1].equals(NONREF),"Wrong call type. Check <NON_REF>");
            Set<String> seen = new HashSet<>();
            seen.add(f[3].toUpperCase(Locale.ROOT));
            for (int i=0;i<alts.length-(gvcf?1:0);i++)
                check(alts[i].matches("[ACGTNacgtn]+|\\*") && seen.add(alts[i].toUpperCase(Locale.ROOT)),
                        "Invalid alternate allele");
            if (!f[5].equals(".")) {
                try {
                    double q = Double.parseDouble(f[5]);
                    check(Double.isFinite(q) && q>=0,"Invalid QUAL");
                } catch (NumberFormatException ex) { throw new IOException("Invalid QUAL",ex); }
            }
            boolean block = f[4].equals(NONREF), hasEnd = false;
            for (String attr : f[7].split(";",-1)) if (attr.startsWith("END=")) {
                check(block && !hasEnd,"Unexpected END");
                hasEnd = true;
                last = number(attr.substring(4));
                check(last >= pos && last <= length,"Out-of-range END");
            }
            check(!block || hasEnd,"Missing reference block END");
            String[] keys = f[8].split(":",-1), values = f[9].split(":",-1);
            var formats = Arrays.asList(keys);
            int pl = formats.indexOf("PL");
            check(keys.length == values.length && keys[0].equals("GT") && pl > 0
                    && new HashSet<>(formats).size() == keys.length,"Expected GT and PL");
            String[] gt = values[0].split("[/|]",-1);
            check(gt.length == 2,"Expected diploid GT");
            for (String allele : gt) if (!allele.equals("."))
                check(number(allele) <= alts.length - (gvcf?1:0),"Invalid GT index");
            String[] scores = values[pl].split(",",-1);
            check(scores.length == (alts.length+1L)*(alts.length+2L)/2,"Wrong PL count");
            for (String value : scores) number(value);
            count++;
        }
        check(!gvcf || count>0,"Empty gVCF");
        return new Info(sample,count,Collections.unmodifiableMap(contigs));
    }

    private static int number(String value) throws IOException {
        try {
            if (value.matches("[0-9]+")) return Integer.parseInt(value);
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid nonnegative integer in call data");
    }
    private static void check(boolean ok,String message) throws IOException {
        if (!ok) throw new IOException(message);
    }
}
